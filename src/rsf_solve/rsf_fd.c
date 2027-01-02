/*
  fully dynamic extension of rsf_solve: the connection between the quasi-dynamic (QD) integrator
  and the dynamic phases. In the order of the file:

  - options and set-up (rsf_fd_setup): 2-D segments or 3-D planes from interact's geometry
  - reading and writing the PETSc state (output from inside the phases: rsf_fd_output.c)
  - 3-D: set-up, static checks and phase loops for one plane, two parallel planes, several planes
    without or with a surface (marchers in fd3d_*.c)
  - 2-D: tables of all segment pairs (fd_tables.c), the check of their static limit against the
    assembled Is and In (signs and conventions, as rsf_ve does for external kernels), and the
    phase loop (fd_run_phase; marcher in fd_march.c)
  - the monitor that records the slip rates and detects the switch, the post-event routine that runs
    the phase and hands back to QD, output and clean-up

  Design and history: fully_dynamic/docs/fd_c_design.md, fd_plan.md.

  Contract: with -fd_mode absent nothing here is called from the time
  stepping (rsf_fd_setup leaves rsf->fd NULL and the monitor is not
  registered), so the quasi-dynamic code path is unchanged.

  options:
    -fd_mode <0|1|-1>   0 off (default), 1 dynamic phases, -1 hand-over test
    -fd_vsw <m/s>       switch threshold (default 1e-3)
    -fd_vback <m/s>     return threshold (default 1e-4)
    -fd_vmax_abort <m/s> a 2-D dynamic phase ends the run with an error above this slip rate or at a
                        non-finite one (default 1e3)
    -fd_tol <f>         window tolerance (default 1e-2; in-plane half plane 1e-3; in-plane whole
                        plane, pairs that are not parallel, e.g. a curved fault: 1e-4)
    -fd_ctol <f>        compression tolerance of the dense tables of non-parallel pairs,
                        relative to the window envelope (default 1e-5 fd_tol; 0: full windows)
    -fd_et <f>          collocation offset (default 1.0)
    -fd_xi <f>          variable-step factor (default 0.25)
    -fd_kmax <n>        largest substep multiple (default 64)
    -fd_cfl <f>         beta dt_min / dx (default 0.52 in-plane, 0.5 otherwise)
    -fd_lmax <n>        cap on the window in fine-grid lags (default 0: prototype bound)
    -fd_table_hash      diagnostic: print a hash of the bits of all 2-D tables (identical on any number of ranks)
    -fd_dump_mode <v>   diagnostic: when a slip rate first exceeds v m/s in a phase, write all rates
                        with positions to fd_mode_dump.dat (the shape of a growing mode)
    -fd_gate_tol <f>    static gate tolerance (default 0.05; abort at 5x)
    -fd_length_scale    geometry unit in metres (default 1.0)
    -fd_max_steps <n>   abort a dynamic phase beyond this many steps (default 2e6)
    -fd_dt_restart <s>  TS step after a phase (3-D default 1e-2; 2-D: only if given)
    -fd_conv <0|2>      history convolution: 0 direct sum, 2 hybrid: partitioned FFT for
                        short substeps, direct for long ones (about three times the memory;
                        default); the partitioned-only mode 1 was removed (2026-11-21)
    -fd_conv_block <n>  partition length in lags, a power of two (default 0: automatic)
    -fd_coarse <0|1>    1 (default): steps of kmax substeps start at multiples of kmax,
                        and once a pair's whole window consists of such steps its history
                        is summed over blocks of kmax with aggregated kernels (exact, kmax
                        times cheaper); 0: off
    -fd_back_eps <f>    0 (default): return to QD after the slip rate has stayed below
                        -fd_vback for one window; > 0: return once every slip rate has
                        changed by less than this fraction over one window and the
                        maximum is below -fd_back_vmax (default 0.5 vsw); see rsf_solve_fd.md
    -fd_snapshot_dt <s> 2-D: write all elements every s seconds of a phase to fd_phase_<n>_snap.bin, for movies
                        (default 0: off), while the largest slip rate is above -fd_snapshot_vmin (1e-2 m/s)
    -fd_stations i,j,.. global patch indices whose t, slip, slip rate, tau are written
                        during every phase to fd_phase_<n>_st<i>.dat; the final slip of
                        each phase goes to fd_phase_<n>_slip.dat (columns: index along
                        the fault, patch, slip, slip rate and psi at the end, peak slip
                        rate and its time after the switch)

  geometry restrictions of this version (refused with a message): 2-D
  elements (types 30 to 33) that form straight runs of equal, collinear
  elements with one common element size, or curved polylines (sizes within
  25 percent); full or half plane, antiplane half plane with vertical
  segments only; H-matrices (-use_hmatrix) for one 3-D plane only; aging or slip law
  (3-D: aging law);
  any number of MPI ranks (dense tables split by receiver rows, fd_plan.md M8); no -ve_mode.
*/
#include <unistd.h>
#include "fd_opts.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include "interact.h"
#include "properties.h"
#include "petsc_prototypes.h"
#include "rsf.h"
#include "fd.h"
#include "fd_march.h"
#include "fd3d.h"
extern double fd3d_layer_prof[4];

static PetscErrorCode fd_build_tables(struct interact_ctx *par, struct fd_vars *fd);
static PetscErrorCode fd_gate_static(struct interact_ctx *par, struct fd_vars *fd);
static void fd_dump_mode(struct fd_vars *fd, struct fd_sys *sy, struct fd_state *st, int k);
static PetscErrorCode fd_table_hash(struct fd_vars *fd);

/* the settings of fd_opts.h and the checks of fd_vars from the -fd_* options (they replace the
   FD_* environment variables of before 2026-12-06; usage in rsf_init.c and rsf_solve_fd.md) */
static PetscErrorCode fd_read_opts(struct fd_vars *fd)
{
  char val[256];
  PetscBool set;
  int k, r;
  const char *name;
  MPI_Comm node;
  PetscMPIInt nnode;
  PetscFunctionBeginUser;
  /* every setting of fd_opts.h under its own name (a switch without a value counts as 1) */
  for(k = 0; (name = fd_opts_name(k)) != NULL; k++){
    val[0] = 0;
    PetscCall(PetscOptionsGetString(NULL,NULL,name,val,sizeof(val),&set));
    if(!set)
      continue;
    r = fd_opts_set(name, val);
    PetscCheck(r > 0,PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"%s: bad value '%s'",name,val);
  }
  if(fd_opt.hp_mem <= 0.0){		/* a quarter of the machine's memory, shared by its ranks */
    PetscCallMPI(MPI_Comm_split_type(PETSC_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,&node));
    PetscCallMPI(MPI_Comm_size(node,&nnode));
    PetscCallMPI(MPI_Comm_free(&node));
    fd_opt.hp_mem = PetscMax(0.25*(double)sysconf(_SC_PHYS_PAGES)*(double)sysconf(_SC_PAGESIZE)/nnode,1e9);
  }
  fd->debug = PETSC_FALSE;
  fd->debug_reentry = PETSC_FALSE;
  fd->surf_trim = 0.0;
  fd->force_msurf = PETSC_FALSE;
  fd->no_poly = PETSC_FALSE;
  fd->mpi_allrows = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-fd_debug",&fd->debug,NULL));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-fd_debug_reentry",&fd->debug_reentry,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_surf_trim",&fd->surf_trim,NULL));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-fd_force_msurf",&fd->force_msurf,NULL));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-fd_no_poly",&fd->no_poly,NULL));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-fd_mpi_allrows",&fd->mpi_allrows,NULL));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* -fd_profile: the parts of a phase on this rank, and under MPI their spread over the ranks (the
   history without the gather is each rank's own rows, so its range shows the load balance) */
static PetscErrorCode fd_profile_report(struct fd_vars *fd)
{
  extern double fd_prof[8];
  double own, lo, hi, sum;
  int i;
  PetscFunctionBeginUser;
  own = fd_prof[0] - fd_prof[4];
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"FD_PROFILE phase: history %.1f s, static %.1f s, solve %.1f s, push %.1f s, other %.1f s (rank 0)\n",
      fd_prof[0],fd_prof[1],fd_prof[2],fd_prof[3],fd_prof[5]));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"FD_PROFILE phase: history parts: dense products %.1f s, their prefix moments %.1f s, the rest (other pairs, gather) %.1f s (rank 0)\n",
      fd_prof[7],fd_prof[6],fd_prof[0] - fd_prof[7] - fd_prof[6]));
  if(fd->mpi_size > 1){
    PetscCallMPI(MPI_Allreduce(&own,&lo,1,MPI_DOUBLE,MPI_MIN,PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(&own,&hi,1,MPI_DOUBLE,MPI_MAX,PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(&own,&sum,1,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"FD_PROFILE phase: own-row history over %d ranks: min %.1f s, mean %.1f s, max %.1f s (gather and waiting on rank 0: %.1f s)\n",
        fd->mpi_size,lo,sum/fd->mpi_size,hi,fd_prof[4]));
  }
  for(i = 0;i < 8;i++)
    fd_prof[i] = 0.0;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* stop if Is and In are H-matrices: the static check of the tables of most geometries reads the rows of dense ones */
static PetscErrorCode fd_need_dense(const struct med *medium, const char *what)
{
  PetscFunctionBeginUser;
  PetscCheck(medium->use_hmatrix == 0,PETSC_COMM_WORLD,PETSC_ERR_SUP,
	     "-use_hmatrix %d with -fd_mode 1, %s: the static check of the dynamic tables reads the rows of a dense Is (and In); leave -use_hmatrix out",(int)medium->use_hmatrix,what);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* set up the fully dynamic phases (-fd_mode 1): read the options, group the elements into segments
   (2-D: straight runs and polylines; 3-D: planes, strips or the multi-plane path), build the lag
   tables, check their static limit against interact's Is and In (the static gate), and allocate
   the marcher; called once after the QD system is assembled */
PetscErrorCode rsf_fd_setup(struct interact_ctx *par, PetscReal shear_modulus_si, PetscReal s_wave_speed_si)
{
  PetscBool set3;
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  struct fd_vars *fd;
  PetscInt mode = 0, i, n2d = 0, nanti = 0, n3d = 0;
  PetscBool set = PETSC_FALSE;
  PetscBool cfl_set = PETSC_FALSE;      /* -fd_cfl given */
  PetscBool tol_set = PETSC_FALSE;      /* -fd_tol given: no mode-dependent default */
  PetscMPIInt size;
  PetscFunctionBeginUser;
  rsf->fd = NULL;
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_mode",&mode,&set));
  if((!set) || (mode == 0))
    PetscFunctionReturn(PETSC_SUCCESS);
  /* restrictions of the first version */
  PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD,&size));
  PetscCheck(rsf->ve_np == 0,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: not combined with -ve_mode in this version");
  for(i = 0;i < medium->nrflt;i++){
    if((fault[i].type == TWO_DIM_SEGMENT_PLANE_STRAIN) || (fault[i].type == TWO_DIM_HALFPLANE_PLANE_STRAIN))
      n2d++;
    else if(fault[i].type == TWO_DIM_ANTIPLANE)
      nanti++;
    else if(fault[i].type == OKADA_PATCH)
      n3d++;
  }
  PetscCheck((n3d == 0) || (n3d == medium->nrflt),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: mixed 2-D and 3-D elements");
  /* MPI: the 3-D marcher splits its tables, histories and local solves over the ranks
     (fd_plan.md S2); the 2-D code runs on one rank */
  /* 2-D faults on several ranks (fd_plan.md M8): the dense lag tables are split by receiver rows */
  PetscCheck((n3d > 0) || ((n2d + nanti) == medium->nrflt),PETSC_COMM_WORLD,PETSC_ERR_SUP,
      "-fd_mode: all elements must be 2-D segments (plane strain or antiplane) in this version");
  PetscCheck((n2d == 0) || (nanti == 0),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: mixed in-plane and antiplane elements");
  PetscCall(PetscCalloc1(1,&fd));
  fd->mode = mode;
  fd->vsw = 1e-3;
  fd->vback = 1e-4;
  fd->tol = 1e-2;
  fd->et = 1.0;
  fd->xi = 0.25;
  fd->kmax = 64;
  fd->cfl = 0.5;
  fd->lmax = 0;
  fd->gate_tol = 0.05;
  fd->length_scale = 1.0;
  fd->max_steps = 2000000;
  fd->dt_restart = 1e-2;
  fd->conv = 2;
  fd->conv_block = 0;
  fd->back_eps = 0.0;
  fd->back_vmax = -1.0;
  fd->coarse = 1;
  fd->vmax_abort = 1e3;
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_vsw",&fd->vsw,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_vmax_abort",&fd->vmax_abort,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_vback",&fd->vback,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_tol",&fd->tol,&tol_set));
  fd->ctol = 1e-5*fd->tol;              /* 1e-7 unless -fd_tol is given (also for the half-plane default below) */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_ctol",&fd->ctol,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_et",&fd->et,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_xi",&fd->xi,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_kmax",&fd->kmax,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_cfl",&fd->cfl,&cfl_set));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_lmax",&fd->lmax,NULL));
  fd->dump_mode = -1.0;
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_dump_mode",&fd->dump_mode,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_gate_tol",&fd->gate_tol,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_length_scale",&fd->length_scale,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_max_steps",&fd->max_steps,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_dt_restart",&fd->dt_restart,&fd->dt_restart_set));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_conv",&fd->conv,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_conv_block",&fd->conv_block,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_back_eps",&fd->back_eps,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_coarse",&fd->coarse,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_back_vmax",&fd->back_vmax,NULL));
  fd->back_dyn = 0.0;
  fd->back_nwin = 10;
  fd->reentry = 1.0;
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_back_dyn",&fd->back_dyn,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_back_nwin",&fd->back_nwin,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_reentry",&fd->reentry,NULL));
  fd->hs_static = 0;
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_hs_static",&fd->hs_static,NULL));
  if(fd->back_vmax <= 0.0)
    fd->back_vmax = 0.5*fd->vsw;
  fd->vsw_eff = fd->vsw;
  fd->nl = 1;			/* second-order time marching (Noda et al. 2020) by default */
  fd->layer_w = 0;
  fd->layer_m = 2;
  fd->layer_margin = -1;
  fd->surface_opt = 0;
  fd->surf_ext = -1;
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_surface",&fd->surface_opt,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_surface_ext",&fd->surf_ext,NULL));
  fd->surf_m = 4;
  fd->surf_grade = 1;
  fd->surf_extend = -1;
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_surface_extend",&fd->surf_extend,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_surface_grade",&fd->surf_grade,NULL));
  {
    set = PETSC_FALSE;
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_surface_m",&fd->surf_m,&set));
    fd->strips_opt = 0;
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_strips",&fd->strips_opt,NULL));
    fd->surf_band = 0.0;
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_surface_band",&fd->surf_band,NULL));
    fd->surf_m_default = set ? PETSC_FALSE : PETSC_TRUE;
  }
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_layer",&fd->layer_w,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_layer_m",&fd->layer_m,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_layer_margin",&fd->layer_margin,NULL));
  fd->kmax3 = 0;
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_kmax3",&fd->kmax3,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_nl",&fd->nl,NULL));
  PetscCall(fd_read_opts(fd));
  PetscCall(fd_snapshot_options(fd));
  PetscCheck((n3d == 0) || (fd->snap_dt == 0.0),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_snapshot_dt is for 2-D faults only");
  fd->nstat = 16;
  PetscCall(PetscOptionsGetIntArray(NULL,NULL,"-fd_stations",fd->stat,&fd->nstat,&set));
  if(!set)
    fd->nstat = 0;
  for(i = 0;i < fd->nstat;i++)
    PetscCheck((fd->stat[i] >= 0) && (fd->stat[i] < medium->nrflt),PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,
	       "-fd_stations: no element %ld (0 to %ld)",(long)fd->stat[i],(long)medium->nrflt - 1);
  PetscCheck(fd->vback < fd->vsw,PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"-fd_vback must be below -fd_vsw");
  /* settings of the quasi-dynamic part that a dynamic phase does not follow: refused, not ignored */
  if(fd->mode == 1){
    if(n3d == 0)
      PetscCall(fd_need_dense(medium,"2-D faults"));     /* 3-D: decided with the geometry */
    PetscCheck(rsf->law_vec == NULL,PETSC_COMM_WORLD,PETSC_ERR_SUP,
	       "-state_law_file with -fd_mode 1: the dynamic phases use one state evolution law for all patches (-state_law)");
    PetscCheck(fabs(rsf->shear_mod_over_2cs_si_for_damping*2.0*s_wave_speed_si/shear_modulus_si - 1.0) < 1e-10,PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
	       "-rd_fac other than 1 with -fd_mode 1: the dynamic phases radiate with G/(2 cs), so the two parts would not fit together");
    PetscCheck(!(rsf->limit_sigma && rsf->calc_sigma_dot),PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
	       "-limit_sigma is not applied in the dynamic phases (-fd_mode 1); use -sigma_floor for a lower limit");
  }
  PetscCheck(fd->kmax >= 1 && fd->kmax <= 32768 && (fd->kmax & (fd->kmax - 1)) == 0,PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"-fd_kmax must be a power of two up to 32768");
  if(n3d > 0){
    PetscCheck(rsf->state_law == RSF_AGING_LAW,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: 3-D faults with the aging law only (-state_law 1) in this version");
    /* 3-D: square elements on one or several planar faults, whole or half space (fd3d_*.c; the
       geometries that are possible are checked in fd3d_setup_from_geometry) */
    fd->dim3 = PETSC_TRUE;
    {
      /* 3-D defaults for speed (fd_plan.md L2, L3), unless given: quasi-steady hand-back,
	 hand-back by traction difference (10 kPa), re-entry only above 10 vsw until the
	 peak rate has dropped below the hand-back limit */
      PetscCall(PetscOptionsHasName(NULL,NULL,"-fd_back_eps",&set3));
      if(!set3)
        fd->back_eps = 0.05;
      PetscCall(PetscOptionsHasName(NULL,NULL,"-fd_back_dyn",&set3));
      if(!set3)
        fd->back_dyn = 1e4;
      PetscCall(PetscOptionsHasName(NULL,NULL,"-fd_reentry",&set3));
      if(!set3)
        fd->reentry = 10.0;
    }
    fd->mu = shear_modulus_si;
    fd->beta = s_wave_speed_si;
    fd->nu = medium->elastic.poisson;
    fd->rho = fd->mu/(fd->beta*fd->beta);
    fd->alpha = fd->beta*sqrt(2.0*(1.0 - fd->nu)/(1.0 - 2.0*fd->nu));
    rsf->fd = fd;
    PetscCall(fd3d_setup_from_geometry(par,fd));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D fully dynamic extension, mode %d, %s, vsw %.1e vback %.1e m/s, fixed fine steps, %s time marching\n",
        (int)fd->mode,fd->mirror3 ? "half space (mirror-image free surface, exact static Is)" : (fd->surf3 ? "half space (virtual free surface, exact static Is)" : "whole space"),(double)fd->vsw,(double)fd->vback,fd->nl ? "second-order (-fd_nl 1)" : "first-order"));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  /* medium: shear modulus and S speed from the run settings (SI), Poisson from interact */
  fd->mode2d = (nanti > 0) ? FD_MODE_ANTIPLANE : FD_MODE_INPLANE;
  fd->halfplane = PETSC_FALSE;
  for(i = 0;i < medium->nrflt;i++)
    if(fault[i].type == TWO_DIM_HALFPLANE_PLANE_STRAIN)
      fd->halfplane = PETSC_TRUE;
  if((fd->mode2d == FD_MODE_ANTIPLANE) && (!medium->full_space))
    fd->halfplane = PETSC_TRUE;
  /* in-plane half plane: exact half-plane kernels, the full-plane tables plus the waves reflected
     at the traction-free surface (fd_hpdwn.c, fd_plan.md M10); image sources exist for antiplane
     only */
  fd->hpdwn = PETSC_FALSE;
  if(fd->halfplane && (fd->mode2d == FD_MODE_INPLANE)){
    fd->hpdwn = PETSC_TRUE;
    fd->halfplane = PETSC_FALSE;
  }
  /* in-plane half plane: window tolerance 1e-3 by default. At 1e-2 single ruptures keep a potency
     excess of 1.5 percent against sem2dpack that does not shrink with the element size; at 1e-3 it
     converges (1.015 / 1.010 / 1.006 / 1.003 at 200 / 100 / 50 / 25 m) for 10 to 15 percent more
     time (fully_dynamic/docs/history/fd_2d_validation.md, 2026-12-21). Elsewhere 1e-2 stays. */
  if(fd->hpdwn && !tol_set)
    fd->tol = 1e-3;
  /* whole plane, in-plane, pairs that are not parallel: each element pair has its own window (parallel
     pairs share the longest one), and at 1e-2 those of near elements end too early: 17 percent too much
     slip on a curved fault against the space-time solution of Romanet and Ozawa (2021), 2.1 percent at
     1e-3, 0.8 at 1e-4, 0.3 at 1e-5 (fully_dynamic/docs/history/fd_2d_validation.md, 2026-12-22). In the half
     plane -fd_hp_keep keeps those lags. */
  fd->tol_dense = fd->tol;
  /* in-plane: the slip-rate error against other codes peaks at 0.5 (SCEC TPV14-2D 48 percent at 100 m, 17 at 0.52; TPV210-2D 28 and 18;
     fully_dynamic/docs/fd_2d_validation_matrix.md, 2026-12-25). Antiplane: no difference; 3-D: not tested */
  if((fd->mode2d == FD_MODE_INPLANE) && !cfl_set)
    fd->cfl = 0.52;
  if((fd->mode2d == FD_MODE_INPLANE) && !fd->hpdwn && !tol_set)
    fd->tol_dense = 1e-4;
  fd_tables_set_halfplane(fd->hpdwn ? 1 : 0);
  PetscCheck((rsf->state_law == RSF_AGING_LAW) || (rsf->state_law == RSF_SLIP_LAW),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: aging law (-state_law 1) or slip law (-state_law 2) only in this version");
  PetscCheck(!fd->hpdwn || (fd->et == 1.0),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_et: the waves reflected at the surface (in-plane half plane) are for -fd_et 1 only");
  fd->mu = shear_modulus_si;
  fd->beta = s_wave_speed_si;
  fd->nu = medium->elastic.poisson;
  fd->rho = fd->mu/(fd->beta*fd->beta);
  fd->alpha = fd->beta*sqrt(2.0*(1.0 - fd->nu)/(1.0 - 2.0*fd->nu));
  fd->nphase = 0;
  fd->nflag = 0;
  rsf->fd = fd;
  PetscCall(fd_build_tables(par,fd));
  PetscCall(fd_gate_static(par,fd));
  /* accepted-step record for the history seeding */
  fd->nrec = 64;
  fd->irec = 0;
  fd->nrec_used = 0;
  PetscCall(PetscMalloc2(fd->nrec,&fd->rec_t,(size_t)fd->nrec*fd->sys->N,&fd->rec_v));   /* with the surface unknowns */
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,
      "rsf_fd_setup: fully dynamic extension, mode %d, %s%s, %ld segments, dt_min %.3e s, "
      "vsw %.1e vback %.1e m/s, tol %.1e, et %.2f, xi %.2f, kmax %d, tables %.1f MB, fft %s\n",
      (int)fd->mode,fd->mode2d == FD_MODE_ANTIPLANE ? "antiplane" : "in-plane",fd->halfplane ? " half plane (image sources)" : (fd->hpdwn ? ((fd_opt.hp_method == FD_HP_DWN) ? " half plane (exact kernels, reflected waves by DWN)" : " half plane (exact kernels, reflected waves by Cagniard-de Hoop)") : ""),(long)fd->segs->nseg,(double)fd->dt_min,
      (double)fd->vsw,(double)fd->vback,(double)fd->tol,(double)fd->et,(double)fd->xi,(int)fd->kmax,
      (double)fd->nbytes/1048576.0,fd_fft_backend()));
  PetscFunctionReturn(PETSC_SUCCESS);
}


/* static operator for the 3-D marcher: interact's exact Is (also in a half space),
   in the marcher's element order */
static PetscErrorCode fd_full_scatter(Vec X, VecScatter *sc, Vec *Xall, PetscScalar **x);
/* full copy of a distributed vector on every rank (MPI) or the array itself (one rank) */
static PetscErrorCode fd_full_get(Vec X, VecScatter *sc, Vec *Xall, PetscScalar **x)
{
  PetscMPIInt size;
  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_size(PetscObjectComm((PetscObject)X),&size));
  if(size == 1){
    PetscCall(VecGetArray(X,x));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  return fd_full_scatter(X,sc,Xall,x);
}
/* read-only variant: on one rank the vector's state is not touched (VecGetArrayRead), so the
   QD integrator sees exactly what it saw before */
static PetscErrorCode fd_full_get_read(Vec X, VecScatter *sc, Vec *Xall, PetscScalar **x)
{
  PetscMPIInt size;
  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_size(PetscObjectComm((PetscObject)X),&size));
  if(size == 1){
    PetscCall(VecGetArrayRead(X,(const PetscScalar **)x));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  return fd_full_scatter(X,sc,Xall,x);
}
/* read access to the whole QD state on every rank (one rank: the vector itself, else a scatter to
   all, fd_full_scatter) */
static PetscErrorCode fd_full_put_read(Vec X, VecScatter *sc, Vec *Xall, PetscScalar **x)
{
  PetscMPIInt size;
  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_size(PetscObjectComm((PetscObject)X),&size));
  if(size == 1){
    PetscCall(VecRestoreArrayRead(X,(const PetscScalar **)x));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  (void)sc;
  PetscCall(VecRestoreArray(*Xall,x));
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* gather the whole QD state onto every rank (the scatter is created on first use and kept) */
static PetscErrorCode fd_full_scatter(Vec X, VecScatter *sc, Vec *Xall, PetscScalar **x)
{
  PetscFunctionBeginUser;
  if(!*sc)
    PetscCall(VecScatterCreateToAll(X,sc,Xall));
  PetscCall(VecScatterBegin(*sc,X,*Xall,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecScatterEnd(*sc,X,*Xall,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecGetArray(*Xall,x));
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* release; write = 1 copies the (replicated) full array back into the owned parts of X */
static PetscErrorCode fd_full_put(Vec X, VecScatter *sc, Vec *Xall, PetscScalar **x, int write)
{
  PetscMPIInt size;
  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_size(PetscObjectComm((PetscObject)X),&size));
  if(size == 1){
    PetscCall(VecRestoreArray(X,x));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  PetscCall(VecRestoreArray(*Xall,x));
  if(write){
    PetscCall(VecScatterBegin(*sc,*Xall,X,INSERT_VALUES,SCATTER_REVERSE));
    PetscCall(VecScatterEnd(*sc,*Xall,X,INSERT_VALUES,SCATTER_REVERSE));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* the accepted-step record interpolated at time t: slip rates of the N marcher cells, 0 without a record */
static void fd_record_interp(struct fd_vars *fd, PetscReal t, int N, double *V)
{
  int n = fd->nrec_used, i, i0, i1, j;
  double w;
  PetscReal *tt = fd->rec_t;
  int idx;
  if(n == 0){
    for(j = 0;j < N;j++)
      V[j] = 0.0;
    return;
  }
  /* records are stored cyclically; find the two bracketing entries (times increase) */
  i0 = -1;
  i1 = -1;
  for(i = 0;i < n;i++){
    idx = (fd->irec - n + i + fd->nrec) % fd->nrec;
    if(tt[idx] <= t)
      i0 = idx;
    if((tt[idx] >= t) && (i1 < 0))
      i1 = idx;
  }
  if(i0 < 0)
    i0 = (fd->irec - n + fd->nrec) % fd->nrec;
  if(i1 < 0)
    i1 = (fd->irec - 1 + fd->nrec) % fd->nrec;
  w = (tt[i1] > tt[i0]) ? (t - tt[i0])/(tt[i1] - tt[i0]) : 0.0;
  if(w < 0.0)
    w = 0.0;
  if(w > 1.0)
    w = 1.0;
  for(j = 0;j < N;j++)
    V[j] = (1.0 - w)*fd->rec_v[(size_t)i0*N + j] + w*fd->rec_v[(size_t)i1*N + j];
}

/* friction of a 3-D marcher from interact's patches: cell i is patch gs[i], or a locked cell without a patch if gs[i] < 0 */
static PetscErrorCode fd3d_set_friction(struct fd3d *f, const struct rsf_vars *rsf, const struct flt *fault, PetscInt nl, const PetscInt *gs, int N)
{
  int i;
  PetscInt g;
  PetscFunctionBeginUser;
  f->law = 1;
  f->f0 = rsf->f0;
  f->V0 = rsf->v0;
  f->nl = (int)nl;
  PetscCall(PetscMalloc4(N,&f->a,N,&f->b,N,&f->Lc,N,&f->theta));
  f->locked = (int *)calloc(N,sizeof(int));
  PetscCheck(f->locked,PETSC_COMM_SELF,PETSC_ERR_MEM,"rsf_fd_setup: 3-D marcher allocation failed");
  for(i = 0;i < N;i++){
    g = gs[i];
    if(g >= 0){
      f->a[i] = fault[g].mu_sa;
      f->b[i] = fault[g].mu_db;
      f->Lc[i] = rsf->dc_vec ? rsf->dc_vec[g] : rsf->dc;
    } else{
      f->a[i] = 0.01;
      f->b[i] = 0.01;
      f->Lc[i] = 1.0;
      f->locked[i] = 1;
      f->theta[i] = 1.0;
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* out = fac M delta, slip and traction in marcher order, M = Is or In */
static PetscErrorCode fd3d_static_apply(struct fd_vars *fd, Mat M, double fac, const double *delta, double *out)
{
  PetscScalar *a, *b;
  PetscInt lo, hi;
  int i, n = fd->f3->N;
  PetscFunctionBeginUser;
  PetscCall(VecGetOwnershipRange(fd->v3a,&lo,&hi));
  PetscCall(VecGetArray(fd->v3a,&a));
  for(i = 0;i < n;i++)
    if((fd->g_of_s[i] >= lo) && (fd->g_of_s[i] < hi))
      a[fd->g_of_s[i] - lo] = delta[i];
  PetscCall(VecRestoreArray(fd->v3a,&a));
  PetscCall(MatMult(M,fd->v3a,fd->v3b));
  PetscCall(fd_full_get_read(fd->v3b,&fd->sc3,&fd->v3all,&b));
  for(i = 0;i < n;i++)
    out[i] = fac*PetscRealPart(b[fd->g_of_s[i]]);
  PetscCall(fd_full_put_read(fd->v3b,&fd->sc3,&fd->v3all,&b));
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* the static shear tractions of slip delta by interact's Is (callback of the 3-D static gate) */
static void fd3d_static_is(void *ctx, const double *delta, double *out)
{
  struct interact_ctx *par = (struct interact_ctx *)ctx;
  PetscCallAbort(PETSC_COMM_WORLD,fd3d_static_apply(par->medium->rsf->fd,par->medium->Is,1.0,delta,out));
}
/* exact static normal traction (tension positive) of the phase slip: -In delta (In: compression positive) */
static void fd3d_static_in(void *ctx, const double *delta, double *out)
{
  struct interact_ctx *par = (struct interact_ctx *)ctx;
  PetscCallAbort(PETSC_COMM_WORLD,fd3d_static_apply(par->medium->rsf->fd,par->medium->In,-1.0,delta,out));
}

/* 3-D dynamic phase (fd3d_*.c), counterpart of fd_run_phase: fixed fine steps */

/* 3-D phase for two parallel planes: as fd3d_run_phase, both marchers stepped together by
   fd3d_pair_step (fixed fine steps), combined index p*N + i, locked cells skipped */
static PetscErrorCode fd3d_run_phase_pair(TS ts, struct interact_ctx *par, struct fd_vars *fd, PetscReal t, Vec X, PetscReal *t_end)
{
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  struct fd3d *fm[2] = {fd->f3, fd->f3b};
  struct fd3d_pair *pp = fd->pair3;
  PetscScalar *x;
  int N = fd->f3->N, NT = 2*N, i, p, g, l, a, nsteps = 0, L = fd->tab3->L, ndyn_quiet = 0;
  double dt = fd->tab3->dt, eta = 0.5*fd->mu/fd->beta, vmax, vpeak = 0.0, below = 0.0, slipsum = 0.0, *vtmp, *load[2], *vref, t_wall0, t_wall1;
  struct fd3d *f;
  double tl;
  double trel;
  int s;
  double dmax;
  double *s0;
  double *s1;
  double qd;
  double dd;
  int quiet;
  double slip[2];
  int cnt[2];
  PetscFunctionBeginUser;
  (void)ts;
  PetscCall(PetscTime(&t_wall0));
  PetscCall(PetscMalloc4(NT,&vtmp,N,&load[0],N,&load[1],NT,&vref));
  for(p = 0;p < 2;p++)
    fd3d_reset(fm[p]);
  PetscCall(fd_full_get(X,&fd->scX,&fd->Xall,&x));
  vmax = 0.0;
  for(p = 0;p < 2;p++)
    for(i = 0;i < N;i++){
      f = fm[p];
      g = fd->g_of_s[p*N + i];
      if(g < 0){
        f->sigma[i] = 0.0;
        f->V[i] = 0.0;
        f->tau0[i] = 0.0;
        pp->sig0[p][i] = 0.0;
        continue;
      }
      f->sigma[i] = x[4*g+2];
      pp->sig0[p][i] = x[4*g+2];
      f->V[i] = rsf_patch_velocity(x + 4*g,fault[g].mu_sa,medium);
      f->theta[i] = f->Lc[i]/f->V0*exp(x[4*g]/f->b[i]);
      f->tau0[i] = rsf_patch_shear_stress(x + 4*g,rsf) + eta*f->V[i];
      if(fabs(f->V[i]) > vmax)
        vmax = fabs(f->V[i]);
    }
  /* history from the accepted-step record (combined order) */
  for(l = L;l >= 1;l--){
    tl = t - l*dt;
    fd_record_interp(fd,tl,NT,vtmp);
    for(p = 0;p < 2;p++)
      fd3d_push(fm[p],vtmp + p*N);
  }
  PetscCall(fd_stations_open(fd,NT));
  for(;;){
    trel = fm[0]->time + dt;
    for(p = 0;p < 2;p++)
      for(i = 0;i < N;i++){
        g = fd->g_of_s[p*N + i];
        load[p][i] = (g >= 0) ? fault[g].sinc[0]*trel : 0.0;
      }
    fd3d_pair_step(pp,load[0],load[1]);
    nsteps++;
    for(a = 0;a < fd->nstat;a++)
      if(fd->sstat[a] >= 0 && fd->fstat[a]){
        f = fm[fd->sstat[a]/N];
        s = fd->sstat[a]%N;
        fprintf(fd->fstat[a],"%.10e %.10e %.10e %.10e %.6e\n",f->time,f->delta[s],f->V[s],f->tau[s],f->sigma[s]);
      }
    vmax = 0.0;
    for(p = 0;p < 2;p++)
      for(i = 0;i < N;i++)
        if(fabs(fm[p]->V[i]) > vmax)
          vmax = fabs(fm[p]->V[i]);
    if(vmax > vpeak)
      vpeak = vmax;
    if(fd->back_dyn > 0.0 && vmax < fd->vsw*(fd->reentry > 1.0 ? fd->reentry : 1.0) && pp->static_fn){
      /* as in fd3d_run_phase: FD traction against the QD traction of both planes */
      dmax = 0.0;
      s0 = vtmp;
      s1 = vtmp + N;
      pp->static_fn(pp->static_ctx, fm[0]->delta, fm[1]->delta, s0, s1);
      for(p = 0;p < 2;p++)
        for(i = 0;i < N;i++){
          if(fm[p]->locked[i])
            continue;
          qd = fm[p]->tau0[i] + (p ? s1[i] : s0[i]) + load[p][i] - eta*fm[p]->V[i];
          dd = fabs(fm[p]->tau[i] - qd);
          if(dd > dmax)
            dmax = dd;
        }
      if(dmax < fd->back_dyn)
        ndyn_quiet++;
      else
        ndyn_quiet = 0;
      if(ndyn_quiet >= fd->back_nwin)
        break;
    }
    if(fd->back_eps > 0.0){
      quiet = (vmax < fd->back_vmax);
      if(quiet && (below > 0.0))
        for(p = 0;p < 2 && quiet;p++)
          for(i = 0;i < N;i++)
            if(fabs(fm[p]->V[i] - vref[p*N + i]) > fd->back_eps*(fabs(vref[p*N + i]) + fd->vback)){
              quiet = 0;
              break;
            }
      if(!quiet || (below == 0.0)){
        for(p = 0;p < 2;p++)
          memcpy(vref + p*N,fm[p]->V,sizeof(double)*N);
        below = quiet ? 1e-30 : 0.0;
      }else
        below += dt;
    }else{
      if(vmax < fd->vback)
        below += dt;
      else
        below = 0.0;
    }
    if(below >= L*dt)
      break;
    PetscCheck(nsteps < fd->max_steps,PETSC_COMM_WORLD,PETSC_ERR_CONV_FAILED,
        "rsf_fd: 3-D phase exceeded -fd_max_steps = %ld steps (t - t_switch %g s, max V %g)",(long)fd->max_steps,fm[0]->time,vmax);
  }
  fd_stations_close(fd);
  {
    slip[0] = 0;
    slip[1] = 0;
    cnt[0] = 0;
    cnt[1] = 0;
    for(p = 0;p < 2;p++)
      for(i = 0;i < N;i++){
        f = fm[p];
        g = fd->g_of_s[p*N + i];
        if(g < 0)
          continue;
        x[4*g] = f->b[i]*log(f->V0*f->theta[i]/f->Lc[i]); /* without f0 */
        x[4*g+3] += f->delta[i];
        if(pp->normal_coupling)
          x[4*g+2] = f->sigma[i];
        x[4*g+1] = f->tau[i] - rsf->f0*x[4*g+2];
        if(fd->debug_reentry && (!isfinite(x[4*g]) || !isfinite(x[4*g+1]) || !(x[4*g+2] > 0.0)))
          PetscCall(PetscPrintf(PETSC_COMM_WORLD,"hand-back: patch %d plane %d cell %d: psi %g tau %g sigma %g theta %g V %g\n",g,p,i,(double)(x[4*g] + rsf->f0),(double)rsf_patch_shear_stress(x + 4*g,rsf),(double)x[4*g+2],f->theta[i],f->V[i]));
        slip[p] += f->delta[i];
        cnt[p]++;
        slipsum += f->delta[i];
      }
    PetscCall(fd_full_put(X,&fd->scX,&fd->Xall,&x,1));
    *t_end = t + fm[0]->time;
    PetscCall(PetscTime(&t_wall1));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd: 3-D phase %ld (two planes): t %.8f yr, %d steps over %.1f s, peak slip rate %.3f m/s, mean slip %.4f m (plane 1) and %.4f m (plane 2), wall %.1f s\n",
        (long)fd->nphase + 1,(double)(t/SEC_PER_YEAR),nsteps,fm[0]->time,vpeak,slip[0]/(cnt[0] > 0 ? cnt[0] : 1),slip[1]/(cnt[1] > 0 ? cnt[1] : 1),t_wall1 - t_wall0));
  }
  PetscCall(PetscFree4(vtmp,load[0],load[1],vref));
  PetscFunctionReturn(PETSC_SUCCESS);
}


/* ---------------- several planes of any orientation (fd_plan.md G2) ----------------
   plane p: frame e1 = interact's strike vector, e3 = interact's normal, e2 = e3 x e1 (so the
   kernels' +e3 side is interact's positive side, see P2), slip along e1 (strike slip) or e2
   (dip slip, sign sgn3[p] = sign(e2 . t_dip)); the marcher's slip, rate and shear traction
   are sgn3[p] times interact's. Combined element index off3[p] + i (locked cells: -1). */
static void fd3d_multi_apply(struct interact_ctx *par, Mat A, double **din, double **out, int normal)
{
  struct fd_vars *fd = par->medium->rsf->fd;
  struct fd3d_multi *m = fd->multi3;
  PetscScalar *a, *b;
  PetscInt lo, hi;
  int p, i;
  int g;
  PetscCallAbort(PETSC_COMM_WORLD,VecGetOwnershipRange(fd->v3a,&lo,&hi));
  PetscCallAbort(PETSC_COMM_WORLD,VecGetArray(fd->v3a,&a));
  for(p = 0;p < m->np;p++)
    for(i = 0;i < m->f[p]->N;i++){
      g = fd->g_of_s[fd->off3[p] + i];
      if((g >= lo) && (g < hi))
        a[g - lo] = fd->sgn3[p]*din[p][i];          /* interact's slip */
    }
  PetscCallAbort(PETSC_COMM_WORLD,VecRestoreArray(fd->v3a,&a));
  PetscCallAbort(PETSC_COMM_WORLD,MatMult(A,fd->v3a,fd->v3b));
  PetscCallAbort(PETSC_COMM_WORLD,fd_full_get_read(fd->v3b,&fd->sc3,&fd->v3all,&b));
  for(p = 0;p < m->np;p++)
    if(out[p])
      for(i = 0;i < m->f[p]->N;i++){
        g = fd->g_of_s[fd->off3[p] + i];
        out[p][i] = (g < 0) ? 0.0 : (normal ? -PetscRealPart(b[g]) : fd->sgn3[p]*PetscRealPart(b[g]));
      }
  PetscCallAbort(PETSC_COMM_WORLD,fd_full_put_read(fd->v3b,&fd->sc3,&fd->v3all,&b));
}
/* the static shear tractions by Is for several planes (callback of the multi-plane gate) */
static void fd3d_multi_static_is(void *ctx, double **delta, double **out)
{
  struct interact_ctx *par = (struct interact_ctx *)ctx;
  fd3d_multi_apply(par,par->medium->Is,delta,out,0);
}
/* the static normal tractions on plane p by In (callback of the multi-plane gate) */
static void fd3d_multi_static_in(void *ctx, int p, double **delta, double *out)
{
  struct interact_ctx *par = (struct interact_ctx *)ctx;
  double *o[FD3D_MULTI_MAX];
  int q;
  for(q = 0;q < par->medium->rsf->fd->multi3->np;q++)
    o[q] = (q == p) ? out : NULL;
  fd3d_multi_apply(par,par->medium->In,delta,o,1);
}


/* several dipping (or vertical) faults sharing the strike direction in a half space, with one
   virtual surface (fd_plan.md G3b). Local frame x' = strike of patch 0, y' = z x x', z up;
   plane p: up-dip direction u_p in (y', z), dip angle d_p = atan2(u_z, u_y) in (0, 180]; one
   lattice along x' for all planes; rows down dip from each plane's top; marcher slip =
   interact's slip (fsign_p = sign of the normal times sign of the slip direction in the
   kernel frame, see P2), so sgn3 = 1. */
static PetscErrorCode fd3d_setup_msurf(struct interact_ctx *par, struct fd_vars *fd)
{
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  PetscInt n = medium->nrflt, mgo = 4, mo = 2;
  double ls = fd->length_scale, dx = 2.0*fault[0].l*ls, ex[3], ey[3], O[3], *xp, *rowc, xmin = 1e300, xmax = -1e300;
  double u[FD3D_MULTI_MAX][2], dipd[FD3D_MULTI_MAX], ytop[FD3D_MULTI_MAX], ztop[FD3D_MULTI_MAX], fsg[FD3D_MULTI_MAX], rmin[FD3D_MULTI_MAX], rmax[FD3D_MULTI_MAX];
  double ylo = 1e300, yhi = -1e300;
  int *plane, np = 0, rep[FD3D_MULTI_MAX], i, k, p, nx, nz[FD3D_MULTI_MAX], comp = (rsf->slip_mode == STRIKE) ? 1 : 2, m, mg, nxs, nys, Lsf;
  struct fd3d *fp[FD3D_MULTI_MAX];
  double nrm;
  double d[3];
  double yl;
  double zl;
  double c;
  double dn;
  double nl[2];
  double uy;
  double uz;
  double un;
  double e3l[2];
  double sn;
  double st;
  int nzm;
  int nzp;
  double rr;
  double perp;
  double yb;
  int ii;
  int jj;
  int s;
  struct fd3d *f;
  int N;
  double hx;
  double y0;
  double ys;
  double *yc;
  double *wy;
  double zmax;
  double band;
  int k2;
  int kept;
  int near;
  struct fd3d_layer *ly;
  PetscMPIInt sz;
  PetscFunctionBeginUser;
  (void)mo;
  (void)mgo;
  m = (int)fd->surf_m;                                 /* as the one-fault surface: -fd_surface_m (stability band), -fd_surface_ext */
  for(k = 0;k < 3;k++){
    ex[k] = fault[0].t_strike[k];
    O[k] = fault[0].x[k]*ls;
  }
  {
    nrm = sqrt(ex[0]*ex[0] + ex[1]*ex[1]);
    PetscCheck(nrm > 1e-9,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: horizontal strike needed");
    ex[0] /= nrm;
    ex[1] /= nrm;
    ex[2] = 0.0;
  }
  ey[0] = -ex[1];
  ey[1] = ex[0];
  ey[2] = 0.0;               /* z x x' */
  PetscCall(PetscMalloc3(n,&xp,n,&rowc,n,&plane));
  for(i = 0;i < n;i++){
    PetscCheck(fabs(fabs(fault[i].t_strike[0]*ex[0] + fault[i].t_strike[1]*ex[1] + fault[i].t_strike[2]*ex[2]) - 1.0) < 1e-9,PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "-fd_mode: dipping faults in a half space must share the strike direction (patch %d; fd_plan.md G3b)",i);
    plane[i] = -1;
    for(p = 0;p < np;p++){
      c = fabs(fault[i].normal[0]*fault[rep[p]].normal[0] + fault[i].normal[1]*fault[rep[p]].normal[1] + fault[i].normal[2]*fault[rep[p]].normal[2]);
      dn = 0.0;
      for(k = 0;k < 3;k++)
        dn += (fault[i].x[k] - fault[rep[p]].x[k])*ls*fault[rep[p]].normal[k];
      if((c > 1.0 - 1e-9) && (fabs(dn) < 1e-6*dx)){
        plane[i] = p;
        break;
      }
    }
    if(plane[i] < 0){
      nl[0] = fault[i].normal[0]*ey[0] + fault[i].normal[1]*ey[1];
      nl[1] = fault[i].normal[2];
      uy = -nl[1];
      uz = nl[0];   /* u perpendicular to n in (y', z) */
      PetscCheck(np < FD3D_MULTI_MAX,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: at most %d 3-D planes",FD3D_MULTI_MAX);
      if((uz < -1e-12) || ((fabs(uz) <= 1e-12) && (uy < 0.0))){
        uy = -uy;
        uz = -uz;
      }
      {
        un = sqrt(uy*uy + uz*uz);
        uy /= un;
        uz /= un;
      }
      u[np][0] = uy;
      u[np][1] = uz;
      dipd[np] = atan2(uz, uy)*180.0/M_PI;
      {
        /* sign: kernel frame F = (x', u, x' x u); interact's normal and slip direction there */
        e3l[0] = -uz;
        e3l[1] = uy;
        sn = (nl[0]*e3l[0] + nl[1]*e3l[1]) > 0.0 ? 1.0 : -1.0;
        if(comp == 1)
          st = (fault[i].t_strike[0]*ex[0] + fault[i].t_strike[1]*ex[1] + fault[i].t_strike[2]*ex[2]) > 0.0 ? 1.0 : -1.0;
        else
          st = ((fault[i].t_dip[0]*ey[0] + fault[i].t_dip[1]*ey[1])*uy + fault[i].t_dip[2]*uz) > 0.0 ? 1.0 : -1.0;
        fsg[np] = sn*st;
      }
      rmin[np] = 1e300;
      rmax[np] = -1e300;
      rep[np] = i;
      plane[i] = np;
      np++;
    }
    p = plane[i];
    for(k = 0;k < 3;k++)
      d[k] = fault[i].x[k]*ls - O[k];
    xp[i] = d[0]*ex[0] + d[1]*ex[1] + d[2]*ex[2];
    yl = d[0]*ey[0] + d[1]*ey[1];
    zl = fault[i].x[2]*ls;
    rowc[i] = -(yl*u[p][0] + zl*u[p][1]);                    /* down-dip coordinate */
    if(xp[i] < xmin)
      xmin = xp[i];
    if(xp[i] > xmax)
      xmax = xp[i];
    if(rowc[i] < rmin[p])
      rmin[p] = rowc[i];
    if(rowc[i] > rmax[p])
      rmax[p] = rowc[i];
  }
  PetscCheck(np >= 2,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: fd3d_setup_msurf needs two or more planes");
  {
    nzm = 2;
    for(p = 0;p < np;p++){
      nzp = (int)floor((rmax[p] - rmin[p])/dx + 0.5) + 1;
      if(nzp > nzm)
        nzm = nzp;
    }
    mg = (int)(fd->surf_ext > 0 ? fd->surf_ext : nzm);
  }
  nx = (int)floor((xmax - xmin)/dx + 0.5) + 1;
  fd->n3tot = 0;
  for(p = 0;p < np;p++){
    nz[p] = (int)floor((rmax[p] - rmin[p])/dx + 0.5) + 1;
    fd->off3[p] = fd->n3tot;
    fd->n3tot += nx*nz[p];
    /* the plane's offset along its normal in (y', z): any of its patches */
    {
      for(k = 0;k < 3;k++)
        d[k] = fault[rep[p]].x[k]*ls - O[k];
      yl = d[0]*ey[0] + d[1]*ey[1];
      zl = fault[rep[p]].x[2]*ls;
    }
    perp = yl*(-u[p][1]) + zl*u[p][0];                       /* component along e3l = (-uz, uy) */
    rr = rmin[p] - 0.5*dx;                                   /* top edge, down-dip coordinate */
    ytop[p] = -rr*u[p][0] + perp*(-u[p][1]);
    ztop[p] = -rr*u[p][1] + perp*u[p][0];
    PetscCheck(ztop[p] <= 1e-6*dx,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: plane %d above the surface",p);
    {
      yb = ytop[p] - nz[p]*dx*u[p][0];
      if(fmin(ytop[p],yb) < ylo)
        ylo = fmin(ytop[p],yb);
      if(fmax(ytop[p],yb) > yhi)
        yhi = fmax(ytop[p],yb);
    }
  }
  PetscCall(PetscMalloc1(fd->n3tot,&fd->g_of_s));
  for(i = 0;i < fd->n3tot;i++)
    fd->g_of_s[i] = -1;
  for(i = 0;i < n;i++){
    ii = (int)floor((xp[i] - xmin)/dx + 0.5);
    jj = (int)floor((rowc[i] - rmin[plane[i]])/dx + 0.5);
    s = fd->off3[plane[i]] + ii*nz[plane[i]] + jj;
    PetscCheck((fabs((xp[i] - xmin)/dx - ii) < 1e-6) && (fabs((rowc[i] - rmin[plane[i]])/dx - jj) < 1e-6),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: patch %d is off the common lattice (x %g, down dip %g in units of dx; strike (%g %g %g))",i,(xp[i] - xmin)/dx,(rowc[i] - rmin[plane[i]])/dx,ex[0],ex[1],ex[2]);
    PetscCheck(fd->g_of_s[s] < 0,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: duplicate patch (patch %d)",i);
    fd->g_of_s[s] = i;
  }
  PetscCall(PetscFree3(xp,rowc,plane));
  fd->nm3 = np;
  fd->dt_min = fd->cfl*dx/fd->beta;
#ifdef FD3D_MPI
  PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD,&sz));
  if(sz > 1)
    fd3d_set_comm(PETSC_COMM_WORLD);   /* tables, surface and dense couplings split over the ranks (fd_plan.md H7) */
#endif
  fd->mirror3 = PETSC_FALSE;
  fd->surf3 = PETSC_TRUE;
  for(p = 0;p < np;p++){
    N = nx*nz[p];
    fd->sgn3[p] = 1.0;
    fd->tabm3[p] = fd3d_tab_create_c(nx,nz[p],dx,fd->dt_min,fd->alpha,fd->beta,fd->rho,(int)fd->lmax,comp);
    PetscCheck(fd->tabm3[p],PETSC_COMM_WORLD,PETSC_ERR_MEM,"rsf_fd_setup: 3-D table allocation failed");
    fp[p] = f = fd3d_create(fd->tabm3[p]);
    PetscCall(fd3d_set_friction(f,rsf,fault,fd->nl,fd->g_of_s + fd->off3[p],N));
  }
  /* surface: uniform rows of dx/m on the lattice through plane 0's top line, margins mg dx */
  {
    hx = dx/m;
    y0 = ytop[0];
    ys = y0 - ceil((y0 - (ylo - mg*dx))/hx)*hx;
    zmax = 0.0;
    nys = (int)ceil((yhi + mg*dx - ys)/hx);
    nxs = (nx + 2*mg)*m;
    yc = malloc(sizeof(double)*nys);
    wy = malloc(sizeof(double)*nys);
    for(i = 0;i < nys;i++){
      yc[i] = ys + (i + 0.5)*hx;
      wy[i] = hx;
    }
    if(fd->surf_trim > 0.0){
      /* experiment (fd_plan.md H3): the surface only within a band around any fault's trace;
         all couplings of the remaining rows are kept (a smaller but consistent system) */
      band = fd->surf_trim;
      k2 = 0;
      for(i = 0;i < nys;i++){
        near = 0;
        for(p = 0;p < np;p++)
          if(fabs(yc[i] - ytop[p]) <= band)
            near = 1;
        if(near){
          yc[k2] = yc[i];
          wy[k2] = wy[i];
          k2++;
        }
      }
      kept = k2;
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: FD_SURF_BAND %g m: %d of %d surface rows kept\n",band,kept,nys));
      nys = kept;
    }
    for(p = 0;p < np;p++)
      zmax = fmax(zmax, -(ztop[p] - nz[p]*dx*u[p][1]));
    Lsf = (int)ceil(sqrt(pow((nx + 2*mg)*dx, 2) + pow(yhi - ylo + 2*mg*dx, 2) + zmax*zmax)/(fd->beta*fd->dt_min)) + 2;
    fd->msurf3 = fd3d_msurf_create(np,fp,ytop,ztop,dipd,fsg,comp,xmin - 0.5*dx,m,nxs,nys,xmin - 0.5*dx - mg*dx,yc,wy,Lsf);
    free(yc);
    free(wy);
    PetscCheck(fd->msurf3,PETSC_COMM_WORLD,PETSC_ERR_LIB,"rsf_fd_setup: several faults with a virtual surface: setup failed (same along-strike lattice needed)");
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: virtual surface for %d faults: %d x %d surface elements of %g m, %d lags\n",np,nxs,nys,hx,Lsf));
  }
  fd->multi3 = fd->msurf3->mx;
  fd->f3 = fp[0];
  fd->multi3->static_fn = fd3d_multi_static_is;
  fd->multi3->static_ctx = (void *)par;
  for(p = 0;p < np;p++){
    ly = fd->msurf3->ly[p];
    ly->normal_coupling = rsf->calc_sigma_dot ? 1 : 0;
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: fault %d: %d x %d squares of %g m, dip %.2f deg, top (y', z) = (%.1f, %.1f) m, slip sign %+.0f\n",p,nx,nz[p],dx,dipd[p],ytop[p],ztop[p],fsg[p]));
  }
  if(rsf->calc_sigma_dot){
    fd->msurf3->static_n_fn = fd3d_multi_static_in;
    fd->msurf3->static_n_ctx = (void *)par;
  }
  PetscCall(MatCreateVecs(medium->Is,&fd->v3a,&fd->v3b));
  fd->nrec = 64;
  fd->irec = 0;
  fd->nrec_used = 0;
  PetscCall(PetscMalloc2(fd->nrec,&fd->rec_t,(size_t)fd->nrec*fd->n3tot,&fd->rec_v));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* several faults of any strike and dip in a half space (fd_plan.md H6): each plane gets a surface
   strip aligned with its own strike, about one fault depth wide on each side of its trace
   (-fd_surface_band in m overrides), with cells of dx/m (-fd_surface_m), margins multiples of
   the cell size so that the trace and the fault ends lie on cell boundaries; the strips are
   partitioned by the nearest trace. Plane p's local frame: x along its strike e1, y = z x x,
   z up, origin above the corner of its cell (0, 0); its dip from e2 (between 0 and 180 degrees,
   the marcher frame is kept, so the slip sign is +1). */
static PetscErrorCode fd3d_setup_strips(struct fd_vars *fd, int np, struct fd3d **fp, struct fd3d_mplane *geom,
                                        int comp, const int *nx, const int *nz)
{
  double th[FD3D_MULTI_MAX], O[FD3D_MULTI_MAX][3], x0f[FD3D_MULTI_MAX], ytop[FD3D_MULTI_MAX], ztop[FD3D_MULTI_MAX];
  double dip[FD3D_MULTI_MAX], fsg[FD3D_MULTI_MAX], xs0[FD3D_MULTI_MAX];
  double *yc[FD3D_MULTI_MAX], *wy[FD3D_MULTI_MAX];
  int nxs[FD3D_MULTI_MAX], nys[FD3D_MULTI_MAX];
  double dx, hs, yl[3], band, bb[4], tr[2][2], zmax, diag, mem, mm[2];
  int m, p, i, nb, nc, L, na;

  PetscFunctionBeginUser;
  dx = geom[0].dx;
  m = (int)fd->surf_m;
  hs = dx/m;
  bb[0] = bb[1] = 1e300;
  bb[2] = bb[3] = -1e300;
  zmax = 0.0;
  for(p = 0;p < np;p++){
    th[p] = atan2(geom[p].E[0][1],geom[p].E[0][0])*180.0/M_PI;
    yl[0] = -geom[p].E[0][1];
    yl[1] = geom[p].E[0][0];
    yl[2] = 0.0;
    dip[p] = atan2(geom[p].E[1][2],geom[p].E[1][0]*yl[0] + geom[p].E[1][1]*yl[1])*180.0/M_PI;
    PetscCheck(fabs(geom[p].E[0][2]) < 1e-9 && dip[p] > 0.0 && dip[p] < 180.0,PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "rsf_fd_setup: strips need a horizontal strike and an up-dip direction above the horizontal (plane %d)",p);
    O[p][0] = geom[p].O[0];
    O[p][1] = geom[p].O[1];
    O[p][2] = 0.0;
    x0f[p] = 0.0;
    ytop[p] = 0.0;
    ztop[p] = geom[p].O[2];
    fsg[p] = 1.0;
    band = (fd->surf_band > 0.0) ? fd->surf_band : nz[p]*dx*sin(dip[p]*M_PI/180.0) - ztop[p];
    nb = (int)ceil(band/hs - 1e-9);
    nc = (int)ceil(0.5*band/hs - 1e-9);
    if(nb < 2)
      nb = 2;
    if(nc < 1)
      nc = 1;
    nys[p] = 2*nb;
    nxs[p] = nx[p]*m + 2*nc;
    xs0[p] = -nc*hs;
    PetscCall(PetscMalloc2(nys[p],&yc[p],nys[p],&wy[p]));
    for(i = 0;i < nys[p];i++){
      yc[p][i] = -nb*hs + (i + 0.5)*hs;
      wy[p][i] = hs;
    }
    /* bounding box of the strips (for the window of the dense tables) */
    tr[0][0] = O[p][0] + xs0[p]*geom[p].E[0][0];
    tr[0][1] = O[p][1] + xs0[p]*geom[p].E[0][1];
    tr[1][0] = O[p][0] + (xs0[p] + nxs[p]*hs)*geom[p].E[0][0];
    tr[1][1] = O[p][1] + (xs0[p] + nxs[p]*hs)*geom[p].E[0][1];
    for(i = 0;i < 2;i++){
      bb[0] = fmin(bb[0],tr[i][0] - nb*hs);
      bb[1] = fmin(bb[1],tr[i][1] - nb*hs);
      bb[2] = fmax(bb[2],tr[i][0] + nb*hs);
      bb[3] = fmax(bb[3],tr[i][1] + nb*hs);
    }
    zmax = fmax(zmax,-ztop[p] + nz[p]*dx*sin(dip[p]*M_PI/180.0));
  }
  diag = sqrt(pow(bb[2] - bb[0],2) + pow(bb[3] - bb[1],2) + zmax*zmax);
  L = (int)ceil(diag/(fd->beta*fd->dt_min)) + 2;
  mem = 0.0;
  for(p = 0;p < np;p++)
    for(i = 0;i < np;i++)
      if(i != p)
        mem += 8.0*L*(9.0*nxs[p]*nys[p]*nxs[i]*nys[i] + 6.0*fp[p]->N*nxs[i]*nys[i]);
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: surface strips (H6): %d faults, cells of %g m, %d lags, dense strip tables at most %.0f MB before masking\n",
      np,hs,L,mem/1e6));
  fd->strips3 = fd3d_strips_create(np,fp,th,(const double (*)[3])O,x0f,ytop,ztop,dip,fsg,comp,m,nxs,nys,xs0,
      (const double **)yc,(const double **)wy,L);
  PetscCheck(fd->strips3,PETSC_COMM_WORLD,PETSC_ERR_LIB,"rsf_fd_setup: surface strips: setup failed");
  {
    mm[0] = fd3d_strips_memory(fd->strips3);
    mm[1] = mm[0];
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&mm[0],1,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&mm[1],1,MPI_DOUBLE,MPI_MAX,PETSC_COMM_WORLD));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: surface strips: dense couplings %.0f MB (active cells, nonzero lags), largest share of one rank %.0f MB\n",mm[0]/1e6,mm[1]/1e6));
  }
  for(p = 0;p < np;p++){
    na = 0;
    for(i = 0;i < fd->strips3->ly[p]->ns;i++)
      na += fd->strips3->active[p][i];
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: fault %d: strike %.2f deg, dip %.2f deg, top at z = %.1f m; strip %d x %d cells, %d active\n",
        p,th[p],dip[p],ztop[p],nxs[p],nys[p],na));
    PetscCall(PetscFree2(yc[p],wy[p]));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* 3-D setup for several planes of any orientation (fd_plan.md G1, H6): each fault group becomes a
   plane or strip lattice, the dense couplings between them are built and gated against Is and In */
static PetscErrorCode fd3d_setup_multi(struct interact_ctx *par, struct fd_vars *fd)
{
  PetscInt gi, cg, ncols;
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  PetscInt n = medium->nrflt;
  double ls = fd->length_scale, dx = 2.0*fault[0].l*ls, *pa, *pb, dev[2] = {0, 0}, nrm[2] = {0, 0}, devn = 0.0, nrmn = 0.0;
  int *plane, np = 0, i, k, p, rep[FD3D_MULTI_MAX], nx[FD3D_MULTI_MAX], nz[FD3D_MULTI_MAX], comp = (rsf->slip_mode == STRIKE) ? 1 : 2;
  double lo1[FD3D_MULTI_MAX], lo2[FD3D_MULTI_MAX], E[FD3D_MULTI_MAX][3][3], X0[FD3D_MULTI_MAX][3];
  struct fd3d_mplane geom[FD3D_MULTI_MAX];
  struct fd3d *fp[FD3D_MULTI_MAX];
  int need;
  int shared;
  int strips;
  int mir;
  double d[3];
  double c;
  double dn;
  int ii;
  int jj;
  int s;
  struct fd3d *f;
  int N;
  double ztop;
  const PetscInt *cols;
  const PetscScalar *vals;
  int *pl_of;
  int *s_of;
  int q;
  int pp;
  int g;
  int si;
  int sj;
  int self;
  double v;
  int di;
  int dj;
  int nt;
  int sjr;
  int tj;
  int djr;
  int dji;
  PetscInt nown;
  PetscInt u;
  PetscInt *grows;
  IS isr;
  IS isc;
  Mat *subs = NULL;
  Mat *subn = NULL;
  double sums[6];
  double mm[2];
  PetscMPIInt sz;
  PetscFunctionBeginUser;
  strips = 0;
  mir = !medium->full_space && !fd->hs_static;
  /* half space (G3a): vertical strike-slip planes reaching the surface, by free-surface images;
     dipping planes in a half space need the virtual surface for several faults (G3b);
     -fd_hs_static (G4): any geometry, whole-space dynamics with the exact half-space statics */
  if(mir){
    /* dipping planes or dip slip in a half space: one virtual surface for all (G3b) */
    need = (rsf->slip_mode != STRIKE);
    for(i = 0;i < n;i++)
      if(fabs(fault[i].normal[2]) > 1e-9)
        need = 1;
    /* one shared strike: one virtual surface (G3b); different strikes, or -fd_strips 1: a strip per
       fault (H6), with whole-space marchers */
    shared = 1;
    for(i = 1;i < n;i++)
      if(fabs(fabs(fault[i].t_strike[0]*fault[0].t_strike[0] + fault[i].t_strike[1]*fault[0].t_strike[1] + fault[i].t_strike[2]*fault[0].t_strike[2]) - 1.0) > 1e-9)
        shared = 0;
    if((need || fd->force_msurf) && shared && !fd->strips_opt)
      return fd3d_setup_msurf(par,fd);
    if(need || fd->strips_opt){
      strips = 1;
      mir = 0;
    }
  }
  PetscCheck((rsf->slip_mode == STRIKE) || (rsf->slip_mode == DIP),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: 3-D planes need pure strike or dip slip");
  PetscCall(PetscMalloc3(n,&pa,n,&pb,n,&plane));
  for(i = 0;i < n;i++){
    PetscCheck((fabs(2.0*fault[i].l*ls - dx) < 1e-6*dx) && (fabs(2.0*fault[i].w*ls - dx) < 1e-6*dx),PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "-fd_mode: 3-D elements must be squares of one size (patch %d)",i);
    plane[i] = -1;
    for(p = 0;p < np;p++){                     /* same plane as representative rep[p]: parallel normal, zero offset */
      c = fault[i].normal[0]*fault[rep[p]].normal[0] + fault[i].normal[1]*fault[rep[p]].normal[1] + fault[i].normal[2]*fault[rep[p]].normal[2];
      dn = 0.0;
      for(k = 0;k < 3;k++){
        d[k] = (fault[i].x[k] - fault[rep[p]].x[k])*ls;
        dn += d[k]*fault[rep[p]].normal[k];
      }
      if((c > 1.0 - 1e-9) && (fabs(dn) < 1e-6*dx)){
        plane[i] = p;
        break;
      }
    }
    if(plane[i] < 0){
      PetscCheck(np < FD3D_MULTI_MAX,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: at most %d 3-D planes",FD3D_MULTI_MAX);
      rep[np] = i;
      plane[i] = np;
      for(k = 0;k < 3;k++){
        E[np][0][k] = fault[i].t_strike[k];
        E[np][2][k] = fault[i].normal[k];
        X0[np][k] = fault[i].x[k]*ls;
      }
      E[np][1][0] = E[np][2][1]*E[np][0][2] - E[np][2][2]*E[np][0][1];     /* e2 = e3 x e1 */
      E[np][1][1] = E[np][2][2]*E[np][0][0] - E[np][2][0]*E[np][0][2];
      E[np][1][2] = E[np][2][0]*E[np][0][1] - E[np][2][1]*E[np][0][0];
      fd->sgn3[np] = (comp == 1) ? 1.0 : ((E[np][1][0]*fault[i].t_dip[0] + E[np][1][1]*fault[i].t_dip[1] + E[np][1][2]*fault[i].t_dip[2]) > 0.0 ? 1.0 : -1.0);
      lo1[np] = lo2[np] = 1e300;
      nx[np] = nz[np] = 0;
      np++;
    }
    p = plane[i];
    for(k = 0;k < 3;k++)
      d[k] = fault[i].x[k]*ls - X0[p][k];
    pa[i] = d[0]*E[p][0][0] + d[1]*E[p][0][1] + d[2]*E[p][0][2];
    pb[i] = -(d[0]*E[p][1][0] + d[1]*E[p][1][1] + d[2]*E[p][1][2]);      /* row coordinate along -e2 */
    if(pa[i] < lo1[p])
      lo1[p] = pa[i];
    if(pb[i] < lo2[p])
      lo2[p] = pb[i];
  }
  for(i = 0;i < n;i++){
    ii = (int)floor((pa[i] - lo1[plane[i]])/dx + 0.5);
    jj = (int)floor((pb[i] - lo2[plane[i]])/dx + 0.5);
    PetscCheck((fabs((pa[i] - lo1[plane[i]])/dx - ii) < 1e-6) && (fabs((pb[i] - lo2[plane[i]])/dx - jj) < 1e-6),PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "-fd_mode: patch %d is off its plane's lattice",i);
    if(ii + 1 > nx[plane[i]])
      nx[plane[i]] = ii + 1;
    if(jj + 1 > nz[plane[i]])
      nz[plane[i]] = jj + 1;
  }
  fd->nm3 = np;
  fd->n3tot = 0;
  for(p = 0;p < np;p++){
    fd->off3[p] = fd->n3tot;
    fd->n3tot += nx[p]*nz[p];
  }
  PetscCall(PetscMalloc1(fd->n3tot,&fd->g_of_s));
  for(i = 0;i < fd->n3tot;i++)
    fd->g_of_s[i] = -1;
  for(i = 0;i < n;i++){
    ii = (int)floor((pa[i] - lo1[plane[i]])/dx + 0.5);
    jj = (int)floor((pb[i] - lo2[plane[i]])/dx + 0.5);
    s = fd->off3[plane[i]] + ii*nz[plane[i]] + jj;
    PetscCheck(fd->g_of_s[s] < 0,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: duplicate patch in a 3-D lattice (patch %d)",i);
    fd->g_of_s[s] = i;
  }
  fd->dt_min = fd->cfl*dx/fd->beta;
#ifdef FD3D_MPI
  PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD,&sz));
  if(sz > 1)
    fd3d_set_comm(PETSC_COMM_WORLD);   /* tables, local solves and dense couplings split over the ranks (fd_plan.md H7) */
#endif
  fd->mirror3 = mir ? PETSC_TRUE : PETSC_FALSE;
  fd->surf3 = PETSC_FALSE;
  for(p = 0;p < np;p++){
    N = nx[p]*nz[p];
    if(mir){                                       /* the plane's top row must be at the surface, rows by depth */
      ztop = X0[p][2] - (lo2[p] - 0.5*dx)*E[p][1][2];
      PetscCheck(fabs(E[p][1][2]) > 1.0 - 1e-9,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: half space: plane %d not vertical",p);
      PetscCheck(fabs(ztop) < 1e-6*dx,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: half space: plane %d must reach the surface (top at %g m)",p,ztop);
    }
    fd->tabm3[p] = fd3d_tab_create_c(nx[p],mir ? 2*nz[p] : nz[p],dx,fd->dt_min,fd->alpha,fd->beta,fd->rho,(int)fd->lmax,comp);
    PetscCheck(fd->tabm3[p],PETSC_COMM_WORLD,PETSC_ERR_MEM,"rsf_fd_setup: 3-D table allocation failed");
    fp[p] = f = fd3d_create2(fd->tabm3[p],nz[p],mir);
    PetscCall(fd3d_set_friction(f,rsf,fault,fd->nl,fd->g_of_s + fd->off3[p],N));
    memset(&geom[p],0,sizeof(geom[p]));
    geom[p].dx = dx;
    geom[p].comp = comp;
    geom[p].mirror = mir;
    for(k = 0;k < 3;k++){
      geom[p].E[0][k] = E[p][0][k];
      geom[p].E[1][k] = E[p][1][k];
      geom[p].E[2][k] = E[p][2][k];
      geom[p].O[k] = X0[p][k] + (lo1[p] - 0.5*dx)*E[p][0][k] - (lo2[p] - 0.5*dx)*E[p][1][k];
    }
  }
  fd->f3 = fp[0];
  if(strips){
    PetscCall(fd3d_setup_strips(fd,np,fp,geom,comp,nx,nz));
    fd->multi3 = fd->strips3->mx;
    for(p = 0;p < np;p++)
      fd->strips3->ly[p]->normal_coupling = rsf->calc_sigma_dot ? 1 : 0;
    if(rsf->calc_sigma_dot){
      fd->strips3->static_n_fn = fd3d_multi_static_in;
      fd->strips3->static_n_ctx = (void *)par;
    }
  } else
    fd->multi3 = fd3d_multi_create(np,fp,geom);
  PetscCheck(fd->multi3,PETSC_COMM_WORLD,PETSC_ERR_SUP,"rsf_fd_setup: several 3-D planes: setup failed");
  mm[0] = fd3d_multi_memory(fd->multi3,&mm[1]);
  PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,mm,2,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: cross tables between the planes: lag data %.1f MB (dense windows %.1f MB)\n",mm[0]/1e6,mm[1]/1e6));
  fd->multi3->static_fn = fd3d_multi_static_is;
  fd->multi3->static_ctx = (void *)par;
  fd->multi3->normal_coupling = rsf->calc_sigma_dot ? 1 : 0;
  if(rsf->calc_sigma_dot){
    fd->multi3->static_n_fn = fd3d_multi_static_in;
    fd->multi3->static_n_ctx = (void *)par;
  }
  PetscCall(MatCreateVecs(medium->Is,&fd->v3a,&fd->v3b));
  /* static gate: tables (self: Toeplitz static offsets; cross: dense static blocks) against Is and -In.
     MPI (fd_plan.md H7): the dense blocks hold each rank's own receiver rows, so every rank takes
     those rows of Is and In (MatCreateSubMatrices) and the sums are reduced */
  {
    pl_of = malloc(sizeof(int)*n);
    s_of = malloc(sizeof(int)*n);
    for(i = 0;i < fd->n3tot;i++)
      if(fd->g_of_s[i] >= 0){
        pp = 0;
        while((pp + 1 < np) && (i >= fd->off3[pp + 1]))
          pp++;
        pl_of[fd->g_of_s[i]] = pp;
        s_of[fd->g_of_s[i]] = i - fd->off3[pp];
      }
    nown = 0;
    PetscCall(PetscMalloc1(n + 1,&grows));
    for(gi = 0;gi < n;gi++){
      p = pl_of[gi];
      if((s_of[gi] >= fd->multi3->rdsp[p][fd->multi3->mpi_rank]) && (s_of[gi] < fd->multi3->rdsp[p][fd->multi3->mpi_rank] + fd->multi3->rcnt[p][fd->multi3->mpi_rank]))
        grows[nown++] = gi;                      /* increasing */
    }
    PetscCall(ISCreateGeneral(PETSC_COMM_SELF,nown,grows,PETSC_COPY_VALUES,&isr));
    PetscCall(ISCreateStride(PETSC_COMM_SELF,n,0,1,&isc));
    PetscCall(MatCreateSubMatrices(medium->Is,1,&isr,&isc,MAT_INITIAL_MATRIX,&subs));
    if(medium->In)
      PetscCall(MatCreateSubMatrices(medium->In,1,&isr,&isc,MAT_INITIAL_MATRIX,&subn));
    for(u = 0;u < nown;u++){
      gi = grows[u];
      p = pl_of[gi];
      PetscCall(MatGetRow(subs[0],u,&ncols,&cols,&vals));
      for(cg = 0;cg < ncols;cg++){
        g = (int)cols[cg];
        si = s_of[gi];
        sj = s_of[g];
        q = pl_of[g];
        self = (p == q);
        if(self){
          di = si/nz[p] - sj/nz[p];
          dj = si%nz[p] - sj%nz[p];
          if((abs(di) <= 1) && (abs(dj) <= 1))
            continue;
          if(mir){                                   /* doubled rows: the cell and its image */
            nt = 2*nz[p];
            sjr = si%nz[p];
            tj = sj%nz[p];
            djr = sjr - tj;
            dji = (nz[p] + sjr) - (nz[p] - 1 - tj);
            v = fd->tabm3[p]->ks_off[(size_t)(di + nx[p] - 1)*(2*nt - 1) + (djr + nt - 1)] + fd->tabm3[p]->ks_off[(size_t)(di + nx[p] - 1)*(2*nt - 1) + (dji + nt - 1)];
          }else
            v = fd->tabm3[p]->ks_off[(size_t)(di + nx[p] - 1)*(2*nz[p] - 1) + (dj + nz[p] - 1)];
        }else
          v = fd->multi3->c[q][p].Ks[(size_t)(si - fd->multi3->c[q][p].r0)*fd->multi3->c[q][p].ns + sj];
        v *= fd->sgn3[p]*fd->sgn3[q];
        dev[!self] += (PetscRealPart(vals[cg]) - v)*(PetscRealPart(vals[cg]) - v);
        nrm[!self] += PetscRealPart(vals[cg])*PetscRealPart(vals[cg]);
      }
      PetscCall(MatRestoreRow(subs[0],u,&ncols,&cols,&vals));
      if(medium->In){
        PetscCall(MatGetRow(subn[0],u,&ncols,&cols,&vals));
        for(cg = 0;cg < ncols;cg++){
          g = (int)cols[cg];
          q = pl_of[g];
          if(q == p)
            continue;
          v = fd->multi3->c[q][p].Kn[(size_t)(s_of[gi] - fd->multi3->c[q][p].r0)*fd->multi3->c[q][p].ns + s_of[g]]*fd->sgn3[q];
          devn += (-PetscRealPart(vals[cg]) - v)*(-PetscRealPart(vals[cg]) - v);
          nrmn += PetscRealPart(vals[cg])*PetscRealPart(vals[cg]);
        }
        PetscCall(MatRestoreRow(subn[0],u,&ncols,&cols,&vals));
      }
    }
    PetscCall(MatDestroySubMatrices(1,&subs));
    if(medium->In)
      PetscCall(MatDestroySubMatrices(1,&subn));
    PetscCall(ISDestroy(&isr));
    PetscCall(ISDestroy(&isc));
    PetscCall(PetscFree(grows));
    sums[0] = dev[0];
    sums[1] = dev[1];
    sums[2] = nrm[0];
    sums[3] = nrm[1];
    sums[4] = devn;
    sums[5] = nrmn;
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,sums,6,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
    dev[0] = sums[0];
    dev[1] = sums[1];
    nrm[0] = sums[2];
    nrm[1] = sums[3];
    devn = sums[4];
    nrmn = sums[5];
    free(pl_of);
    free(s_of);
    dev[0] = sqrt(dev[0]/(nrm[0] + 1e-300));
    dev[1] = sqrt(dev[1]/(nrm[1] + 1e-300));
    devn = nrmn > 0.0 ? sqrt(devn/nrmn) : -1.0;
  }
  PetscCall(PetscFree3(pa,pb,plane));
  fd->nrec = 64;
  fd->irec = 0;
  fd->nrec_used = 0;
  PetscCall(PetscMalloc2(fd->nrec,&fd->rec_t,(size_t)fd->nrec*fd->n3tot,&fd->rec_v));
  for(p = 0;p < np;p++)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D plane %d: %d x %d squares of %g m, normal (%.3f, %.3f, %.3f), window %d lags%s\n",p,nx[p],nz[p],dx,
        E[p][2][0],E[p][2][1],E[p][2][2],fd->tabm3[p]->L,fd->multi3->implicit ? "" : ""));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D, %d planes, %s, dt_min %.3e s, cross first lag %s; static gate: rel dev from Is %.3e within planes, %.3e across, normal across from -In %.3e%s\n",
      np,mir ? "half space (images)" : (strips ? "half space (surface strips, H6; tables in a whole space)" : ((fd->hs_static && !medium->full_space) ? "half space: whole-space dynamics, exact half-space statics (-fd_hs_static)" : "whole space")),(double)fd->dt_min,fd->multi3->implicit ? "kept (planes meet)" : "zero",dev[0],dev[1],devn,mir ? " (images: a few percent expected)" : ""));
  PetscCheck(mir || strips || (fd->hs_static && !medium->full_space) || ((dev[0] <= 5.0*fd->gate_tol) && (dev[1] <= 5.0*fd->gate_tol) && ((devn < 0.0) || (devn <= 5.0*fd->gate_tol))),PETSC_COMM_WORLD,PETSC_ERR_USER,
      "rsf_fd_setup: 3-D static gate failed for the planes (%g, %g, %g)",dev[0],dev[1],devn);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* dynamic phase for several planes: as fd3d_run_phase_pair */
static PetscErrorCode fd3d_run_phase_multi(TS ts, struct interact_ctx *par, struct fd_vars *fd, PetscReal t, Vec X, PetscReal *t_end)
{
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  struct fd3d_multi *m = fd->multi3;
  PetscScalar *x;
  int np = m->np, NT = fd->n3tot, i, p, g, l, a, nsteps = 0, L = m->Lb - 1, ndyn_quiet = 0;
  double dt = fd->dt_min, eta = 0.5*fd->mu/fd->beta, vmax, vpeak = 0.0, below = 0.0, *vtmp, *vref, *load[FD3D_MULTI_MAX], *sl[FD3D_MULTI_MAX], t_wall0, t_wall1;
  struct fd3d *f;
  double s;
  double vI;
  double tl;
  double trel;
  int pp;
  int cell;
  double dmax;
  double * so[8];
  double * dl[8];
  double qd;
  double dd;
  int quiet;
  double slip[8];
  int cnt[8];
  char buf[512];
  char one[64];
  double sg;
  PetscFunctionBeginUser;
  (void)ts;
  PetscCall(PetscTime(&t_wall0));
  PetscCall(PetscMalloc2(NT,&vtmp,NT,&vref));
  for(p = 0;p < np;p++)
    load[p] = malloc(sizeof(double)*m->f[p]->N);
  fd3d_multi_reset(m);
  PetscCall(fd_full_get(X,&fd->scX,&fd->Xall,&x));
  for(p = 0;p < np;p++)
    for(i = 0;i < m->f[p]->N;i++){
      f = m->f[p];
      s = fd->sgn3[p];
      g = fd->g_of_s[fd->off3[p] + i];
      if(g < 0){
        f->sigma[i] = 0.0;
        f->V[i] = 0.0;
        f->tau0[i] = 0.0;
        m->sig0[p][i] = 0.0;
        continue;
      }
      f->sigma[i] = x[4*g+2];
      m->sig0[p][i] = x[4*g+2];
      if(fd->msurf3)
        fd->msurf3->ly[p]->sig0[i] = x[4*g+2];
      if(fd->strips3)
        fd->strips3->ly[p]->sig0[i] = x[4*g+2];
      vI = rsf_patch_velocity(x + 4*g,fault[g].mu_sa,medium);
      f->V[i] = s*vI;
      f->theta[i] = f->Lc[i]/f->V0*exp(x[4*g]/f->b[i]);
      f->tau0[i] = s*(rsf_patch_shear_stress(x + 4*g,rsf) + eta*vI);
    }
  for(l = L;l >= 1;l--){                       /* history from the accepted-step record */
    tl = t - l*dt;
    fd_record_interp(fd,tl,NT,vtmp);
    for(p = 0;p < np;p++){
      sl[p] = vtmp + fd->off3[p];
      for(i = 0;i < m->f[p]->N;i++)
        sl[p][i] *= fd->sgn3[p];
    }
    fd3d_multi_push(m,sl);
  }
  PetscCall(fd_stations_open(fd,NT));
  for(;;){
    trel = m->f[0]->time + dt;
    for(p = 0;p < np;p++)
      for(i = 0;i < m->f[p]->N;i++){
        g = fd->g_of_s[fd->off3[p] + i];
        load[p][i] = (g >= 0) ? fd->sgn3[p]*fault[g].sinc[0]*trel : 0.0;
      }
    if(fd->strips3)
      fd3d_strips_step(fd->strips3,load);
    else if(fd->msurf3)
      fd3d_msurf_step(fd->msurf3,load);
    else
      fd3d_multi_step(m,load);
    nsteps++;
    for(a = 0;a < fd->nstat;a++)
      if(fd->sstat[a] >= 0 && fd->fstat[a]){
        pp = 0;
        while((pp + 1 < np) && (fd->sstat[a] >= fd->off3[pp + 1]))
          pp++;
        cell = fd->sstat[a] - fd->off3[pp];
        fprintf(fd->fstat[a],"%.10e %.10e %.10e %.10e %.6e\n",m->f[pp]->time,fd->sgn3[pp]*m->f[pp]->delta[cell],fd->sgn3[pp]*m->f[pp]->V[cell],fd->sgn3[pp]*m->f[pp]->tau[cell],m->f[pp]->sigma[cell]);
      }
    vmax = 0.0;
    for(p = 0;p < np;p++)
      for(i = 0;i < m->f[p]->N;i++)
        if(fabs(m->f[p]->V[i]) > vmax)
          vmax = fabs(m->f[p]->V[i]);
    if(vmax > vpeak)
      vpeak = vmax;
    if(fd->back_dyn > 0.0 && vmax < fd->vsw*(fd->reentry > 1.0 ? fd->reentry : 1.0)){
      dmax = 0.0;
      for(p = 0;p < np;p++){
        so[p] = vtmp + fd->off3[p];
        dl[p] = m->f[p]->delta;
      }
      fd3d_multi_static_is((void *)par,dl,so);
      for(p = 0;p < np;p++)
        for(i = 0;i < m->f[p]->N;i++){
          if(m->f[p]->locked[i])
            continue;
          qd = m->f[p]->tau0[i] + so[p][i] + load[p][i] - eta*m->f[p]->V[i];
          dd = fabs(m->f[p]->tau[i] - qd);
          if(dd > dmax)
            dmax = dd;
        }
      if(dmax < fd->back_dyn)
        ndyn_quiet++;
      else
        ndyn_quiet = 0;
      if(ndyn_quiet >= fd->back_nwin)
        break;
    }
    if(fd->back_eps > 0.0){
      quiet = (vmax < fd->back_vmax);
      if(quiet && (below > 0.0))
        for(p = 0;p < np && quiet;p++)
          for(i = 0;i < m->f[p]->N;i++)
            if(fabs(m->f[p]->V[i] - vref[fd->off3[p] + i]) > fd->back_eps*(fabs(vref[fd->off3[p] + i]) + fd->vback)){
              quiet = 0;
              break;
            }
      if(!quiet || (below == 0.0)){
        for(p = 0;p < np;p++)
          memcpy(vref + fd->off3[p],m->f[p]->V,sizeof(double)*m->f[p]->N);
        below = quiet ? 1e-30 : 0.0;
      }else
        below += dt;
    }else{
      if(vmax < fd->vback)
        below += dt;
      else
        below = 0.0;
    }
    if(below >= L*dt)
      break;
    PetscCheck(nsteps < fd->max_steps,PETSC_COMM_WORLD,PETSC_ERR_CONV_FAILED,
        "rsf_fd: 3-D phase exceeded -fd_max_steps = %ld steps (max V %g)",(long)fd->max_steps,vmax);
  }
  fd_stations_close(fd);
  {
    buf[0] = '\0';
    for(p = 0;p < np;p++){
      f = m->f[p];
      sg = fd->sgn3[p];
      slip[p] = 0.0;
      cnt[p] = 0;
      for(i = 0;i < f->N;i++){
        g = fd->g_of_s[fd->off3[p] + i];
        if(g < 0)
          continue;
        x[4*g] = f->b[i]*log(f->V0*f->theta[i]/f->Lc[i]); /* without f0 */
        x[4*g+3] += sg*f->delta[i];
        if(m->normal_coupling || (fd->msurf3 && fd->msurf3->ly[p]->normal_coupling) || (fd->strips3 && fd->strips3->ly[p]->normal_coupling))
          x[4*g+2] = f->sigma[i];
        x[4*g+1] = sg*f->tau[i] - rsf->f0*x[4*g+2];
        slip[p] += f->delta[i];
        cnt[p]++;
      }
      sprintf(one,"%s%.4f",p ? " / " : "",slip[p]/(cnt[p] > 0 ? cnt[p] : 1));
      strcat(buf,one);
    }
    PetscCall(fd_full_put(X,&fd->scX,&fd->Xall,&x,1));
    *t_end = t + m->f[0]->time;
    PetscCall(PetscTime(&t_wall1));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd: 3-D phase %ld (%d planes): t %.8f yr, %d steps over %.1f s, peak slip rate %.3f m/s, mean slip %s m, wall %.1f s\n",
        (long)fd->nphase + 1,np,(double)(t/SEC_PER_YEAR),nsteps,m->f[0]->time,vpeak,buf,t_wall1 - t_wall0));
  }
  for(p = 0;p < np;p++)
    free(load[p]);
  PetscCall(PetscFree2(vtmp,vref));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* one 3-D dynamic phase: hand-over from the QD state, marching until the hand-back criterion,
   hand-back of slip, state and stresses, and the phase report */
static PetscErrorCode fd3d_run_phase_plane(struct interact_ctx *par, struct fd_vars *fd, PetscReal t, Vec X, PetscReal *t_end)
{
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  struct fd3d *f = fd->f3;
  PetscScalar *x;
  int N = f->N, i, g, l, a, k, nsteps = 0, L = fd->tab3->L;
  int kprev = 0, nretry = 0, khist[7] = {0, 0, 0, 0, 0, 0, 0}, ndyn_quiet = 0;
  double dt = fd->tab3->dt, eta = 0.5*fd->mu/fd->beta, vmax, vpeak = 0.0, below = 0.0, slipsum = 0.0, *vtmp, *load, t_wall0, t_wall1;
  double vprev = 0.0, *vref;
  double tl;
  double trel;
  double kd;
  double dcmin;
  double rate;
  double ka;
  int e;
  int q;
  double dmax;
  double qd;
  double dd;
  int quiet;
  PetscFunctionBeginUser;
  PetscCall(PetscTime(&t_wall0));
  PetscCall(PetscMalloc2(N,&vtmp,N,&load));
  fd3d_reset(f);
  PetscCall(fd_full_get(X,&fd->scX,&fd->Xall,&x));
  vmax = 0.0;
  for(i = 0;i < N;i++){
    g = fd->g_of_s[i];
    f->sigma[i] = x[4*g+2];
    f->V[i] = rsf_patch_velocity(x + 4*g,fault[g].mu_sa,medium);
    f->theta[i] = f->Lc[i]/f->V0*exp(x[4*g]/f->b[i]);       /* x[4*g] = psi - f0 = b ln(V0 theta/L) */
    f->tau0[i] = rsf_patch_shear_stress(x + 4*g,rsf) + eta*f->V[i];                               /* elastic stress at the switch */
    if(f->layer && f->layer->surf)
      f->layer->sig0[i] = x[4*g+2];
    if(fabs(f->V[i]) > vmax)
      vmax = fabs(f->V[i]);
  }
  /* history from the accepted-step record (marcher order) */
  for(l = L;l >= 1;l--){
    tl = t - l*dt;
    fd_record_interp(fd,tl,N,vtmp);
    fd3d_push(f,vtmp);
  }
  PetscCall(fd_stations_open(fd,N));
  PetscCall(PetscMalloc1(N,&vref));
  for(;;){
    dcmin = 1e300;
    k = 1;
    /* variable substeps as in 2-D: powers of two up to kmax and xi dc/(V dt) */
    vmax = 0.0;
    for(i = 0;i < N;i++){
      if(fabs(f->V[i]) > vmax)
        vmax = fabs(f->V[i]);
      if(f->Lc[i] < dcmin)
        dcmin = f->Lc[i];
    }
    kd = fd->xi*dcmin/((vmax > 1e-30 ? vmax : 1e-30)*dt);
    /* also limit the step by how fast the peak slip rate changes (relative change of
       at most 10 percent per step, from the previous step), and grow k by at most a
       factor of two per step: in 3-D the fine step can be long in absolute time
       (dt = 0.29 s at 2 km), and the slip-distance criterion alone lets a slowly
       starting rupture be stepped over */
    if(kprev > 0 && vprev > 0.0){
      rate = fabs(vmax - vprev)/(kprev*dt);
      ka = (rate > 0.0) ? 0.1*vmax/(rate*dt) : 1e300;
      if(ka < kd)
        kd = ka;
      if(kd > 2*kprev)
        kd = 2*kprev;
    }
    if(!fd->kmax3)
      kd = 1.0;              /* long steps in 3-D only on request (-fd_kmax3 1) */
    while((2*k <= fd->kmax) && (2*k <= kd) && (2*k <= 64))
      k *= 2;
    vprev = vmax;
    kprev = k;
    trel = f->time + k*dt;
    for(i = 0;i < N;i++)
      load[i] = fault[fd->g_of_s[i]].sinc[0]*trel;    /* backslip loading since the switch */
    for(;;){
      e = fd3d_step_k(f,load,k);
      if(e >= 0)
        break;
      PetscCheck((e == -2) && (k > 1),PETSC_COMM_WORLD,PETSC_ERR_LIB,"rsf_fd: 3-D step of %d substeps failed (%d)",k,e);
      k /= 2;
      kprev = k;
      nretry++;       /* not converged: halve the step and retry */
      trel = f->time + k*dt;
      for(i = 0;i < N;i++)
        load[i] = fault[fd->g_of_s[i]].sinc[0]*trel;
    }
    nsteps++;
    {
      q = 0;
      while((1 << q) < k)
        q++;
      if(q < 7)
        khist[q]++;
    }
    for(a = 0;a < fd->nstat;a++)
      if(fd->sstat[a] >= 0 && fd->fstat[a])
        fprintf(fd->fstat[a],"%.10e %.10e %.10e %.10e %d\n",f->time,f->delta[fd->sstat[a]],f->V[fd->sstat[a]],f->tau[fd->sstat[a]],k);
    vmax = 0.0;
    for(i = 0;i < N;i++)
      if(fabs(f->V[i]) > vmax)
        vmax = fabs(f->V[i]);
    if(vmax > vpeak)
      vpeak = vmax;
    if(fd->back_dyn > 0.0 && vmax < fd->vsw*(fd->reentry > 1.0 ? fd->reentry : 1.0) && f->static_fn){
      /* hand back once the fully dynamic traction equals the quasi-dynamic one (elastostatic
	 interaction plus radiation damping) to within back_dyn everywhere, for back_nwin steps
	 in a row (fd_plan.md L2): from then on the QD integrator reproduces the phase */
      dmax = 0.0;
      f->static_fn(f->static_ctx, f->delta, vtmp);
      for(i = 0;i < N;i++){
        qd = f->tau0[i] + vtmp[i] + load[i] - eta*f->V[i];
        dd = fabs(f->tau[i] - qd);
        if(dd > dmax)
          dmax = dd;
      }
      if(dmax < fd->back_dyn)
        ndyn_quiet++;
      else
        ndyn_quiet = 0;
      if(ndyn_quiet >= fd->back_nwin)
        break;
    }
    if(fd->back_eps > 0.0){
      /* quasi-steady hand-back as in 2-D: every slip rate changed by less than back_eps
	 (relative, floored at vback) over a full window, peak below back_vmax */
      quiet = (vmax < fd->back_vmax);
      if(quiet && (below > 0.0))
        for(i = 0;i < N;i++)
          if(fabs(f->V[i] - vref[i]) > fd->back_eps*(fabs(vref[i]) + fd->vback)){
            quiet = 0;
            break;
          }
      if(!quiet || (below == 0.0)){
        memcpy(vref,f->V,sizeof(double)*N);
        below = quiet ? 1e-30 : 0.0;
      }else
        below += k*dt;
    }else{
      if(vmax < fd->vback)
        below += k*dt;
      else
        below = 0.0;
    }
    if(below >= L*dt)
      break;
    PetscCheck(nsteps < fd->max_steps,PETSC_COMM_WORLD,PETSC_ERR_CONV_FAILED,
        "rsf_fd: 3-D phase exceeded -fd_max_steps = %ld steps (t - t_switch %g s, max V %g)",(long)fd->max_steps,f->time,vmax);
  }
  {
    fd_stations_close(fd);
  }
  for(i = 0;i < N;i++){
    g = fd->g_of_s[i];
    x[4*g] = f->b[i]*log(f->V0*f->theta[i]/f->Lc[i]); /* without f0 */
    x[4*g+3] += f->delta[i];
    if(f->layer && f->layer->surf && rsf->calc_sigma_dot)
      x[4*g+2] = f->sigma[i];   /* normal stress from the phase */
    x[4*g+1] = f->tau[i] - rsf->f0*x[4*g+2];
    slipsum += f->delta[i];
  }
  PetscCall(fd_full_put(X,&fd->scX,&fd->Xall,&x,1));
  *t_end = t + f->time;
  PetscCall(PetscTime(&t_wall1));
  if(f->layer && f->layer->n_steps > 0)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd: free-surface layer: %.1f outer and %.1f inner iterations per step; time in known part %.1f s, fault solves %.1f s, layer solves %.1f s, finish %.1f s\n",
        (double)f->layer->n_outer/f->layer->n_steps,(double)f->layer->n_inner/f->layer->n_steps,
        fd3d_layer_prof[0],fd3d_layer_prof[1],fd3d_layer_prof[2],fd3d_layer_prof[3]));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd: 3-D phase steps by substeps k = 1..64: %d %d %d %d %d %d %d, retries %d\n",
      khist[0],khist[1],khist[2],khist[3],khist[4],khist[5],khist[6],nretry));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd: 3-D phase %ld: t %.8f yr, %d steps over %.1f s, peak slip rate %.3f m/s, mean slip %.4f m, wall %.1f s\n",
      (long)fd->nphase + 1,(double)(t/SEC_PER_YEAR),nsteps,f->time,vpeak,slipsum/N,(double)(t_wall1 - t_wall0)));
  PetscCall(PetscFree2(vtmp,load));
  PetscCall(PetscFree(vref));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* the 3-D dynamic phase of the geometry at hand: two parallel planes, several planes, or one */
static PetscErrorCode fd3d_run_phase(TS ts, struct interact_ctx *par, struct fd_vars *fd, PetscReal t, Vec X, PetscReal *t_end)
{
  if(fd->pair3)
    return fd3d_run_phase_pair(ts,par,fd,t,X,t_end);
  if(fd->multi3)
    return fd3d_run_phase_multi(ts,par,fd,t,X,t_end);
  return fd3d_run_phase_plane(par,fd,t,X,t_end);
}

/*
  3-D: square elements of equal size forming a complete rectangular grid on
  one plane, whole space, slip along strike (-rsf_slip_mode strike) or dip.
  Builds the fd3d tables (grid axis 1 = slip direction) and checks their
  static limit against the assembled Is, as for 2-D.
*/

/* exact statics for two planes: shear traction (Is) and normal traction (-In, tension positive)
   on both planes from both planes' slips; combined marcher index p*N + i, locked cells -1 */
static void fd3d_pair_apply(struct interact_ctx *par, Mat A, double sgn, const double *d0, const double *d1, double *o0, double *o1)
{
  struct fd_vars *fd = par->medium->rsf->fd;
  PetscScalar *a, *b;
  PetscInt lo, hi;
  int i, p, N = fd->f3->N;
  const double *din[2] = {d0, d1};
  double *out[2] = {o0, o1};
  int g;
  PetscCallAbort(PETSC_COMM_WORLD,VecGetOwnershipRange(fd->v3a,&lo,&hi));
  PetscCallAbort(PETSC_COMM_WORLD,VecGetArray(fd->v3a,&a));
  for(p = 0;p < 2;p++)
    for(i = 0;i < N;i++){
      g = fd->g_of_s[p*N + i];
      if((g >= lo) && (g < hi))
        a[g - lo] = din[p][i];
    }
  PetscCallAbort(PETSC_COMM_WORLD,VecRestoreArray(fd->v3a,&a));
  PetscCallAbort(PETSC_COMM_WORLD,MatMult(A,fd->v3a,fd->v3b));
  PetscCallAbort(PETSC_COMM_WORLD,fd_full_get_read(fd->v3b,&fd->sc3,&fd->v3all,&b));
  for(p = 0;p < 2;p++)
    for(i = 0;i < N;i++){
      g = fd->g_of_s[p*N + i];
      out[p][i] = (g >= 0) ? sgn*PetscRealPart(b[g]) : 0.0;
    }
  PetscCallAbort(PETSC_COMM_WORLD,fd_full_put_read(fd->v3b,&fd->sc3,&fd->v3all,&b));
}
/* the static shear tractions of the two planes by Is (callback of the two-plane gate) */
static void fd3d_pair_static_is(void *ctx, const double *d0, const double *d1, double *o0, double *o1)
{
  struct interact_ctx *par = (struct interact_ctx *)ctx;
  fd3d_pair_apply(par,par->medium->Is,1.0,d0,d1,o0,o1);
}
/* the static normal tractions on plane p by In (callback of the two-plane gate) */
static void fd3d_pair_static_in(void *ctx, int p, const double *d_other, const double *d_own, double *out)
{
  struct interact_ctx *par = (struct interact_ctx *)ctx;
  struct fd_vars *fd = par->medium->rsf->fd;
  int N = fd->f3->N;
  double *o0 = malloc(sizeof(double)*N), *o1 = malloc(sizeof(double)*N);
  if(p == 0)
    fd3d_pair_apply(par,par->medium->In,-1.0,d_own,d_other,o0,o1);
  else
    fd3d_pair_apply(par,par->medium->In,-1.0,d_other,d_own,o0,o1);
  memcpy(out,p == 0 ? o0 : o1,sizeof(double)*N);
  free(o0);
  free(o1);
}

/* setup for two parallel planes of equal squares (stepovers): strike slip, whole space or
   (vertical planes) half space by the mirror image; one lattice for both (along strike and
   by depth), cells of a plane without a patch are locked */
static PetscErrorCode fd3d_setup_pair(struct interact_ctx *par, struct fd_vars *fd)
{
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  PetscInt n = medium->nrflt, gi, c, ncols;
  const PetscInt *cols;
  const PetscScalar *vals;
  double dx, ls = fd->length_scale, e1[3], e2[3], nn[3], x0[3], e3t[3], dpl[2] = {0, 0}, lo1 = 1e300, lo2 = 1e300, hi1 = -1e300, hi2 = -1e300, *pa, *pb, sgn, Wt;
  double dev[2] = {0, 0}, nrm[2] = {0, 0}, devn = 0.0, nrmn = 0.0;
  int *plane, nx, nz, N, i, k, p;
  double d[3];
  double dn;
  double zmax;
  double fi;
  double fj;
  int ii;
  int jj;
  int s;
  PetscMPIInt sz;
  struct fd3d *f;
  PetscInt rlo;
  PetscInt rhi;
  int *pl_of;
  int *s_of;
  int si;
  int sj;
  int pr;
  int ti;
  int tj;
  int di;
  int dj;
  int ps;
  int self;
  int nt;
  double ours;
  double dv;
  const double *ko;
  int djr;
  int dji;
  double sums[6];
  PetscFunctionBeginUser;
  PetscCheck(rsf->slip_mode == STRIKE,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: two 3-D planes need strike slip (-rsf_slip_mode 0)");
  dx = 2.0*fault[0].l*ls;
  for(k = 0;k < 3;k++){
    e1[k] = fault[0].t_strike[k];
    e2[k] = fault[0].t_dip[k];
    nn[k] = fault[0].normal[k];
    x0[k] = fault[0].x[k]*ls;
  }
  if(e2[2] > 0.0)
    for(k = 0;k < 3;k++)
      e2[k] = -e2[k];          /* rows by depth */
  PetscCall(PetscMalloc3(n,&pa,n,&pb,n,&plane));
  dpl[1] = 1e300;
  for(i = 0;i < n;i++){
    PetscCheck((fabs(2.0*fault[i].l*ls - dx) < 1e-6*dx) && (fabs(2.0*fault[i].w*ls - dx) < 1e-6*dx),PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "-fd_mode: 3-D elements must be squares of one size (patch %d)",i);
    PetscCheck(fabs(fault[i].normal[0]*nn[0] + fault[i].normal[1]*nn[1] + fault[i].normal[2]*nn[2]) > 1.0 - 1e-9,PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "-fd_mode: the 3-D planes must be parallel (patch %d)",i);
    for(k = 0;k < 3;k++)
      d[k] = fault[i].x[k]*ls - x0[k];
    dn = d[0]*nn[0] + d[1]*nn[1] + d[2]*nn[2];
    if(fabs(dn) < 1e-6*dx)
      plane[i] = 0;
    else{
      if(dpl[1] > 1e299)
        dpl[1] = dn;
      PetscCheck(fabs(dn - dpl[1]) < 1e-6*dx,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: at most two parallel 3-D planes (patch %d at %g m)",i,dn);
      plane[i] = 1;
    }
    pa[i] = d[0]*e1[0] + d[1]*e1[1] + d[2]*e1[2];
    pb[i] = d[0]*e2[0] + d[1]*e2[1] + d[2]*e2[2];
    if(pa[i] < lo1)
      lo1 = pa[i];
    if(pa[i] > hi1)
      hi1 = pa[i];
    if(pb[i] < lo2)
      lo2 = pb[i];
    if(pb[i] > hi2)
      hi2 = pb[i];
  }
  nx = (int)floor((hi1 - lo1)/dx + 0.5) + 1;
  nz = (int)floor((hi2 - lo2)/dx + 0.5) + 1;
  N = nx*nz;
  fd->mirror3 = PETSC_FALSE;
  fd->surf3 = PETSC_FALSE;
  if(!medium->full_space){
    zmax = -1e300;
    PetscCheck(fabs(nn[2]) < 1e-9,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: two 3-D planes in a half space must be vertical (mirror image)");
    for(i = 0;i < n;i++)
      if(fault[i].x[INT_Z]*ls > zmax)
        zmax = fault[i].x[INT_Z]*ls;
    PetscCheck(fabs(zmax + 0.5*dx) < 1e-6*dx,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: 3-D half space: the shallowest row must reach the surface");
    fd->mirror3 = PETSC_TRUE;
  }
  /* the receiver plane's offset along the kernel frame's x3: the kernels take the slip as the
     motion of the +x3 side relative to the -x3 side, interact as that of the side its normal
     points to, so x3 is measured along interact's normal (the in-plane axes then follow; the
     strike-slip kernels are even in x2). Checked by the normal-traction gate against In. */
  (void)e3t;
  sgn = 1.0;
  Wt = sgn*dpl[1];
  PetscCall(PetscMalloc1(2*N,&fd->g_of_s));
  for(i = 0;i < 2*N;i++)
    fd->g_of_s[i] = -1;
  for(i = 0;i < n;i++){
    fi = (pa[i] - lo1)/dx;
    fj = (pb[i] - lo2)/dx;
    ii = (int)floor(fi + 0.5);
    jj = (int)floor(fj + 0.5);
    s = plane[i]*N + ii*nz + jj;
    PetscCheck((fabs(fi - ii) < 1e-6) && (fabs(fj - jj) < 1e-6),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: patch %d is off the common 3-D lattice",i);
    PetscCheck(fd->g_of_s[s] < 0,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: duplicate patch in the 3-D lattice (patch %d)",i);
    fd->g_of_s[s] = i;
  }
  fd->dt_min = fd->cfl*dx/fd->beta;
  fd->nx3 = nx;
  fd->nz3 = nz;
  fd->n3tot = 2*N;
#ifdef FD3D_MPI
  {
    PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD,&sz));
    if(sz > 1)
      fd3d_set_comm(PETSC_COMM_WORLD);
  }
#endif
  fd->tab3 = fd3d_tab_create(nx,fd->mirror3 ? 2*nz : nz,dx,fd->dt_min,fd->alpha,fd->beta,fd->rho,(int)fd->lmax);
  PetscCheck(fd->tab3,PETSC_COMM_WORLD,PETSC_ERR_MEM,"rsf_fd_setup: 3-D table allocation failed");
  fd->f3 = fd3d_create2(fd->tab3,nz,fd->mirror3 ? 1 : 0);
  fd->f3b = fd3d_create2(fd->tab3,nz,fd->mirror3 ? 1 : 0);
  PetscCheck(fd->f3 && fd->f3b,PETSC_COMM_WORLD,PETSC_ERR_MEM,"rsf_fd_setup: 3-D marcher allocation failed");
  for(p = 0;p < 2;p++){
    f = p ? fd->f3b : fd->f3;
    PetscCall(fd3d_set_friction(f,rsf,fault,fd->nl,fd->g_of_s + p*N,N));
  }
  fd->pair3 = fd3d_pair_create(fd->f3,fd->f3b,Wt,1);
  PetscCheck(fd->pair3,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: the two 3-D planes (%g m apart) interact within one step; use smaller elements",fabs(dpl[1]));
  fd->pair3->static_fn = fd3d_pair_static_is;
  fd->pair3->static_ctx = (void *)par;
  fd->pair3->normal_coupling = rsf->calc_sigma_dot ? 1 : 0;
  if(rsf->calc_sigma_dot){
    fd->pair3->static_n_fn = fd3d_pair_static_in;
    fd->pair3->static_n_ctx = (void *)par;
  }
  /* static gate: Is against the self (p = q) and cross (p != q) tables, off the 3 x 3 self
     neighbourhood; the cross tables' static slopes are in pair3->ks_off */
  {
    pl_of = malloc(sizeof(int)*n);
    s_of = malloc(sizeof(int)*n);
    for(i = 0;i < 2*N;i++)
      if(fd->g_of_s[i] >= 0){
        pl_of[fd->g_of_s[i]] = i/N;
        s_of[fd->g_of_s[i]] = i%N;
      }
    PetscCall(MatGetOwnershipRange(medium->Is,&rlo,&rhi));
    for(gi = rlo;gi < rhi && gi < n;gi++){
      si = s_of[gi]/nz;
      sj = s_of[gi]%nz;
      pr = pl_of[gi];
      PetscCall(MatGetRow(medium->Is,gi,&ncols,&cols,&vals));
      for(c = 0;c < ncols;c++){
        ti = s_of[cols[c]]/nz;
        tj = s_of[cols[c]]%nz;
        di = si - ti;
        dj = sj - tj;
        ps = pl_of[cols[c]];
        self = (ps == pr);
        nt = fd->mirror3 ? 2*nz : nz;
        ours = 0.0;
        ko = self ? fd->tab3->ks_off : fd->pair3->ks_off[ps][0];
        if(self && (abs(di) <= 1) && (abs(dj) <= 1))
          continue;
        if(fd->mirror3){
          djr = (nz + sj) - (nz + tj);
          dji = (nz + sj) - (nz - 1 - tj);
          ours = ko[(size_t)(di + nx - 1)*(2*nt - 1) + (djr + nt - 1)] + ko[(size_t)(di + nx - 1)*(2*nt - 1) + (dji + nt - 1)];
        }else
          ours = ko[(size_t)(di + nx - 1)*(2*nt - 1) + (dj + nt - 1)];
        dv = PetscRealPart(vals[c]) - ours;
        dev[!self] += dv*dv;
        nrm[!self] += PetscRealPart(vals[c])*PetscRealPart(vals[c]);
      }
      PetscCall(MatRestoreRow(medium->Is,gi,&ncols,&cols,&vals));
    }
    if(medium->In){                                 /* normal traction across planes: tables (tension +) against -In */
      for(gi = rlo;gi < rhi && gi < n;gi++){
        si = s_of[gi]/nz;
        sj = s_of[gi]%nz;
        pr = pl_of[gi];
        PetscCall(MatGetRow(medium->In,gi,&ncols,&cols,&vals));
        for(c = 0;c < ncols;c++){
          ti = s_of[cols[c]]/nz;
          tj = s_of[cols[c]]%nz;
          di = si - ti;
          dj = sj - tj;
          ps = pl_of[cols[c]];
          nt = fd->mirror3 ? 2*nz : nz;

          ko = fd->pair3->ks_off[ps][1];
          if(ps == pr)
            continue;
          if(fd->mirror3){
            djr = (nz + sj) - (nz + tj);
            dji = (nz + sj) - (nz - 1 - tj);
            ours = ko[(size_t)(di + nx - 1)*(2*nt - 1) + (djr + nt - 1)] + ko[(size_t)(di + nx - 1)*(2*nt - 1) + (dji + nt - 1)];
          }else
            ours = ko[(size_t)(di + nx - 1)*(2*nt - 1) + (dj + nt - 1)];
          dv = -PetscRealPart(vals[c]) - ours;
          devn += dv*dv;
          nrmn += PetscRealPart(vals[c])*PetscRealPart(vals[c]);
        }
        PetscCall(MatRestoreRow(medium->In,gi,&ncols,&cols,&vals));
      }
    }
    {
      sums[0] = dev[0];
      sums[1] = dev[1];
      sums[2] = nrm[0];
      sums[3] = nrm[1];
      sums[4] = devn;
      sums[5] = nrmn;
      PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,sums,6,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
      dev[0] = sqrt(sums[0]/(sums[2] + 1e-300));
      dev[1] = sqrt(sums[1]/(sums[3] + 1e-300));
      devn = (sums[5] > 0.0) ? sqrt(sums[4]/sums[5]) : -1.0;
    }
    free(pl_of);
    free(s_of);
  }
  PetscCall(PetscFree3(pa,pb,plane));
  PetscCall(MatCreateVecs(medium->Is,&fd->v3a,&fd->v3b));
  fd->nrec = 64;
  fd->irec = 0;
  fd->nrec_used = 0;
  PetscCall(PetscMalloc2(fd->nrec,&fd->rec_t,(size_t)fd->nrec*2*N,&fd->rec_v));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D, two parallel planes %g m apart, one lattice of %d x %d squares of %g m, dt_min %.3e s, window %d lags, FFT %d x %d, %s\n",
      fabs(dpl[1]),nx,nz,dx,(double)fd->dt_min,fd->tab3->L,fd->tab3->Mx,fd->tab3->Mz,fd->mirror3 ? "half space (mirror image)" : "whole space"));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D static gate, two planes: rel dev of the tables from Is %.3e within planes, %.3e across, normal traction across from -In %.3e%s; normal-stress coupling %s\n",
      dev[0],dev[1],devn,fd->mirror3 ? " (mirror: a few percent expected)" : "",fd->pair3->normal_coupling ? "on (exact In)" : "off"));
  PetscCheck((devn < 0.0) || fd->mirror3 || (devn <= 5.0*fd->gate_tol),PETSC_COMM_WORLD,PETSC_ERR_USER,"rsf_fd_setup: 3-D normal-traction gate failed for the two planes (%g)",devn);
  PetscCheck(fd->mirror3 || ((dev[0] <= 5.0*fd->gate_tol) && (dev[1] <= 5.0*fd->gate_tol)),PETSC_COMM_WORLD,PETSC_ERR_USER,
      "rsf_fd_setup: 3-D static gate failed for the two planes (%g, %g)",dev[0],dev[1]);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* static traction at cell sg from unit slip of cell tg of one plane, from the offset table (nt rows: more than the plane's nz with the
   mirror image, which is added, and for a fault that continues above the surface);
   returns 0 for the 3 x 3 self neighbourhood, whose regularisation may differ from interact's */
static int fd3d_table_static(const struct fd_vars *fd, int sg, int tg, double *k)
{
  int nz = fd->nz3, nt = fd->tab3->nz, si = sg/nz, sj = sg%nz, ti = tg/nz, tj = tg%nz, di = si - ti;
  const double *row = fd->tab3->ks_off + (size_t)(di + fd->nx3 - 1)*(2*nt - 1) + nt - 1;
  if((abs(di) <= 1) && (abs(sj - tj) <= 1))
    return 0;
  *k = row[sj - tj];
  if(fd->mirror3)
    *k += row[sj + 1 + tj];                                   /* the image of the source */
  return 1;
}
/* static gate of one plane: squared deviation dev of the offset table from Is and squared norm nrm of Is; every entry of a
   dense Is, FD3D_NPROBE columns (by products with unit slip) of an H-matrix. s_of_g: marcher cell of patch g */
#define FD3D_NPROBE 9
static PetscErrorCode fd3d_static_gate(struct med *medium, const struct fd_vars *fd, const int *s_of_g, double *dev, double *nrm)
{
  PetscInt n = medium->nrflt, gi, rlo, rhi, ncols, c, g;
  const PetscInt *cols;
  const PetscScalar *vals;
  PetscScalar *a;
  Vec e, k;
  int q;
  double ours, v, sums[2] = {0.0, 0.0};
  PetscFunctionBeginUser;
  PetscCall(MatGetOwnershipRange(medium->Is,&rlo,&rhi));
  if(medium->use_hmatrix == 0){
    for(gi = rlo;(gi < rhi) && (gi < n);gi++){
      PetscCall(MatGetRow(medium->Is,gi,&ncols,&cols,&vals));
      for(c = 0;c < ncols;c++)
        if(fd3d_table_static(fd,s_of_g[gi],s_of_g[cols[c]],&ours)){
          v = PetscRealPart(vals[c]);
          sums[0] += (v - ours)*(v - ours);
          sums[1] += v*v;
        }
      PetscCall(MatRestoreRow(medium->Is,gi,&ncols,&cols,&vals));
    }
  }else{
    PetscCall(MatCreateVecs(medium->Is,&e,&k));
    PetscCall(VecGetOwnershipRange(k,&rlo,&rhi));
    for(q = 0;q < FD3D_NPROBE;q++){
      /* corners, edge middles and centre of the plane */
      g = fd->g_of_s[(q/3)*(fd->nx3 - 1)/2*fd->nz3 + (q%3)*(fd->nz3 - 1)/2];
      PetscCall(VecSet(e,0.0));
      PetscCall(VecSetValue(e,g,1.0,INSERT_VALUES));
      PetscCall(VecAssemblyBegin(e));
      PetscCall(VecAssemblyEnd(e));
      PetscCall(MatMult(medium->Is,e,k));
      PetscCall(VecGetArray(k,&a));
      for(gi = rlo;(gi < rhi) && (gi < n);gi++)
        if(fd3d_table_static(fd,s_of_g[gi],s_of_g[g],&ours)){
          v = PetscRealPart(a[gi - rlo]);
          sums[0] += (v - ours)*(v - ours);
          sums[1] += v*v;
        }
      PetscCall(VecRestoreArray(k,&a));
    }
    PetscCall(VecDestroy(&e));
    PetscCall(VecDestroy(&k));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D static gate with an H-matrix Is: %d columns compared\n",FD3D_NPROBE));
  }
  PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,sums,2,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
  *dev = sums[0];
  *nrm = sums[1];
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* 3-D setup from interact's patches: -fd_hs_static goes to the multi-plane path (whole-space
   dynamics, exact half-space statics); otherwise one plane (lattice: whole space, mirror image for a
   vertical strike-slip fault at the surface, or the virtual surface), two parallel planes
   (fd3d_setup_pair) or several planes (fd3d_setup_multi) */
PetscErrorCode fd3d_setup_from_geometry(struct interact_ctx *par, struct fd_vars *fd)
{
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  PetscInt n = medium->nrflt, k;
  double dx, e1[3], e2[3], nn[3], x0[3], lo1 = 1e300, lo2 = 1e300, hi1 = -1e300, hi2 = -1e300, *pa, *pb, dev = 0.0, nrm = 0.0, ls;
  int nx, nz, *cnt, *s_of_g, i;
  int off;
  double dn;
  int par2;
  int nplanes;
  double dn2;
  double cosn;
  double doff;
  int vertical;
  double tmp;
  double zmax;
  double fi;
  double fj;
  int ii;
  int jj;
  PetscMPIInt sz;
  double sind0;
  double zc0;
  double ztop0;
  int g;
  PetscInt nk;
  PetscInt ts;
  double sind;
  double cosd;
  double dipdeg;
  double ytop;
  double ztop;
  double ys0;
  double Wd;
  double fsign;
  int m;
  int mg;
  int nys;
  int nxs;
  int Lsf;
  double up[3];
  double yh[3];
  double yn;
  double cr;
  double nloc[3];
  double ss;
  double hx;
  double *yc;
  double *wy;
  double y;
  double w;
  double ylo;
  double yhi;
  double band;
  int nr;
  int cap;
  double dep;
  int a;
  int b;
  double t1;
  double t2;
  struct fd3d_layer *ly;
  double mb;
  double wmin;
  double wmax;
  int q;
  double x0f;
  double rmax;
  PetscFunctionBeginUser;
  PetscCheck((rsf->slip_mode == STRIKE) || (rsf->slip_mode == DIP),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: 3-D needs a fixed slip direction (-rsf_slip_mode strike or dip)");
  ls = fd->length_scale;
  dx = 2.0*fault[0].l*ls;
  if(fd->hs_static && !medium->full_space){
    /* -fd_hs_static (fd_plan.md G4): any fault geometry in a half space through the several-plane
       path without images or virtual surface: dynamics of the whole space, statics exact from
       interact's half-space Is (and In) */
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: -fd_hs_static: whole-space elastodynamics with exact half-space statics (no free-surface reflections)\n"));
    PetscCall(fd_need_dense(medium,"-fd_hs_static"));
    return fd3d_setup_multi(par,fd);
  }
  {
    /* two parallel planes (stepovers, fd_plan.md P2): elements off the plane of patch 0 */
    off = 0;
    for(i = 0;i < n;i++){
      dn = 0.0;
      for(k = 0;k < 3;k++)
        dn += (fault[i].x[k] - fault[0].x[k])*ls*fault[0].normal[k];
      if(fabs(dn) > 1e-6*dx)
        off = 1;
    }
    if(off){
      PetscCall(fd_need_dense(medium,"several 3-D planes"));
      /* two parallel planes with strike slip: the Toeplitz pair (P1/P2, half space and MPI);
	 anything else (other orientations, more planes, dip slip): several planes (G2) */
      par2 = (rsf->slip_mode == STRIKE);
      nplanes = 1;
      dn2 = 0.0;
      for(i = 0;i < n && par2;i++){
        cosn = fault[i].normal[0]*fault[0].normal[0] + fault[i].normal[1]*fault[0].normal[1] + fault[i].normal[2]*fault[0].normal[2];
        doff = 0.0;
        if(cosn < 1.0 - 1e-9)
          par2 = 0;
        for(k = 0;k < 3;k++)
          doff += (fault[i].x[k] - fault[0].x[k])*ls*fault[0].normal[k];
        if(fabs(doff) > 1e-6*dx){
          if(nplanes == 1){
            nplanes = 2;
            dn2 = doff;
          } else if(fabs(doff - dn2) > 1e-6*dx)
            par2 = 0;
        }
      }
      if(par2 && (medium->full_space || (fabs(fault[0].normal[2]) < 1e-9)))
        return fd3d_setup_pair(par,fd);
      return fd3d_setup_multi(par,fd);
    }
  }
  /* half space: a vertical strike-slip fault reaching the surface uses the mirror image (plus
     -fd_layer); any other planar fault (or -fd_surface 1) uses the full virtual surface, with
     grid axis 1 along strike and slip along axis 1 (strike) or axis 2 (dip) */
  fd->surf3 = PETSC_FALSE;
  if(!medium->full_space){
    vertical = fabs(fault[0].normal[2]) < 1e-9;
    if(fd->surface_opt || !vertical || (rsf->slip_mode == DIP))
      fd->surf3 = PETSC_TRUE;
  }
  for(k = 0;k < 3;k++){
    if(fd->surf3){
      e1[k] = fault[0].t_strike[k];
      e2[k] = fault[0].t_dip[k];
    } else{
      e1[k] = (rsf->slip_mode == STRIKE) ? fault[0].t_strike[k] : fault[0].t_dip[k];
      e2[k] = (rsf->slip_mode == STRIKE) ? fault[0].t_dip[k] : fault[0].t_strike[k];
    }
    nn[k] = fault[0].normal[k];
    x0[k] = fault[0].x[k]*ls;
  }
  PetscCall(PetscMalloc2(n,&pa,n,&pb));
  for(i = 0;i < n;i++){
    double d[3];
    PetscCheck((fabs(2.0*fault[i].l*ls - dx) < 1e-6*dx) && (fabs(2.0*fault[i].w*ls - dx) < 1e-6*dx),PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "-fd_mode: 3-D elements must be squares of one size (patch %d: half-lengths %g, %g)",i,fault[i].l,fault[i].w);
    PetscCheck(fabs(fault[i].normal[0]*nn[0] + fault[i].normal[1]*nn[1] + fault[i].normal[2]*nn[2]) > 1.0 - 1e-9,PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "-fd_mode: 3-D elements must lie on one plane (patch %d has a different orientation)",i);
    for(k = 0;k < 3;k++)
      d[k] = fault[i].x[k]*ls - x0[k];
    dn = d[0]*nn[0] + d[1]*nn[1] + d[2]*nn[2];
    PetscCheck(fabs(dn) < 1e-6*dx,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: 3-D elements must lie on one plane (patch %d is %g m off)",i,dn);
    pa[i] = d[0]*e1[0] + d[1]*e1[1] + d[2]*e1[2];
    pb[i] = d[0]*e2[0] + d[1]*e2[1] + d[2]*e2[2];
    if(pa[i] < lo1)
      lo1 = pa[i];
    if(pa[i] > hi1)
      hi1 = pa[i];
    if(pb[i] < lo2)
      lo2 = pb[i];
    if(pb[i] > hi2)
      hi2 = pb[i];
  }
  nx = (int)floor((hi1 - lo1)/dx + 0.5) + 1;
  nz = (int)floor((hi2 - lo2)/dx + 0.5) + 1;
  fd->mirror3 = PETSC_FALSE;
  if(fd->surf3){
    /* rows ordered by depth (row 0 shallowest): flip the dip axis if it points up */
    if(e2[2] > 0.0){
      for(i = 0;i < n;i++)
        pb[i] = -pb[i];
      {
        tmp = lo2;
        lo2 = -hi2;
        hi2 = -tmp;
      }
      for(k = 0;k < 3;k++)
        e2[k] = -e2[k];
    }
  }else if(!medium->full_space){
    /* half space: vertical fault reaching the surface z = 0, mirror image in the surface.
       Order the rows by depth (row 0 at the surface) */
    zmax = -1e300;
    PetscCheck(fabs(nn[2]) < 1e-9,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: 3-D half space needs a vertical fault");
    for(i = 0;i < n;i++)
      if(fault[i].x[INT_Z]*ls > zmax)
        zmax = fault[i].x[INT_Z]*ls;
    PetscCheck(fabs(zmax + 0.5*dx) < 1e-6*dx,PETSC_COMM_WORLD,PETSC_ERR_SUP,
        "-fd_mode: 3-D half space: the shallowest row must reach the surface (centre at -dx/2, have %g)",zmax);
    if(e2[2] > 0.0){		/* dip axis points up: flip so that row index grows with depth */
      for(i = 0;i < n;i++)
        pb[i] = -pb[i];
      {
        tmp = lo2;
        lo2 = -hi2;
        hi2 = -tmp;
      }
      for(k = 0;k < 3;k++)
        e2[k] = -e2[k];
    }
    fd->mirror3 = PETSC_TRUE;
  }
  PetscCheck(nx*nz == n,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: 3-D elements must form a complete %d x %d grid (have %d)",nx,nz,(int)n);
  PetscCall(PetscCalloc1(n,&cnt));
  PetscCall(PetscMalloc1(n,&fd->g_of_s));
  PetscCall(PetscMalloc1(n,&s_of_g));
  for(i = 0;i < n;i++){
    fi = (pa[i] - lo1)/dx;
    fj = (pb[i] - lo2)/dx;
    ii = (int)floor(fi + 0.5);
    jj = (int)floor(fj + 0.5);
    PetscCheck((fabs(fi - ii) < 1e-6) && (fabs(fj - jj) < 1e-6),PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: patch %d is off the regular 3-D grid",i);
    cnt[ii*nz + jj]++;
    fd->g_of_s[ii*nz + jj] = i;
    s_of_g[i] = ii*nz + jj;
  }
  for(i = 0;i < n;i++)
    PetscCheck(cnt[i] == 1,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: duplicate or missing patch in the 3-D grid");
  PetscCall(PetscFree(cnt));
  PetscCall(PetscFree2(pa,pb));
  fd->dt_min = fd->cfl*dx/fd->beta;
  fd->nx3 = nx;
  fd->nz3 = nz;
#ifdef FD3D_MPI
  {
    PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD,&sz));
    if(sz > 1)
      fd3d_set_comm(PETSC_COMM_WORLD);
  }
#endif
  if(fd->surf3){
    /* a fault whose top edge lies in the surface continues above it by next rows tied to the
       top row (fd_plan.md B7): the table has nz + next rows */
    sind0 = fabs(e2[2]);
    zc0 = fault[fd->g_of_s[0]].x[INT_Z]*ls;
    ztop0 = zc0 + 0.5*dx*sind0;
    fd->next3 = (fd->surf_extend >= 0) ? (int)fd->surf_extend : ((fabs(ztop0) < 1e-6*dx) ? 1 : 0);
    fd->tab3 = fd3d_tab_create_c(nx,nz + fd->next3,dx,fd->dt_min,fd->alpha,fd->beta,fd->rho,(int)fd->lmax,(rsf->slip_mode == STRIKE) ? 1 : 2);
  }else
    fd->tab3 = fd3d_tab_create(nx,fd->mirror3 ? 2*nz : nz,dx,fd->dt_min,fd->alpha,fd->beta,fd->rho,(int)fd->lmax);
  PetscCheck(fd->tab3,PETSC_COMM_WORLD,PETSC_ERR_MEM,"rsf_fd_setup: 3-D table allocation failed");
  PetscCall(fd3d_static_gate(medium,fd,s_of_g,&dev,&nrm));
  PetscCall(PetscFree(s_of_g));
  dev = sqrt(dev/(nrm + 1e-300));
  fd->f3 = fd->surf3 ? fd3d_create3(fd->tab3,nz,0,fd->next3) : fd3d_create2(fd->tab3,nz,fd->mirror3 ? 1 : 0);
  PetscCheck(fd->f3,PETSC_COMM_WORLD,PETSC_ERR_MEM,"rsf_fd_setup: 3-D marcher allocation failed");
  fd->f3->law = 1;
  fd->f3->f0 = rsf->f0;
  fd->f3->V0 = rsf->v0;
  fd->f3->nl = (int)fd->nl;
  PetscCall(PetscMalloc4(n,&fd->f3->a,n,&fd->f3->b,n,&fd->f3->Lc,n,&fd->f3->theta));
  for(i = 0;i < n;i++){
    g = fd->g_of_s[i];
    fd->f3->a[i] = fault[g].mu_sa;
    fd->f3->b[i] = fault[g].mu_db;
    fd->f3->Lc[i] = rsf->dc_vec ? rsf->dc_vec[g]*1.0 : rsf->dc;
  }
  fd->f3->static_fn = fd3d_static_is;
  fd->f3->static_ctx = (void *)par;
  {
    nk = 0;                              /* -fd_nk 1: Newton-Krylov for long steps (fd_plan.md L1) */
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_nk",&nk,NULL));
    if(nk)
      fd->f3->nk = (int)nk;
  }
  {
    ts = 0;                              /* -fd_table_statics 1: the tables' own statics instead of Is (experiments) */
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-fd_table_statics",&ts,NULL));
    if(ts){
      fd->f3->static_fn = NULL;
      fd->f3->static_ctx = NULL;
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D static part from the tables (-fd_table_statics 1), not from Is\n"));
    }
  }
  if(fd->surf3){
    /* full virtual surface: the marcher's frame has x' along strike (column 0 at x' = 0),
       y' horizontal towards the up-dip side, z up; element (0, 0) centred at y' = 0 */
    sind = -e2[2];
    cosd = sqrt(1.0 - sind*sind);
    dipdeg = asin(sind)*180.0/M_PI;
    /* surface elements of dx/m: m = 4 by default. With the NL scheme the surface's shear
       components grew in a random-perturbation test at cS dt/hs = 1 (m = 2) and decayed at 0.5
       (m = 1) and 2 (m = 4); m = 4 also meets the static accuracy rule (a quarter of the fault
       element near the trace) */
    m = (int)fd->surf_m;
    mg = (int)(fd->surf_ext > 0 ? fd->surf_ext : (nz > 2 ? nz : 2));
    /* the unstable band (cS dt/hs about 0.85 to 1.05, fd_plan.md B3): with the default, keep
       cS dt/hs = m cfl at 2 or more (m = 4 at cfl 0.5, more for smaller steps) */
    if(fd->surf_m_default)
      while(m*fd->cfl < 1.999)
        m++;
    if(m*fd->cfl > 0.8 && m*fd->cfl < 1.2)
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: WARNING: surface elements of dx/%d give cS dt/hs = %.2f, inside the band where the surface's shear modes grow (0.85 to 1.05)\n",m,(double)(m*fd->cfl)));
    zc0 = fault[fd->g_of_s[0]].x[INT_Z]*ls;
    ytop = 0.5*dx*cosd;
    ztop = zc0 + 0.5*dx*sind;
    PetscCheck(ztop <= 1e-6*dx,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-fd_mode: the fault must lie below the surface (top edge at z = %g m)",ztop);
    Wd = nz*dx*cosd;
    /* rows: the fault's surface projection plus mg fault elements either side; the top edge line
       (y' = ytop) on a row boundary when the fault reaches the surface */
    ys0 = ytop - Wd - mg*dx;
    ys0 = ytop - ceil((ytop - ys0)/(dx/m))*(dx/m);
    nys = (int)ceil((ytop + mg*dx - ys0)/(dx/m));
    nxs = (nx + 2*mg)*m;
    Lsf = (int)ceil(sqrt(pow((nx + 2*mg)*dx, 2) + pow(Wd + 2*mg*dx, 2) + pow(nz*dx*sind - ztop, 2))/(fd->beta*fd->dt_min)) + 2;
    {
      /* sign of the QD slip direction in the surface code's frame (x' = strike, e2 = up dip,
         y' = horizontal part of up dip): dip slip along interact's t_dip, strike slip along
         t_strike in a frame that may be left-handed */
      up[0] = -e2[0];
      up[1] = -e2[1];
      up[2] = -e2[2];
      yh[0] = up[0];
      yh[1] = up[1];
      yh[2] = 0.0;
      yn = sqrt(up[0]*up[0] + up[1]*up[1]);
      if(yn > 1e-12){
        yh[0] /= yn;
        yh[1] /= yn;
      } else {
        yh[0] = -e1[1];
        yh[1] = e1[0];
      }
      cr = e1[0]*yh[1] - e1[1]*yh[0];                                  /* (x' x y') . z */
      fsign = (rsf->slip_mode == STRIKE) ? (cr > 0 ? 1.0 : -1.0) : (fault[0].t_dip[2] > 0.0 ? 1.0 : -1.0);
      {
        /* side: the kernels move the side their normal e3 = e1 x e2 (frame of the surface code,
           in global coordinates (x' along e1, y' horizontal up dip, z)) points to, interact the side
           its normal points to; a mismatch reverses the slip variable as well (fd_plan.md P2) */
        /* in the surface code's own frame (x' = e1, y' = horizontal up dip, z up), where the
           kernels live: its e3 = (0, -sin(dip), cos(dip)); interact's normal there */
        nloc[0] = nn[0]*e1[0] + nn[1]*e1[1] + nn[2]*e1[2];
        nloc[1] = nn[0]*yh[0] + nn[1]*yh[1];
        nloc[2] = nn[2];
        ss = (-sind*nloc[1] + cosd*nloc[2]) > 0.0 ? 1.0 : -1.0;
        if(ss < 0.0)
          PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: virtual surface: interact's fault normal points to the kernel frame's -e3 side\n"));
        fsign *= ss;
      }
    }
    if(fd->surf_grade){
      /* graded rows: elements of dx/m within one fault element of the trace (y' = ytop), then
         rows doubling in width (up to dx) out to the margins; all boundaries on the dx/m lattice
         through the trace */
      /* row width at y': no more than half the depth of the fault below that point (within the
         fault's surface projection d = top depth + (ytop - y') tan(dip); beyond the bottom edge
         the bottom depth; above the trace the distance from it), a power of two times dx/m
         between dx/m and dx, growing at most by two from row to row */
      hx = dx/m;
      ylo = ytop - Wd - mg*dx;
      yhi = ytop + mg*dx;
      if(fd->surf_trim > 0.0){                       /* experiment (fd_plan.md H1): surface only within a band of +-band m of the trace */
        band = fd->surf_trim;
        if(ytop - band > ylo)
          ylo = ytop - band;
        if(ytop + band < yhi)
          yhi = ytop + band;
      }
      nr = 0;
      cap = 4096;
      yc = malloc(sizeof(double)*cap);
      wy = malloc(sizeof(double)*cap);
#define ROW_W(dep, wprev) do{ double wa = 0.5*(dep); if(wa > dx) wa = dx; if(wa > 2*(wprev)) wa = 2*(wprev); w = hx; while(2*w <= wa + 1e-9) w *= 2.0; }while(0)
      /* dep: distance from the surface point to the nearest part of the fault (vertical depth over
         the projection, distance to the top or bottom edge line outside it) */
      /* dep: distance from the surface point (y, 0) to the fault's cross-section, the segment from
         the top edge (ytop, ztop) to the bottom edge (ytop - Wd, ztop - nz dx sin(dip)) */
#define SEG_DIST(yy) ({ double ay = ytop, az = ztop, by = ytop - Wd, bz = ztop - nz*dx*sind, vy = by - ay, vz = bz - az, \
        tt = ((yy - ay)*vy + (0.0 - az)*vz)/(vy*vy + vz*vz + 1e-30); if(tt < 0) tt = 0; if(tt > 1) tt = 1; \
        sqrt(pow(yy - (ay + tt*vy), 2) + pow(0.0 - (az + tt*vz), 2)); })
      for(y = ytop, w = hx; y < yhi - 1e-9; ){
        dep = SEG_DIST(y);
        ROW_W(dep, w);
        if(y + w > yhi + 1e-9)
          break;
        yc[nr] = y + 0.5*w;
        wy[nr++] = w;
        y += w;
      }
      for(y = ytop, w = hx; y > ylo + 1e-9; ){
        dep = SEG_DIST(y);
        ROW_W(dep, w);
        if(y - w < ylo - 1e-9)
          break;
        yc[nr] = y - 0.5*w;
        wy[nr++] = w;
        y -= w;
      }
#undef SEG_DIST
#undef ROW_W
      {
        for(a = 0; a < nr; a++)
          for(b = a + 1; b < nr; b++)
            if(yc[b] < yc[a]){
              t1 = yc[a];
              t2 = wy[a];
              yc[a] = yc[b];
              wy[a] = wy[b];
              yc[b] = t1;
              wy[b] = t2;
            }
      }
      nys = nr;
      fd->f3->layer = fd3d_surf_create_rows(fd->f3,-0.5*dx,ytop,ztop,dipdeg,(rsf->slip_mode == STRIKE) ? 1 : 2,m,nxs,nys,-0.5*dx - mg*dx,yc,wy,Lsf,fsign);
      free(yc);
      free(wy);
    }else
      fd->f3->layer = fd3d_surf_create(fd->f3,-0.5*dx,ytop,ztop,dipdeg,(rsf->slip_mode == STRIKE) ? 1 : 2,m,nxs,nys,-0.5*dx - mg*dx,ys0,Lsf,fsign);
    PetscCheck(fd->f3->layer,PETSC_COMM_WORLD,PETSC_ERR_LIB,"rsf_fd_setup: virtual surface setup failed");
    fd->f3->layer->normal_coupling = rsf->calc_sigma_dot ? 1 : 0;
    if(rsf->calc_sigma_dot){
      fd->f3->layer->static_n_fn = fd3d_static_in;
      fd->f3->layer->static_n_ctx = (void *)par;
    }
    {
      ly = fd->f3->layer;
      mb = 16.0*((double)5*(ly->L + 2)*ly->Mh*ly->nys*ly->nys + 9.0*(ly->L + 2)*ly->Mh*ly->nys*ly->nz + (double)ly->L*ly->Mh*(3*ly->nys + ly->nz))/1048576.0;
      wmin = 1e300;
      wmax = 0.0;
      for(q = 0; q < ly->nys; q++){
        if(ly->wy[q] < wmin)
          wmin = ly->wy[q];
        if(ly->wy[q] > wmax)
          wmax = ly->wy[q];
      }
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: virtual free surface: dip %.1f deg, %s slip, %d columns of %g m x %d rows of %g to %g m (3 unknowns each), %d lags, about %.0f MB; normal-stress changes %s\n",
          dipdeg,(rsf->slip_mode == STRIKE) ? "strike" : "dip",ly->nxs,ly->hx,ly->nys,wmin,wmax,ly->L,mb,rsf->calc_sigma_dot ? "on (exact static In)" : "off (no -calc_sigma_dot)"));
      if(fd->next3)
        PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: the fault reaches the surface: its plane continues %d row(s) above it, tied to the top row\n",(int)fd->next3));
    }
  }
  if(fd->mirror3 && (fd->layer_w > 0)){
    /* free-surface layer completing the mirror (fd_plan.md, stage A): a strip of opening
       elements of dx/m along the trace, +-layer_w fault elements wide, layer_margin fault
       elements beyond the fault ends */
    int mref = (int)fd->layer_m, mgn = (int)fd->layer_margin, Lly;
    x0f = -0.5*dx;                     /* the marcher's along-strike origin: element 0 centred at 0 */
    if(mgn < 0)
      mgn = (int)fd->layer_w;
    rmax = sqrt(pow((nx + 2*mgn)*dx, 2) + pow((nz + fd->layer_w)*dx, 2));
    Lly = (int)ceil(rmax/(fd->beta*fd->dt_min)) + 2;
    fd->f3->layer = fd3d_layer_create_fft(fd->f3,x0f,mref,(nx + 2*mgn)*mref,(int)(2*fd->layer_w*mref),x0f - mgn*dx,Lly);
    PetscCheck(fd->f3->layer,PETSC_COMM_WORLD,PETSC_ERR_LIB,"rsf_fd_setup: free-surface layer setup failed");
    {
      struct fd3d_layer *la = fd->f3->layer;
      double mbytes = 16.0*((double)la->L*la->Mx2*la->Mh2 + 2.0*la->L*la->Mh*la->nys*la->nz + (double)la->L*la->Mh*(la->nys + la->nz) + (double)la->L*la->Mx2*la->Mh2)/1048576.0;
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: free-surface layer: %d x %d opening elements of %g m (+-%d fault elements across the trace, %d beyond the ends), %d lags, about %.0f MB\n",
          la->nxs,la->nys,la->hx,(int)fd->layer_w,mgn,la->L,mbytes));
    }
  }
  PetscCall(MatCreateVecs(medium->Is,&fd->v3a,&fd->v3b));
  fd->nrec = 64;
  fd->irec = 0;
  fd->nrec_used = 0;
  PetscCall(PetscMalloc2(fd->nrec,&fd->rec_t,(size_t)fd->nrec*n,&fd->rec_v));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D, %d x %d squares of %g m, dt_min %.3e s, window %d lags, FFT %d x %d, tables %.1f MB\n",
      nx,nz,dx,(double)fd->dt_min,fd->tab3->L,fd->tab3->Mx,fd->tab3->Mz,
      (double)fd->tab3->L*fd->tab3->Mx*fd->tab3->Mh*sizeof(fd3d_cplx)/1048576.0));
  if(fd->mirror3)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D half space by mirror image: static operator of fault plus image deviates %.3e from the exact half-space Is "
                                            "(expected, a few percent); the dynamic phases use the exact Is for the static part\n",
        dev));
  else if(!fd->surf3)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D static gate: rel dev of Ks(tables) from Is %.3e (tol %g)\n",dev,(double)fd->gate_tol));
  if(fd->surf3)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 3-D half space by a virtual surface: the full-space tables deviate %.3e from the exact half-space Is "
                                            "(the free-surface part); the dynamic phases use the exact Is (and In) for the static part\n",
        dev));
  PetscCheck(fd->mirror3 || fd->surf3 || (dev <= 5.0*fd->gate_tol),PETSC_COMM_WORLD,PETSC_ERR_USER,
      "rsf_fd_setup: 3-D static limit deviates %.3e from the assembled Is: convention mismatch (a sign flip gives 2)",dev);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* segments from the 2-D geometry and one pair table per (source, receiver) */
/* the virtual free surface of a 2-D in-plane half plane (fd_plan.md M7 step 2c): traces where a
   fault segment ends within 1 percent of an element of the surface, shallow tops (within two
   elements) refined as well; surface y = 0, solid y < 0 */

/* ---------------- MPI for the 2-D dense tables (fd_plan.md M8) ----------------
   The unknowns of the marcher (segments in order, faults then surface) are split in blocks of
   rows, rank r owning rows N r / P .. N (r + 1) / P - 1. The dense lag tables keep only the own
   receiver rows; the static values and the windows are shared after each build, the operators
   K_k and the history gathered from the owners, so every row is computed whole on one rank and
   the results do not depend on the number of ranks. */
static int fd_seg_off(const struct fd_vars *fd, int l)
{
  int m, off;
  off = 0;
  for(m = 0;m < l;m++)
    off += fd->segs->seg[m].n;
  return off;
}
/* the number of 2-D unknowns of all segments (faults, then the surface) */
static int fd_ntot(const struct fd_vars *fd)
{
  return fd_seg_off(fd,fd->segs->nseg);
}
/* MPI: the receiver rows (global unknowns g = 0 .. N - 1, segment by segment) are dealt out in
   turn, row g to rank g mod size (2026-12-06; contiguous ranges before, which left the ranks with the
   deep rows, whose reflected series are the costliest, working while the others waited: own table
   build time 64 to 212 s on 4 ranks for a two-splay section). fd_rows_pack / fd_rows_unpack move
   the rows of ncol columns of rank r between the full array A and a packed buffer */
static int fd_rows_count(long N, int r, int size)
{
  return (int)((N - r + size - 1)/size);         /* rows r, r + size, ... below N */
}
/* rows of rank r of A into buf */
static void fd_rows_pack(const double *A, long N, int r, int size, int ncol, double *buf)
{
  long g;
  int c;
  size_t k;
  k = 0;
  for(g = r; g < N; g += size)
    for(c = 0; c < ncol; c++)
      buf[k++] = A[(size_t)g*ncol + c];
}
/* and back */
static void fd_rows_unpack(double *A, long N, int r, int size, int ncol, const double *buf)
{
  long g;
  int c;
  size_t k;
  k = 0;
  for(g = r; g < N; g += size)
    for(c = 0; c < ncol; c++)
      A[(size_t)g*ncol + c] = buf[k++];
}
/* every rank's rows of the N x ncol array A from their owners (all-gather of the packed rows) */
static void fd_rows_gather(const struct fd_vars *fd, double *A, long N, int ncol)
{
  int r, size, *cnt, *dsp;
  double *buf;
  size = fd->mpi_size;
  cnt = (int *)malloc(sizeof(int)*size);
  dsp = (int *)malloc(sizeof(int)*size);
  dsp[0] = 0;
  for(r = 0;r < size;r++){
    cnt[r] = fd_rows_count(N,r,size)*ncol;
    if(r > 0)
      dsp[r] = dsp[r - 1] + cnt[r - 1];
  }
  buf = (double *)malloc(sizeof(double)*((size_t)N*ncol > 0 ? (size_t)N*ncol : 1));
  fd_rows_pack(A,N,fd->mpi_rank,size,ncol,buf + dsp[fd->mpi_rank]);
  (void)MPI_Allgatherv(MPI_IN_PLACE,0,MPI_DATATYPE_NULL,buf,cnt,dsp,MPI_DOUBLE,PETSC_COMM_WORLD);   /* void routine: MPI errors abort */
  for(r = 0;r < size;r++)
    if(r != fd->mpi_rank)
      fd_rows_unpack(A,N,r,size,ncol,buf + dsp[r]);
  free(buf);
  free(cnt);
  free(dsp);
}
/* the static values of the other ranks' rows and the window of the whole pair (receiver segment l,
   its rows numbered from fd_seg_off(l) globally) */
static PetscErrorCode fd_pair_share(struct fd_vars *fd, struct fd_pair *p, int l)
{
  int ns, nr, i, j, off, L;
  double *A;
  PetscFunctionBeginUser;
  ns = p->src->n;
  nr = p->rcv->n;
  off = fd_seg_off(fd,l);
  /* rows of the segment in the global numbering: gather over an array of the whole system */
  A = (double *)calloc((size_t)fd_ntot(fd)*ns*2,sizeof(double));
  for(i = 0;i < nr;i++)
    for(j = 0;j < ns;j++){
      A[((size_t)(off + i)*ns + j)*2] = p->Kd_s[(size_t)i*ns + j];
      A[((size_t)(off + i)*ns + j)*2 + 1] = p->Kd_n[(size_t)i*ns + j];
    }
  fd_rows_gather(fd,A,fd_ntot(fd),2*ns);
  for(i = 0;i < nr;i++)
    for(j = 0;j < ns;j++){
      p->Kd_s[(size_t)i*ns + j] = A[((size_t)(off + i)*ns + j)*2];
      p->Kd_n[(size_t)i*ns + j] = A[((size_t)(off + i)*ns + j)*2 + 1];
    }
  free(A);
  L = p->L;
  PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&L,1,MPI_INT,MPI_MAX,PETSC_COMM_WORLD));
  p->L = L;
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* the marcher's gather hook: rows of the N x ncol array A from their owners */
static void fd_gather_rows(void *ctx, double *A, int ncol)
{
  struct fd_vars *fd;
  fd = (struct fd_vars *)ctx;
  fd_rows_gather(fd,A,fd->sys->N,ncol);
}

/* 2-D tables: every receiver-source pair of segments (Toeplitz for parallel straight runs, dense
   and compressed otherwise, the half-plane reflections added for in-plane faults below the surface),
   then the marcher's system */
static PetscErrorCode fd_build_tables(struct interact_ctx *par, struct fd_vars *fd)
{
  double tb0, tb[2], tbmin[2], tbmax[2];
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  PetscInt n = medium->nrflt, i, k, l, nm;
  double *cx,*cy,*tx,*ty,*hl,dx0 = -1.0,tn;
  char err[256];
  struct fd_segment *im;
  struct fd_segment *re;
  struct fd_pair *p;
  double dbytes;
  double dwin;
  double w1;
  double dmax;
  double dxmax;
  double hlen;
  struct fd_segment *g0;
  double ptol;
  PetscBool hash;
  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD,&fd->mpi_size));
  PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD,&fd->mpi_rank));
  PetscCall(PetscMalloc5(n,&cx,n,&cy,n,&tx,n,&ty,n,&hl));
  for(i = 0;i < n;i++){
    cx[i] = fault[i].x[INT_X]*fd->length_scale;
    cy[i] = fault[i].x[INT_Y]*fd->length_scale;
    tn = hypot(fault[i].t_strike[INT_X],fault[i].t_strike[INT_Y]);
    tx[i] = fault[i].t_strike[INT_X]/tn;
    ty[i] = fault[i].t_strike[INT_Y]/tn;
    hl[i] = fault[i].l*fd->length_scale;
  }
  fd->segs = fd_detect_segments((int)n,cx,cy,tx,ty,hl,1e-6,err);
  PetscCheck(fd->segs,PETSC_COMM_WORLD,PETSC_ERR_SUP,"rsf_fd_setup: segment detection failed: %s",err);
  /* curved faults (runs of fewer than 4 equal collinear elements joined end to start) become
     polyline segments with dense tables (fd_plan.md M7); not for the antiplane half plane, whose
     image sources need straight vertical segments */
  if(!fd->halfplane && !fd->no_poly){
    k = fd->segs->nseg;
    fd_seglist_merge_polylines(fd->segs,1e-2,4);   /* ends within 1 percent of an element: tangent elements of a curve leave small gaps */
    if(fd->segs->nseg != k)
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: %d straight runs joined into %d segments (polylines for curved faults)\n",k,(int)fd->segs->nseg));
    /* the elements of a polyline as given: a run of nearly aligned ones (within 1e-6 of an element length) was
       laid out along its first element, which loses the kinks between them and with these part of the normal stress */
    for(k = 0;k < fd->segs->nseg;k++){
      g0 = fd->segs->seg + k;
      if(!g0->pc)
        continue;
      for(l = 0;l < g0->n;l++){
        i = fd->segs->gidx[k][l];
        g0->pc[2*l] = cx[i];
        g0->pc[2*l + 1] = cy[i];
        g0->pt[2*l] = tx[i];
        g0->pt[2*l + 1] = ty[i];
        g0->pa[l] = hl[i];
      }
    }
  }
  PetscCall(PetscFree5(cx,cy,tx,ty,hl));
  /* element sizes: straight runs share one size (Toeplitz pairs); polyline elements may vary (25 percent)
     by up to 10 percent; the time step follows the smallest element */
  dxmax = 0.0;
  for(k = 0;k < fd->segs->nseg;k++){
    g0 = fd->segs->seg + k;
    for(l = 0;l < g0->n;l++){
      hlen = g0->pa ? 2.0*g0->pa[l] : g0->dx;
      if((dx0 < 0.0) || (hlen < dx0))
        dx0 = hlen;
      if(hlen > dxmax)
        dxmax = hlen;
    }
  }
  for(k = 0;k < fd->segs->nseg;k++)
    for(l = 0;l < fd->segs->nseg;l++)
      if(!fd->segs->seg[k].pa && !fd->segs->seg[l].pa)
        PetscCheck(fabs(fd->segs->seg[k].dx - fd->segs->seg[l].dx) < 1e-9*dx0,PETSC_COMM_WORLD,PETSC_ERR_SUP,
            "rsf_fd_setup: straight runs with different element sizes (%g vs %g): one common size required in this version",
            fd->segs->seg[k].dx,fd->segs->seg[l].dx);
  PetscCheck(dxmax <= 1.25*dx0,PETSC_COMM_WORLD,PETSC_ERR_SUP,"rsf_fd_setup: element sizes from %g to %g m: at most 25 percent apart in this version (the second-order marching needs beta dt / h of 0.4 to 2)",dx0,dxmax);
  fd->dt_min = fd->cfl*dx0/fd->beta;
  /* sources: the real segments, plus for the antiplane half plane the image of
     each (vertical) segment in the free surface y = 0, same tangent, reversed
     element order (image element i is the mirror of real element n-1-i) */
  fd->nsrc = fd->segs->nseg*(fd->halfplane ? 2 : 1);
  PetscCall(PetscMalloc3(fd->nsrc,&fd->srcseg,fd->nsrc,&fd->src_of,fd->nsrc,&fd->src_rev));
  for(k = 0;k < fd->segs->nseg;k++){
    fd->srcseg[k] = fd->segs->seg[k];
    fd->src_of[k] = (int)k;
    fd->src_rev[k] = 0;
    if(fd->halfplane){
      im = fd->srcseg + fd->segs->nseg + k;
      re = fd->segs->seg + k;
      /* image: the mirrored segment in reversed element order, tangent (-s_x, s_y), so that a
         vertical segment keeps its tangent (as before); a dipping segment's image is not
         parallel to it and gets a dense table (fd_plan.md N1) */
      *im = *re;
      im->s[0] = -re->s[0];
      im->s[1] = re->s[1];
      im->X0[0] = re->X0[0] + (re->n - 1)*re->dx*re->s[0];
      im->X0[1] = -(re->X0[1] + (re->n - 1)*re->dx*re->s[1]);
      fd->src_of[fd->segs->nseg + k] = (int)k;
      fd->src_rev[fd->segs->nseg + k] = 1;
    }
  }
  /* the sum of the lags beyond a window (-fd_tail) comes from the large-time series, good from about 10 S times over the distance of the two
     elements on: a cap below that puts a wrong sum on the last lag */
  if((fd->lmax > 0) && (fd->mode2d == FD_MODE_INPLANE) && fd_opt.tail){
    dmax = 0.0;
    for(i = 0;i < n;i++)
      for(k = 0;k < n;k++){
        w1 = fd->length_scale*(hypot(fault[i].x[INT_X] - fault[k].x[INT_X],fd->hpdwn ? (fabs(fault[i].x[INT_Y]) + fabs(fault[k].x[INT_Y])) : (fault[i].x[INT_Y] - fault[k].x[INT_Y])) + fault[k].l);
        if(w1 > dmax)
          dmax = w1;
      }
    PetscCheck((double)fd->lmax >= 10.0*dmax/(fd->beta*fd->dt_min) + 3.0,PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,
	       "-fd_lmax %ld is too short for -fd_tail 1 (at least %ld lags for faults of this extent); leave it out, or drop the tails with -fd_tail 0",
	       (long)fd->lmax,(long)ceil(10.0*dmax/(fd->beta*fd->dt_min)) + 3);
  }
  /* one padded FFT length for all pairs: smallest power of two >= 2 nmax - 1 */
  nm = 0;
  for(k = 0;k < fd->segs->nseg;k++)
    if(fd->segs->seg[k].n > nm)
      nm = fd->segs->seg[k].n;
  fd->M = fd_fft_size_for(2*nm - 1);
  PetscCall(PetscCalloc1((size_t)fd->nsrc*fd->segs->nseg,&fd->pairs));
  fd->nbytes = 0;
  fd->L = 0;
  fd_tables_set_compress(fd->ctol);          /* dense tables of non-parallel pairs (fd_plan.md D2) */
  fd_tables_set_compress_explicit(1);           /* only the current-step lag stays explicit */
  dbytes = 0.0;
  dwin = 0.0;
  tb[0] = 0.0;
  for(k = 0;k < fd->nsrc;k++)			/* source */
    for(l = 0;l < fd->segs->nseg;l++){		/* receiver */
      ptol = fd->tol;
      if(fd->srcseg[k].pc || fd->segs->seg[l].pc || !fd_segments_parallel(fd->srcseg + k,fd->segs->seg + l))
        ptol = fd->tol_dense;
      if((fd->mpi_size > 1) && !fd->mpi_allrows)   /* MPI: this rank's receiver rows of segment l (-fd_mpi_allrows: all, for checks) */
        fd_tables_set_rows(fd_seg_off(fd,l),fd->mpi_rank,fd->mpi_size);
      tb0 = MPI_Wtime();
      p = fd_pair_build(fd->srcseg + k,fd->segs->seg + l,fd->mode2d,fd->dt_min,fd->et,
          fd->alpha,fd->beta,fd->rho,ptol,(int)fd->lmax,fd->lmax > 0,fd->M,err);
      tb[0] += MPI_Wtime() - tb0;                 /* this rank's own build time (no waiting) */
      PetscCheck(p,PETSC_COMM_WORLD,PETSC_ERR_SUP,"rsf_fd_setup: table for pair (%ld,%ld) failed: %s",(long)k,(long)l,err);
      if((fd->mpi_size > 1) && p->dense && p->compressed)
        PetscCall(fd_pair_share(fd,p,l));
      fd->pairs[k*fd->segs->nseg + l] = p;
      fd->nbytes += (double)p->L*p->M*16.0*(p->has_normal ? 2 : 1);
      if(p->dense){
        dbytes += fd_pair_dense_bytes(p,&w1);
        dwin += w1;
      }
      if(p->L > fd->L)
        fd->L = p->L;
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: pair (%s%ld -> %ld): %d x %d elements, window %d lags (%.2f s)%s\n",
          k >= fd->segs->nseg ? "image " : "",(long)fd->src_of[k],(long)l,p->src->n,p->rcv->n,p->L,(double)(p->L*fd->dt_min),
          p->dense ? ", dense (not parallel)" : ""));
    }
  if(dwin > 0.0)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: dense pairs: lag data %.1f MB, full windows %.1f MB (compression tolerance %g of the envelope%s)\n",
        dbytes/1e6,dwin/1e6,(double)fd->ctol,fd->ctol > 0.0 ? "" : ", off"));
  if(fd->mpi_size > 1){
    /* the load balance of the row split: each rank's table time and lag data (rank 0 above) */
    tb[1] = dbytes;
    PetscCallMPI(MPI_Allreduce(tb,tbmin,2,MPI_DOUBLE,MPI_MIN,PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(tb,tbmax,2,MPI_DOUBLE,MPI_MAX,PETSC_COMM_WORLD));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: tables over %d ranks: build %.1f to %.1f s, lag data %.1f to %.1f MB per rank\n",
        fd->mpi_size,tbmin[0],tbmax[0],tbmin[1]/1e6,tbmax[1]/1e6));
  }
  fd_tables_set_rows(0,0,0);
#ifdef _OPENMP
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: dense tables and their history products on %d OpenMP threads (OMP_NUM_THREADS)\n",omp_get_max_threads()));
#else
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: built without OpenMP: dense tables and history products on one thread\n"));
#endif
  hash = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-fd_table_hash",&hash,NULL));
  if(hash)
    PetscCall(fd_table_hash(fd));
  fd->sys = fd_sys_create(fd->segs,fd->pairs,(int)fd->nsrc,fd->src_of,fd->src_rev,fd->mode2d,fd->dt_min,fd->alpha,fd->beta,fd->rho,+1);
  PetscCheck(fd->sys,PETSC_COMM_WORLD,PETSC_ERR_MEM,"rsf_fd_setup: marcher system not created (memory, or see the message above)");
#ifdef _OPENMP
  if(fd->mpi_size > 1 && (long)fd->sys->nthr*fd->mpi_size > omp_get_num_procs())   /* MPI without OMP_NUM_THREADS set */
    fd->sys->nthr = 1;
#endif
  if(fd->mpi_size > 1){
    fd->sys->gather = fd_gather_rows;
    fd->sys->gather_ctx = (void *)fd;
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: 2-D dense tables split by receiver rows over %d ranks\n",fd->mpi_size));
  }
  if(fd->coarse && (fd->kmax >= 2)){
    PetscCheck(fd_sys_set_coarse(fd->sys,(int)fd->kmax) == 0,PETSC_COMM_WORLD,PETSC_ERR_LIB,"rsf_fd_setup: coarse history setup failed");
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: coarse history for aligned steps of %d substeps\n",(int)fd->kmax));
  }
  if(fd->conv){
    PetscCheck(fd->conv == 2,PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"-fd_conv must be 0 (direct) or 2 (hybrid); the partitioned-only mode 1 was removed");
    PetscCheck(fd_sys_set_conv(fd->sys,(int)fd->conv_block,(int)fd->kmax) == 0,PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,
        "rsf_fd_setup: -fd_conv_block must be a power of two (or 0 for automatic)");
    if(fd->sys->conv)
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: %s convolution: blocks of %d lags, lags 1..%d direct, FFT length %d\n",
          fd->sys->conv == 2 ? "hybrid partitioned" : "partitioned",fd->sys->B,fd->sys->D,fd->sys->F));
    else
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: window (%d lags) too short for the partitioned convolution, direct sum used\n",fd->sys->L));
  }
  fd->nbytes = fd_sys_bytes(fd->sys);
  /* element map: segment order <-> global */
  PetscCall(PetscMalloc1(fd->sys->N,&fd->g_of_s));          /* surface unknowns: -1 */
  for(k = 0;k < fd->segs->nseg;k++)
    for(l = 0;l < fd->segs->seg[k].n;l++)
      fd->g_of_s[fd->sys->off[k] + l] = fd->segs->gidx[k][l];
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
   compare the static limit of the tables with the assembled operators.
   rsf_solve assembles Is in SI with the stress-from-slip sign (positive
   slip reduces the shear traction on the slipping patch, negative
   diagonal), so Is must equal +Ks of the tables; In is compared with +Kn (in-plane only). Near-
   diagonal entries of the same segment are skipped, as in the VE gate.
   A pure sign error gives a relative deviation of 2.
*/
static PetscErrorCode fd_gate_one(struct fd_vars *fd, Mat A, const double *K, PetscInt nrflt, double *dev2, double *nrm2, double *devp, int *kp, int *lp)
{
  PetscInt gi, c, ncols, si, sj, rlo, rhi;
  const PetscInt *cols;
  const PetscScalar *vals;
  double *row, dev = 0.0, nrm = 0.0, dv, *pw;
  int N = fd->sys->N, *s_of_g, *seg_of_s, k, i, ns = fd->segs->nseg;
  PetscFunctionBeginUser;
  PetscCall(PetscCalloc1(nrflt,&row));
  PetscCall(PetscMalloc1(nrflt,&s_of_g));
  PetscCall(PetscCalloc1(N,&seg_of_s));
  PetscCall(PetscCalloc1((size_t)2*ns*ns,&pw));	/* squared deviation and norm, receiver x source segment */
  for(k = 0;k < fd->segs->nseg;k++)
    for(i = 0;i < fd->segs->seg[k].n;i++){
      seg_of_s[fd->sys->off[k] + i] = k;
      if(fd->segs->gidx[k][i] >= 0)              /* surface elements have none */
        s_of_g[fd->segs->gidx[k][i]] = fd->sys->off[k] + i;
    }
  PetscCall(MatGetOwnershipRange(A,&rlo,&rhi));
  for(gi = rlo;gi < rhi;gi++){                    /* MPI: own rows of A, sums reduced below */
    for(c = 0;c < nrflt;c++)
      row[c] = 0.0;
    PetscCall(MatGetRow(A,gi,&ncols,&cols,&vals));
    for(c = 0;c < ncols;c++)
      row[cols[c]] = PetscRealPart(vals[c]);
    PetscCall(MatRestoreRow(A,gi,&ncols,&cols,&vals));
    si = s_of_g[gi];
    for(c = 0;c < nrflt;c++){
      sj = s_of_g[c];
      /* skip near-diagonal self terms within one segment */
      if(labs((long)si - (long)sj) <= 1){
        for(k = 0;k < fd->segs->nseg;k++)
          if((si >= fd->sys->off[k]) && (si < fd->sys->off[k+1]) && (sj >= fd->sys->off[k]) && (sj < fd->sys->off[k+1]))
            break;
        if(k < fd->segs->nseg)
          continue;
      }
      dv = row[c] - K[(size_t)si*N + sj];
      dev += dv*dv;
      nrm += row[c]*row[c];
      i = seg_of_s[si]*ns + seg_of_s[sj];
      pw[2*i] += dv*dv;
      pw[2*i+1] += row[c]*row[c];
    }
  }
  PetscCall(PetscFree(row));
  PetscCall(PetscFree(s_of_g));
  PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&dev,1,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
  PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&nrm,1,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
  *dev2 = dev;
  *nrm2 = nrm;
  /* the worst pair of segments against its own norm: distant pairs hardly enter the sums above. Pairs below 1e-8 of all in norm are left out */
  PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,pw,2*ns*ns,MPI_DOUBLE,MPI_SUM,PETSC_COMM_WORLD));
  *devp = 0.0;
  *kp = *lp = 0;
  for(i = 0;i < ns*ns;i++)
    if((pw[2*i+1] > 1e-16*nrm) && (sqrt(pw[2*i]/pw[2*i+1]) > *devp)){
      *devp = sqrt(pw[2*i]/pw[2*i+1]);
      *kp = i/ns;
      *lp = i%ns;
    }
  PetscCall(PetscFree(pw));
  PetscCall(PetscFree(seg_of_s));
  PetscFunctionReturn(PETSC_SUCCESS);
}


/* 2-D static gate: the relative Frobenius deviation of the tables' static operator Ks from
   interact's Is (and Kn from In with normal coupling); a warning above -fd_gate_tol, an error above
   five times it */
static PetscErrorCode fd_gate_static(struct interact_ctx *par, struct fd_vars *fd)
{
  struct med *medium = par->medium;
  struct rsf_vars *rsf = medium->rsf;
  double d2, n2, dev, devn = -1.0, dn2, nn2, devp;
  int kp, lp;
  const double *Ks;
  const double *Kn;
  PetscFunctionBeginUser;
  Ks = fd->sys->Ks;
  Kn = fd->sys->Kn;
  PetscCall(fd_gate_one(fd,medium->Is,Ks,medium->nrflt,&d2,&n2,&devp,&kp,&lp));
  dev = sqrt(d2/(n2 + 1e-300));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: static gate: rel dev of Ks(tables) from Is %.3e (tol %g)\n",dev,(double)fd->gate_tol));
  if((fd->segs->nseg > 1) && (devp > fd->gate_tol))
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: WARNING: static gate: segment %d to %d alone deviates %.3e in shear stress (2: wrong sign)\n",lp,kp,devp));
  if((fd->mode2d == FD_MODE_INPLANE) && rsf->calc_sigma_dot){
    /* In is assembled compression positive for interact's positive (left-lateral) slip,
       which equals +Kn of the tables (tension positive for the prototype's right-lateral
       positive slip); a numerically zero In (single planar segment) is judged against
       the shear norm */
    PetscCall(fd_gate_one(fd,medium->In,Kn,medium->nrflt,&dn2,&nn2,&devp,&kp,&lp));
    devn = sqrt(dn2/fmax(nn2,1e-16*n2));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: static gate: rel dev of Kn(tables) from In %.3e (normal norm / shear norm %.2e)\n",devn,sqrt(nn2/(n2 + 1e-300))));
    if((fd->segs->nseg > 1) && (devp > fd->gate_tol) && (nn2 > 1e-12*n2))
      PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: WARNING: static gate: segment %d to %d alone deviates %.3e in normal stress (2: wrong sign)\n",lp,kp,devp));
  }
  PetscCheck(dev <= 5.0*fd->gate_tol,PETSC_COMM_WORLD,PETSC_ERR_USER,
      "rsf_fd_setup: static limit of the dynamic tables deviates %.3e from the assembled Is: convention mismatch (a sign flip gives 2)",dev);
  PetscCheck(devn <= 5.0*fd->gate_tol,PETSC_COMM_WORLD,PETSC_ERR_USER,
      "rsf_fd_setup: normal static limit deviates %.3e from the assembled In (a sign flip gives 2)",devn);
  if((dev > fd->gate_tol) || (devn > fd->gate_tol))
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: WARNING: static gate deviation exceeds %g\n",(double)fd->gate_tol));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* one 2-D dynamic phase: friction parameters, peak slip rates, and the test for its end */
struct fd_phase{
  struct fd_rsf fr;		/* friction per element, in the order of the segments */
  double dcmin;			/* smallest dc [m], limits the time step */
  double *vpk,*tpk;		/* peak slip rate of each element [m/s] and its time [s] */
  double *vref;			/* slip rates at the start of the quiet time (-fd_back_eps) */
  double below;			/* how long the fault has been quiet [s] */
  double vmax,vpeak;		/* largest slip rate of the step, of the phase [m/s] */
  int nsteps;
};

/* friction and the state at the switch time t from the solution x of the QD integrator (all patches) */
static void fd_phase_start_state(struct interact_ctx *par, struct fd_vars *fd, const PetscScalar *x, struct fd_phase *ph, struct fd_state *st)
{
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = par->medium->rsf;
  struct fd_sys *sy = fd->sys;
  int i, g;
  ph->fr.N = sy->N;
  ph->fr.v0 = rsf->v0;
  ph->fr.f0 = rsf->f0;
  ph->fr.tol = 1e-10;
  ph->fr.max_iter = 50;
  ph->fr.state_law = (rsf->state_law == RSF_SLIP_LAW) ? FD_RSF_SLIP : FD_RSF_AGING;
  ph->fr.vmin_state = rsf->vmin_state;
  st->normal_coupling = (fd->mode2d == FD_MODE_INPLANE) && rsf->calc_sigma_dot;
  st->sigma_floor = st->normal_coupling ? rsf->sigma_floor : 0.0;
  st->nl = (int)fd->nl;
  st->t = 0.0;			/* marcher time is relative to the switch (loading = taudot * (t - t_switch)) */
  ph->dcmin = 1e30;
  ph->vmax = 0.0;
  for(i = 0;i < sy->N;i++){
    g = fd->g_of_s[i];
    ph->fr.a[i] = fault[g].mu_sa;
    ph->fr.b[i] = fault[g].mu_db;
    ph->fr.dc[i] = rsf->dc_vec ? rsf->dc_vec[g] : rsf->dc;
    if(ph->fr.dc[i] < ph->dcmin)
      ph->dcmin = ph->fr.dc[i];
    st->psi[i] = x[4*g] + rsf->f0;		/* psi and tau with f0 in the dynamic phase */
    st->sigma0[i] = x[4*g+2];
    st->V[i] = rsf_patch_velocity(x + 4*g,fault[g].mu_sa,par->medium);
    st->tau0[i] = rsf_patch_shear_stress(x + 4*g,rsf) + sy->eta*st->V[i];	/* elastic stress at the switch */
    st->taudot[i] = fault[g].sinc[0];
    st->Hn_dot[i] = rsf->calc_sigma_dot ? fault[g].sinc[1] : 0.0;
    st->sigma[i] = st->sigma0[i];
    st->tau[i] = rsf_patch_shear_stress(x + 4*g,rsf);
    if(fabs(st->V[i]) > ph->vmax)
      ph->vmax = fabs(st->V[i]);
  }
}

/* history of the marcher before the switch, on its fine time grid, from the record of the accepted QD steps */
static void fd_phase_seed_history(struct fd_vars *fd, PetscReal t, double *work)
{
  struct fd_sys *sy = fd->sys;
  int l;
  fd_sys_reset_history(sy);
  for(l = sy->L;l >= 1;l--){
    /* second order: a slice is the rate at the middle of its lag (fd_sys_push_lin), first order: at its end */
    fd_record_interp(fd,t - (l - ((fd->nl)?(0.5):(0.0)))*sy->dt,sy->N,work);
    fd_sys_push(sy,work);
  }
}

/* rupture-front times and peak slip rates by patch, for the event catalog (fd->ph_*, NULL if not asked for); first: at the switch */
static void fd_phase_track_front(struct fd_vars *fd, const struct fd_state *st, PetscReal tnow, int first)
{
  int i, g;
  if(!fd->ph_vpk)
    return;
  for(i = 0;i < fd->sys->N;i++){
    g = fd->g_of_s[i];
    if(first){
      fd->ph_vpk[g] = 0.0;
      fd->ph_t0[g] = fd->ph_t1[g] = -1.0;
    }
    if(fabs(st->V[i]) > fd->ph_vpk[g])
      fd->ph_vpk[g] = fabs(st->V[i]);
    if(fabs(st->V[i]) >= fd->ph_vth){
      if(fd->ph_t0[g] < 0.0)
	fd->ph_t0[g] = tnow;
      fd->ph_t1[g] = tnow;
    }
  }
}

/* number of substeps of the next step: the largest power of two up to kmax with a step below xi dc/V; with the coarse
   history a step has to start at a multiple of its length */
static int fd_phase_substeps(struct fd_vars *fd, double dcmin, double vmax)
{
  struct fd_sys *sy = fd->sys;
  double kd = fd->xi*dcmin/(vmax*sy->dt);
  int k = 1;
  while((2*k <= fd->kmax) && (2*k <= kd) && (!sy->Kc || (sy->hk[0] % (2*k) == 0)))
    k *= 2;
  return k;
}

/* largest slip rates after a step. A runaway (2026-12-19: BP3 at 90 degrees and 50 m reached 1e21 m/s and went on at the
   smallest time step, writing GB of station data) or a non-finite slip rate ends the run */
static PetscErrorCode fd_phase_peaks(struct fd_vars *fd, const struct fd_state *st, struct fd_phase *ph)
{
  int i, N = fd->sys->N;
  PetscFunctionBeginUser;
  ph->vmax = 0.0;
  for(i = 0;i < N;i++){
    PetscCheck(isfinite(st->V[i]) && (fabs(st->V[i]) < fd->vmax_abort),PETSC_COMM_WORLD,PETSC_ERR_NOT_CONVERGED,
               "rsf_fd: phase %ld at phase time %g s: slip rate %g m/s at element %d is non-finite or above -fd_vmax_abort %g m/s (numerical instability)",
               (long)fd->nphase + 1,(double)st->t,(double)st->V[i],i,(double)fd->vmax_abort);
    if(fabs(st->V[i]) > ph->vmax)
      ph->vmax = fabs(st->V[i]);
    if(fabs(st->V[i]) > ph->vpk[i]){
      ph->vpk[i] = fabs(st->V[i]);
      ph->tpk[i] = st->t;
    }
  }
  if(ph->vmax > ph->vpeak)
    ph->vpeak = ph->vmax;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* can QD take over after this step of length dt? Either the fault has been slower than -fd_vback for one window, or, with
   -fd_back_eps, no slip rate has changed by more than that fraction over one window and all are below back_vmax: the memory
   of a slip rate that is constant over a window equals the radiation damping of QD */
static int fd_phase_is_over(struct fd_vars *fd, const struct fd_state *st, struct fd_phase *ph, double dt)
{
  struct fd_sys *sy = fd->sys;
  int i, quiet;
  if(fd->back_eps > 0.0){
    quiet = (ph->vmax < fd->back_vmax);
    if(quiet && (ph->below > 0.0))
      for(i = 0;i < sy->N;i++)
        if(fabs(st->V[i] - ph->vref[i]) > fd->back_eps*(fabs(ph->vref[i]) + fd->vback)){
          quiet = 0;
          break;
        }
    if(!quiet || (ph->below == 0.0)){
      memcpy(ph->vref,st->V,sizeof(double)*sy->N);
      ph->below = quiet ? 1e-30 : 0.0;
    }else
      ph->below += dt;
  }else
    ph->below = (ph->vmax < fd->vback) ? (ph->below + dt) : 0.0;
  return (ph->below >= sy->L*sy->dt);
}

/* fd_phase_<n>_slip.dat: index, patch, slip, slip rate and psi at the end, peak slip rate and its time (rank 0) */
static PetscErrorCode fd_phase_write_slip(struct fd_vars *fd, const struct fd_state *st, const struct fd_phase *ph)
{
  char fn[128];
  FILE *fp;
  int i;
  PetscFunctionBeginUser;
  if(fd->mpi_rank != 0)
    PetscFunctionReturn(PETSC_SUCCESS);
  snprintf(fn,sizeof(fn),"fd_phase_%ld_slip.dat",(long)fd->nphase + 1);
  fp = fopen(fn,"w");
  PetscCheck(fp,PETSC_COMM_SELF,PETSC_ERR_FILE_OPEN,"rsf_fd: cannot write %s",fn);
  for(i = 0;i < fd->sys->N;i++)
    fprintf(fp,"%d %ld %.10e %.6e %.6e %.6e %.8e\n",i,(long)fd->g_of_s[i],st->delta[i],st->V[i],st->psi[i],ph->vpk[i],ph->tpk[i]);
  fclose(fp);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* what happened in the phase, to the log */
static PetscErrorCode fd_phase_report(struct fd_vars *fd, struct rsf_vars *rsf, const struct fd_state *st, const struct fd_phase *ph,
				      PetscReal t, double slipsum, double wall)
{
  struct fd_sys *sy = fd->sys;
  long n = (long)fd->nphase + 1;
  int i, band = 0;
  PetscFunctionBeginUser;
  for(i = 0;i < sy->nops;i++)
    if(sy->ops[i].bw > band)
      band = sy->ops[i].bw;
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,
      "rsf_fd: phase %ld: t %.8f yr, %d steps over %.1f s, peak slip rate %.3f m/s, mean slip %.4f m, max band %d, wall %.1f s\n",
      n,(double)(t/SEC_PER_YEAR),ph->nsteps,(double)st->t,ph->vpeak,slipsum/sy->N,band,wall));
  if(st->normal_coupling)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd: friction solves of phase %ld: %.2f per step for the normal stress, largest relative mismatch left %.1e\n",
        n,ph->nsteps ? (double)st->nsigit/ph->nsteps : 0.0,st->sigres));
  if(st->nfallback > 0)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd: WARNING: phase %ld: %ld corrector friction solves needed the elementwise iteration\n",n,st->nfallback));
  if(st->nfloor_max > 0){
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd: WARNING: phase %ld: normal stress at the floor (-sigma_floor %g MPa) on up to %d elements, %d at the end; held up by at most %.3g MPa, %.3g at the end\n",
        n,(double)(rsf->sigma_floor/1e6),st->nfloor_max,st->nfloor,st->floor_def/1e6,st->floor_def_end/1e6));
    if(st->nfloor_max > rsf->nfloor_fd)
      rsf->nfloor_fd = st->nfloor_max;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* -fd_debug: at the switch, the elastic stress tau0 against strength plus damping */
static void fd_phase_debug_switch(struct fd_vars *fd, const struct fd_state *st, struct fd_phase *ph, PetscReal t)
{
  struct fd_sys *sy = fd->sys;
  double r, rmax = 0.0, vm = 0.0;
  int i, im = 0;
  for(i = 0;i < sy->N;i++){
    r = st->tau0[i] - sy->eta*st->V[i] - fd_rsf_tau(&ph->fr,i,st->V[i],st->psi[i],st->sigma0[i]);
    if(fabs(r) > rmax)
      rmax = fabs(r);
    if(fabs(st->V[i]) > vm){
      vm = fabs(st->V[i]);
      im = i;
    }
  }
  fprintf(stderr,"FD_DEBUG: switch at t %.6f yr: vmax %.3e at s-index %d (z %.0f m), max |tau0 - eta V - tau_f| %.3e Pa, eta %.3e, L %d, nsrc %d, N %d\n",
      t/SEC_PER_YEAR,vm,im,-(double)(fd->segs->seg[0].X0[1] + im*fd->segs->seg[0].dx*fd->segs->seg[0].s[1]),rmax,sy->eta,sy->L,sy->nsrc,sy->N);
}
/* -fd_debug: the first steps */
static void fd_phase_debug_step(const struct fd_sys *sy, const struct fd_state *st, const struct fd_phase *ph, int k)
{
  double hs = 0.0;
  int i, im = 0, N = sy->N;
  for(i = 0;i < N;i++){
    if(st->V[i] == ph->vmax)
      im = i;
    if(fabs(st->hs[i]) > hs)
      hs = fabs(st->hs[i]);
  }
  fprintf(stderr,"FD_DEBUG: step %d k %d: vmax %.3e at s-index %d, V[0] %.2e V[N/2] %.2e V[N-1] %.2e, max|hist| %.3e, tau at im %.4e, H at im %.4e\n",
      ph->nsteps,k,ph->vmax,im,st->V[0],st->V[N/2],st->V[N-1],hs,st->tau[im],st->H[im]);
}

/* a dynamic phase of 2-D faults from the solution X of the QD integrator at the switch time t: march (fd_march.c) until the
   fault is slow again, then put stress, state and slip back into X; the phase ends at t_end */
static PetscErrorCode fd_run_phase(TS ts, struct interact_ctx *par, struct fd_vars *fd, PetscReal t, Vec X, PetscReal *t_end)
{
  struct rsf_vars *rsf = par->medium->rsf;
  struct fd_sys *sy = fd->sys;
  struct fd_state *st = fd_state_create(sy->N);
  struct fd_phase ph;
  PetscScalar *x;
  double *work, slipsum = 0.0, t_wall0, t_wall1;
  int N = sy->N, a, g, i, k;
  PetscFunctionBeginUser;
  PetscCall(PetscTime(&t_wall0));
  PetscCall(PetscMalloc3(N,&ph.fr.a,N,&ph.fr.b,N,&ph.fr.dc));
  PetscCall(PetscMalloc2(N,&work,N,&ph.vref));
  PetscCall(PetscCalloc2(N,&ph.vpk,N,&ph.tpk));
  ph.nsteps = 0;
  ph.below = ph.vpeak = 0.0;
  PetscCall(fd_full_get(X,&fd->scX,&fd->Xall,&x));   /* the whole state on every rank (MPI) */
  fd_phase_start_state(par,fd,x,&ph,st);
  fd_phase_seed_history(fd,t,work);
  fd_phase_track_front(fd,st,t,1);
  if(fd->debug)
    fd_phase_debug_switch(fd,st,&ph,t);
  PetscCall(fd_stations_open(fd,N));
  PetscCall(fd_snapshot_open(fd));
  fd_snapshot_write(fd,st,ph.vmax);
  do{
    k = fd_phase_substeps(fd,ph.dcmin,ph.vmax);
    if(fd_step_rsf(sy,st,&ph.fr,k) != 0)
      SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_LIB,"rsf_fd: marcher step failed");
    ph.nsteps++;
    PetscCall(fd_phase_peaks(fd,st,&ph));
    fd_phase_track_front(fd,st,t + st->t,0);
    if(fd->dump_mode > 0.0)
      fd_dump_mode(fd,sy,st,k);
    if(fd->debug && (ph.nsteps <= 3))
      fd_phase_debug_step(sy,st,&ph,k);
    for(a = 0;a < fd->nstat;a++)
      if(fd->sstat[a] >= 0 && fd->fstat[a])
        fprintf(fd->fstat[a],"%.10e %.10e %.10e %.10e %.4e %d\n",st->t,st->delta[fd->sstat[a]],st->V[fd->sstat[a]],st->tau[fd->sstat[a]],ph.vmax,k);
    fd_snapshot_write(fd,st,ph.vmax);
    if(ph.nsteps > fd->max_steps)
      SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_CONV_FAILED,"rsf_fd: dynamic phase exceeded -fd_max_steps = %ld steps (t - t_switch = %g s, max V %g)",(long)fd->max_steps,(double)st->t,ph.vmax);
  }while(!fd_phase_is_over(fd,st,&ph,k*sy->dt));
  fd_stations_close(fd);
  PetscCall(fd_snapshot_close(fd));
  PetscCall(fd_phase_write_slip(fd,st,&ph));
  /* hand back: psi, tau (= strength at the final slip rate = elastic stress at the end of the last step), sigma, slip */
  for(i = 0;i < N;i++){
    g = fd->g_of_s[i];
    x[4*g] = st->psi[i] - rsf->f0;
    x[4*g+1] = st->tau[i] - rsf->f0*st->sigma[i];
    x[4*g+2] = st->sigma[i];
    x[4*g+3] += st->delta[i];
    slipsum += st->delta[i];
  }
  PetscCall(fd_full_put(X,&fd->scX,&fd->Xall,&x,1));
  *t_end = t + st->t;
  PetscCall(PetscTime(&t_wall1));
  if(fd_opt.profile)
    PetscCall(fd_profile_report(fd));
  PetscCall(fd_phase_report(fd,rsf,st,&ph,t,slipsum,t_wall1 - t_wall0));
  PetscCall(PetscFree3(ph.fr.a,ph.fr.b,ph.fr.dc));
  PetscCall(PetscFree2(work,ph.vref));
  PetscCall(PetscFree2(ph.vpk,ph.tpk));
  fd_state_free(st);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
  accepted-step monitor: records (t, slip rate) for the history seeding.
  rsf->vel holds the slip rates of the last RHS evaluation, close enough
  to the accepted state for this purpose. The switch itself is a TS event
  (slot uc->fd_event_index in rsf_event_function) whose post-event
  callback rsf_fd_postevent runs the phase: PETSc locks the solution during
  monitors and its event machinery must be reinitialised after a
  discontinuous change, both of which the event route handles.
*/
/* add the slip rates of the state X at time t to the record that seeds the histories (2-D). They are computed from X: rsf->vel holds those of the last
   right-hand side, which after a step rolled back by the event search belong to the rejected step, and the record then had a wrong last entry
   (2026-12-23). Entries at or after t are dropped first, so the times increase; the largest slip rate goes to vm */
static PetscErrorCode fd_record_add(struct interact_ctx *par, struct fd_vars *fd, PetscReal t, Vec X, double *vm)
{
  struct flt *fault = par->fault;
  PetscScalar *x;
  double *r;
  int i, g, N = fd->sys->N;
  PetscFunctionBeginUser;
  while((fd->nrec_used > 0) && (fd->rec_t[(fd->irec - 1 + fd->nrec) % fd->nrec] >= t)){
    fd->irec = (fd->irec - 1 + fd->nrec) % fd->nrec;
    fd->nrec_used--;
  }
  PetscCall(fd_full_get_read(X,&fd->scX,&fd->Xall,&x));
  fd->rec_t[fd->irec] = t;
  r = fd->rec_v + (size_t)fd->irec*N;
  *vm = 0.0;
  for(i = 0;i < N;i++){
    g = fd->g_of_s[i];
    r[i] = (g >= 0) ? rsf_patch_velocity(x + 4*g,fault[g].mu_sa,par->medium) : 0.0;
    if(fabs(r[i]) > *vm)
      *vm = fabs(r[i]);
  }
  PetscCall(fd_full_put_read(X,&fd->scX,&fd->Xall,&x));
  fd->irec = (fd->irec + 1) % fd->nrec;
  if(fd->nrec_used < fd->nrec)
    fd->nrec_used++;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* number of slip rates in one entry of the record of accepted steps (fd->rec_v) */
int rsf_fd_record_width(struct fd_vars *fd)
{
  if(!fd->dim3)
    return fd->sys->N;
  return (fd->pair3 || fd->multi3)?(fd->n3tot):(fd->f3->N);
}

/* TS monitor: adds the slip rates of every accepted quasi-dynamic step to the record from which a dynamic phase takes its history,
   and ends the re-entry hysteresis once the fault is slower than vback */
PetscErrorCode rsf_fd_monitor(TS ts, PetscInt step, PetscReal time, Vec X, void *ctx)
{
  struct interact_ctx *par = (struct interact_ctx *)ctx;
  struct rsf_vars *rsf = par->medium->rsf;
  struct fd_vars *fd = rsf->fd;
  PetscScalar *v;
  PetscInt i;
  int N;
  double vm;
  PetscFunctionBeginUser;
  if(!fd)
    PetscFunctionReturn(PETSC_SUCCESS);
  if(!fd->dim3){
    PetscCall(fd_record_add(par,fd,time,X,&vm));
    if((fd->vsw_eff > fd->vsw) && (vm < fd->vback))
      fd->vsw_eff = fd->vsw;   /* end of the re-entry hysteresis: afterslip below vback */
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  if((step == 0) && (fd->nrec_used > 0))
    PetscFunctionReturn(PETSC_SUCCESS);	/* restart: the record from the checkpoint holds this step, and rsf->vel is not set yet */
  PetscCall(fd_full_get_read(rsf->vel,&fd->scV,&fd->Vall,&v));
  fd->rec_t[fd->irec] = time;
  {
    N = rsf_fd_record_width(fd);
    vm = 0.0;
    for(i = 0;i < N;i++){
      fd->rec_v[(size_t)fd->irec*N + i] = (fd->g_of_s[i] >= 0) ? PetscRealPart(v[fd->g_of_s[i]]) : 0.0;
      if(fabs(fd->rec_v[(size_t)fd->irec*N + i]) > vm)
        vm = fabs(fd->rec_v[(size_t)fd->irec*N + i]);
    }
    if((fd->vsw_eff > fd->vsw) && (vm < fd->vback))
      fd->vsw_eff = fd->vsw;   /* end of the re-entry hysteresis: afterslip below vback */
  }
  PetscCall(fd_full_put_read(rsf->vel,&fd->scV,&fd->Vall,&v));
  fd->irec = (fd->irec + 1) % fd->nrec;
  if(fd->nrec_used < fd->nrec)
    fd->nrec_used++;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* post-event callback for the switch event: dynamic phase from (t, X),
   solution replaced in place, TS clock advanced to the end of the phase */
PetscErrorCode rsf_fd_postevent(TS ts, struct interact_ctx *par, PetscReal t, Vec X)
{
  struct rsf_vars *rsf = par->medium->rsf;
  struct fd_vars *fd = rsf->fd;
  PetscReal t_end = t;
  double vsw_max;
  PetscFunctionBeginUser;
  if(!fd)
    PetscFunctionReturn(PETSC_SUCCESS);
  fd->nflag++;
  if(fd->debug_reentry)
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_postevent: t %.9f yr, switching threshold %g\n",(double)(t/SEC_PER_YEAR),(double)fd->vsw_eff));
  if(fd->mode == 1){
    if(fd->dim3)
      PetscCall(fd3d_run_phase(ts,par,fd,t,X,&t_end));
    else{
      PetscCall(fd_record_add(par,fd,t,X,&vsw_max));   /* the slip rates at the switch itself */
      PetscCall(fd_run_phase(ts,par,fd,t,X,&t_end));
    }
    fd->nphase++;
    fd->nrec_used = 0;
    fd->irec = 0;	/* the record is stale after the phase */
    /* re-entry hysteresis (fd_plan.md L3): right after a phase, the afterslip may exceed vsw
       again; QD reproduces it (the hand-back tested that), so a new phase opens only above
       reentry vsw until the peak rate has fallen below vback (reset in rsf_fd_monitor) */
    if(fd->reentry > 1.0)
      fd->vsw_eff = fd->reentry*fd->vsw;
    PetscCall(TSSetTime(ts,t_end));
    PetscCall(TSSetTimeStep(ts,fd->dt_restart));
    /* the event handler otherwise resumes with its own step (the pre-event one), which after an
       early hand-back (-fd_back_dyn) can be far too long for the still-fast afterslip (the
       error estimate turned NaN and the integration stalled, fd_plan.md L3) */
#if PETSC_VERSION_GE(3,21,0)
    if(fd->dim3 || fd->dt_restart_set)
      PetscCall(TSSetPostEventStep(ts,fd->dt_restart));   /* 2-D only if -fd_dt_restart is given: 2-D runs unchanged */
#else
    /* older PETSc: closest available call, untested for the 3-D FD path */
    if(fd->dim3 || fd->dt_restart_set)
      PetscCall(TSSetPostEventIntervalStep(ts,fd->dt_restart));
#endif
  }else
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_postevent: t %.6f yr: switch threshold crossed (mode %d: no phase)\n",
        (double)(t/SEC_PER_YEAR),(int)fd->mode));
  PetscFunctionReturn(PETSC_SUCCESS);
}


/* before the integration starts: if the initial state already slips faster than
   the switch threshold (e.g. BP5's seeded nucleation patch), run a dynamic
   phase right away, since no upward crossing will be detected */
PetscErrorCode rsf_fd_initial(TS ts, struct interact_ctx *par, Vec X, PetscBool restarted)
{
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  struct rsf_vars *rsf = medium->rsf;
  struct fd_vars *fd = rsf->fd;
  PetscScalar *x;
  PetscReal t, t_end, vmax = 0.0, v;
  double vm;
  PetscInt i;
  PetscFunctionBeginUser;
  if(!fd || (fd->mode != 1))
    PetscFunctionReturn(PETSC_SUCCESS);
  /* a restart above the threshold is afterslip where a phase may re-open only later (3-D default, -fd_reentry); that state is not in the checkpoint */
  if(restarted && (fd->dim3 || (fd->reentry > 1.0)))
    PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(fd_full_get_read(X,&fd->scX,&fd->Xall,&x));
  for(i = 0;i < medium->nrflt;i++){
    v = rsf_patch_velocity(x + 4*i,fault[i].mu_sa,medium);
    if(fabs(v) > vmax)
      vmax = fabs(v);
  }
  PetscCall(fd_full_put_read(X,&fd->scX,&fd->Xall,&x));
  if(vmax <= fd->vsw)
    PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(TSGetTime(ts,&t));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_initial: initial max slip rate %.3e m/s above vsw: dynamic phase from t = %g s\n",(double)vmax,(double)t));
  if(fd->dim3)
    PetscCall(fd3d_run_phase(ts,par,fd,t,X,&t_end));
  else{
    if(restarted)		/* the fault was moving before the checkpoint: history at these rates, not at rest */
      PetscCall(fd_record_add(par,fd,t,X,&vm));
    PetscCall(fd_run_phase(ts,par,fd,t,X,&t_end));
  }
  fd->nphase++;
  fd->nflag++;
  fd->nrec_used = 0;
  fd->irec = 0;
  PetscCall(TSSetTime(ts,t_end));
  PetscCall(TSSetTimeStep(ts,fd->dt_restart));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* the dynamic phases also keep the peak slip rate and the first and last time at or above vth of each element, for the event catalog and the
   rupture times (rsf_output.c); ok is false in 3-D, where they are not kept, and true without -fd_mode */
PetscErrorCode rsf_fd_track_rupture(struct interact_ctx *par, PetscReal vth, PetscBool *ok)
{
  struct fd_vars *fd = par->medium->rsf->fd;
  PetscInt i, n = par->medium->nrflt;
  PetscFunctionBeginUser;
  *ok = PETSC_TRUE;
  if(!fd || (fd->mode != 1))
    PetscFunctionReturn(PETSC_SUCCESS);
  if(fd->dim3){
    *ok = PETSC_FALSE;
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  fd->ph_vth = vth;
  PetscCall(PetscMalloc3(n,&fd->ph_vpk,n,&fd->ph_t0,n,&fd->ph_t1));
  for(i = 0;i < n;i++){
    fd->ph_vpk[i] = 0.0;
    fd->ph_t0[i] = fd->ph_t1[i] = -1.0;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* the end-of-run report (accepted steps above the switch rate, number of phases) and freeing of
   the tables and marcher */
PetscErrorCode rsf_fd_finalize(struct interact_ctx *par)
{
  struct rsf_vars *rsf = par->medium->rsf;
  struct fd_vars *fd = rsf->fd;
  PetscInt k;
  PetscFunctionBeginUser;
  if(!fd)
    PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_finalize: %ld accepted steps above vsw, %ld dynamic phases\n",
      (long)fd->nflag,(long)fd->nphase));
  if(fd->f3){
    PetscCall(PetscFree4(fd->f3->a,fd->f3->b,fd->f3->Lc,fd->f3->theta));
    fd3d_free(fd->f3);
    PetscCall(VecDestroy(&fd->v3a));
    PetscCall(VecDestroy(&fd->v3b));
    if(fd->sc3){
      PetscCall(VecScatterDestroy(&fd->sc3));
      PetscCall(VecDestroy(&fd->v3all));
    }
  }
  if(fd->scX){                                     /* gathered vectors, 2-D and 3-D */
    PetscCall(VecScatterDestroy(&fd->scX));
    PetscCall(VecDestroy(&fd->Xall));
  }
  if(fd->scV){
    PetscCall(VecScatterDestroy(&fd->scV));
    PetscCall(VecDestroy(&fd->Vall));
  }
  if(fd->tab3)
    fd3d_tab_free(fd->tab3);
  if(fd->sys)
    fd_sys_free(fd->sys);
  if(fd->pairs){
    for(k = 0;k < fd->nsrc*fd->segs->nseg;k++)
      fd_pair_free(fd->pairs[k]);
    PetscCall(PetscFree(fd->pairs));
  }
  if(fd->srcseg)
    PetscCall(PetscFree3(fd->srcseg,fd->src_of,fd->src_rev));
  if(fd->g_of_s)
    PetscCall(PetscFree(fd->g_of_s));
  if(fd->rec_t)
    PetscCall(PetscFree2(fd->rec_t,fd->rec_v));
  if(fd->ph_vpk)
    PetscCall(PetscFree3(fd->ph_vpk,fd->ph_t0,fd->ph_t1));
  if(fd->segs)
    fd_seglist_free(fd->segs);
  PetscCall(PetscFree(fd));
  rsf->fd = NULL;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* diagnostic (-fd_dump_mode v): the first time in a run that any slip rate exceeds v, all rates with segment, kind and position go to fd_mode_dump.dat (rank 0) */
static void fd_dump_mode(struct fd_vars *fd, struct fd_sys *sy, struct fd_state *st, int k)
{
  double vall, X[2], t[2], a;
  int i, kd, ld, id;
  FILE *dm;
  if(fd->dump_done)
    return;
  vall = 0.0;
  for(i = 0;i < sy->N;i++)
    if(fabs(st->V[i]) > vall)
      vall = fabs(st->V[i]);
  if(vall <= fd->dump_mode)
    return;
  fd->dump_done = 1;
  if(fd->mpi_rank != 0)
    return;
  dm = fopen("fd_mode_dump.dat","w");
  if(!dm)
    return;
  fprintf(dm,"# phase time %.6e s, k %d: unknown, segment, kind, x, y, V, delta, tau\n",st->t,k);
  for(kd = 0;kd < fd->segs->nseg;kd++)
    for(ld = 0;ld < fd->segs->seg[kd].n;ld++){
      id = sy->off[kd] + ld;
      fd_seg_element(fd->segs->seg + kd,ld,X,t,&a);
      fprintf(dm,"%d %d %d %.6e %.6e %.6e %.6e %.6e\n",id,kd,fd->segs->seg[kd].kind,X[0],X[1],st->V[id],st->delta[id],st->tau[id]);
    }
  fclose(dm);
}

/* diagnostic (-fd_table_hash, fd_plan.md M8 and M10): an order-independent hash of the bits of all
   2-D tables (static blocks and lag windows of every pair), summed over the ranks, so that runs
   on different numbers of ranks can be checked for identical tables even where the QD part
   (MatMult with an optimised BLAS) makes the runs themselves differ in the last bits. The
   receiver rows of a dense pair live on one rank each (zero elsewhere); the static blocks and
   the Toeplitz pairs are on all ranks and counted on rank 0. */
static PetscErrorCode fd_table_hash(struct fd_vars *fd)
{
  unsigned long long h, hall, bits, idx;
  struct fd_pair *p;
  double *Ws, *Wn, *Ks, *Kn;
  int k, l, e, ne, np;
  PetscFunctionBeginUser;
  h = 0ULL;
  np = (int)fd->nsrc*fd->segs->nseg;
  for(k = 0;k < np;k++){
    p = fd->pairs[k];
    if(!p)
      continue;
    ne = p->src->n*p->rcv->n;
    Ws = (double *)malloc(sizeof(double)*4*(size_t)ne);
    Wn = Ws + ne;
    Ks = Wn + ne;
    Kn = Ks + ne;
    if(fd->mpi_rank == 0){
      fd_pair_static_dense(p,Ks,Kn);
      for(e = 0;e < ne;e++){
        memcpy(&bits,&Ks[e],sizeof(bits));
        h += bits*(unsigned long long)(1 + 2*e + 2*ne*(unsigned long long)k);
        memcpy(&bits,&Kn[e],sizeof(bits));
        h += bits*(unsigned long long)(2 + 2*e + 2*ne*(unsigned long long)k);
      }
    }
    if(p->dense || fd->mpi_rank == 0)
      for(l = 1;l <= p->L;l++){
        fd_pair_W_dense(p,l,Ws,Wn);
        for(e = 0;e < ne;e++){
          idx = 1ULL + (unsigned long long)e + (unsigned long long)ne*((unsigned long long)l + 4096ULL*(unsigned long long)k);
          memcpy(&bits,&Ws[e],sizeof(bits));
          h += bits*(3ULL*idx);
          memcpy(&bits,&Wn[e],sizeof(bits));
          h += bits*(5ULL*idx);
        }
      }
    free(Ws);
  }
  hall = h;
  if(fd->mpi_size > 1)
    PetscCallMPI(MPI_Allreduce(&h,&hall,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,PETSC_COMM_WORLD));
  PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_fd_setup: table hash %016llx\n",hall));
  PetscFunctionReturn(PETSC_SUCCESS);
}
