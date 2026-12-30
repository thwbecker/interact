#include "interact.h"
#include "properties.h"
/*
  
  quasi-dynamic rate-and-state earthquake sequence solver using PETSc
  TS time steppers, originally set up to solve the same ODE system as
  HBI (Ozawa et al., 2023, https://github.com/sozawa94/hbi,
  main_LH.f90) in the aging-law, no-fluid, backslip-loading case:

  state vector per patch:  (psi, tau, sigma, slip), where

  v         = 2 v0 exp(-psi/a) sinh(tau/(sigma a))     (regularized RSF)
  dpsi/dt   = (b/dc) (v0 exp((f0-psi)/b) - |v|)        (aging law, as in HBI)
  dsigma/dt = [K_n (v - vpl)]_i                        (compression positive)
  dtau/dt   = ([K_s (v - vpl)]_i 
               - eta (dv/dpsi dpsi/dt + dv/dsigma dsigma/dt))
              / (1 + eta dv/dtau)                       (quasi-dynamic,
                                                        eta = G/(2 c_s))
  dslip/dt  = v

  unlike HBI, slip is part of the ODE state (HBI integrates slip
  outside the RK step with a trapezoidal update); slip is effectively
  excluded from the step-size control via a loose absolute tolerance

  time integration: adaptive embedded Runge-Kutta (default
  Dormand-Prince 5(4), HBI uses Cash-Karp 5(4)) with a pure-relative
  infinity error norm and rtol = eps_r as in HBI's rkqs, step growth
  limited to 2x, shrink to 0.5x per rejection

  alternative: use 3bs, shows good performance, fewer rejected steps -
  might be a better defaults these is also an implicit version, see
  -imex and rsf_solve.md for more general comments, as well as
  rsf_solve -h for options

  units are SI: Pa, m, s; geometry input (geom.in) must hence be in meters

*/
#ifdef USE_PETSC
#include "petsc_prototypes.h"
#include "rsf.h"
#include "fd.h"
/* single definition of the domain-check context pointer declared in rsf.h
   (the callback registered with TSSetFunctionDomainError has no user pointer) */
struct interact_ctx *rsf_par_static = NULL;
#endif
/*
   thin driver: gather settings, then run the solver; the two phases
   live in rsf_get_settings and rsf_solve_run below
*/
int main(int argc,char **argv)
{
#ifdef USE_PETSC
  struct interact_ctx par[1];	/* fault geometry and medium */
  struct med *medium;
  struct rsf_solve_settings set[1];
  /* shared startup: loads $HOME/progs/src/interact/petsc_settings.yaml if present
     (command-line options still override), identical across all PETSc interact tools */
  PetscCall(interact_petsc_initialize(&argc,&argv));
  /* holds the parameets */
  par->medium=(struct med *)calloc(1,sizeof(struct med)); /* init as all zeros */
  medium = par->medium;
  
  PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &medium->comm_size));
  PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &medium->comm_rank));
  /* 
     all defaults and command-line/-YAML overrides 
  */
  PetscCall(rsf_get_settings(argc,argv,par,set));
  /* 
     geometry, interaction matrices, initial state, time integration, output 
  */
  PetscCall(rsf_solve_run(argc,argv,par,set));
  PetscCall(PetscFinalize());
#endif
  exit(0);
}
#ifdef USE_PETSC

/*
   the solver proper: read geometry, build the interaction matrices,
   set the initial state, configure the TS integrator and the output,
   integrate to the stop time, and clean up.  All configuration
   arrives through struct rsf_solve_settings; the body below is the
   original driver logic with the settings copied back into locals
*/
PetscErrorCode rsf_solve_run(int argc,char **argv,struct interact_ctx *par,
			     struct rsf_solve_settings *set)
{
  TS ts;			/* timestepping context */
  Mat Jimex = NULL;		/* IMEX implicit Jacobian, only with -imex */
  TSAdapt adapt;
  PetscReal *values = NULL;
  VecScatter ctx;
  Vec xout,x,vatol,islip_rate_vec,stress_rate;
  struct med *medium = par->medium;
  struct rsf_vars *rsf = medium->rsf;
  struct flt *fault;
  PetscInt m,i,n,j,use_hmatrix = medium->use_hmatrix;
  PetscRandom prand;
  PetscReal state,patch_l,stable_l,rand_fac,dummy[3],vtmp;
  PetscInt event_direction[2] = {0,1},nevents_ts;	/* slip-rate event: both directions; FD switch: upward only */
  PetscBool event_terminate[2] = {PETSC_FALSE,PETSC_FALSE};
  PetscLogDouble tb0,tb1;
  struct rsf_out_ctx uc[1];
  /* checkpoint/restart */
  PetscInt ckpt_every=0,restart_step=0;
  PetscReal t_start;
  PetscBool restart_done=PETSC_FALSE;
  char ckpt_file[300],restart_file[300];
  PetscBool have_restart=PETSC_FALSE;
  /* per-patch loading */
  char vpl_file[STRLEN],srate_file[STRLEN];
  PetscBool have_vplf=PETSC_FALSE,have_sratef=PETSC_FALSE;
  PetscReal *vpl_cell=NULL,*taud_cell=NULL,*sigd_cell=NULL;
  PetscReal vpl_wsum,vpl_asum,vpl_eff;
  PetscInt vrs,vre;
  PetscScalar *varr;
  my_boolean verbose = FALSE;
  FILE *lin;
  PetscReal restart_t,restart_dt;
  FILE *iin;
  PetscInt ii;
  int law;
  PetscReal *ic_tau=NULL,*ic_vel=NULL;
  PetscBool warned = PETSC_FALSE,flg;
  /* per-group field output (rank 0); built and owned here, freed in finalize */
  struct rsf_group_grid *rsf_groups=NULL;
  int rsf_ngroup=0;
  double *rsf_vbuf=NULL;
  /* settings copied back into locals so the solver body reads unchanged */
  PetscReal shear_modulus_si = set->shear_modulus_si, s_wave_speed_si = set->s_wave_speed_si;
  PetscReal sigma_init = set->sigma_init, tau_init = set->tau_init, vel_init = set->vel_init;
  PetscReal rand_amp = set->rand_amp, rtol = set->rtol, atol_slip = set->atol_slip;
  PetscReal atol_psi = set->atol_psi;
  PetscReal dt_init = set->dt_init, dt_max = set->dt_max;
  PetscReal dt_monitor = set->dt_monitor, rdx_monitor = set->rdx_monitor;
  PetscReal adx_monitor = set->adx_monitor, monitor_tmin = set->monitor_tmin;
  PetscReal vel_event = set->vel_event, vel_event_hyst = set->vel_event_hyst, event_tmin = set->event_tmin;
  PetscBool track_events = set->track_events, have_ic = set->have_ic, have_dc = set->have_dc;
  PetscBool have_sigma = set->have_sigma;
  char geom_file[STRLEN],rsf_file[STRLEN],rsf_ic_file[STRLEN],rsf_dc_file[STRLEN],rsf_sigma_file[STRLEN];
  PetscFunctionBeginUser;
  strncpy(geom_file,  set->geom_file,  STRLEN);
  strncpy(rsf_file,   set->rsf_file,   STRLEN);
  strncpy(rsf_ic_file,set->rsf_ic_file,STRLEN);
  strncpy(rsf_dc_file,set->rsf_dc_file,STRLEN);
  strncpy(rsf_sigma_file,set->rsf_sigma_file,STRLEN);
  /* get the geometry, and rake angle if selected */
  read_geometry(geom_file,&medium,&par->fault,FALSE,(rsf->slip_mode==RAKE)?(TRUE):(FALSE),verbose);
  fault = par->fault;
  n = medium->nrflt;
  HEADNODE{
    fprintf(stderr,"%s: read geometry from %s, %i patches, on %i cores\n",
	    argv[0],geom_file,n,medium->comm_size);
    fprintf(stderr,"%s: G %.6e Pa cs %g m/s eta %.6e f0 %g dc %g m v0 %.3e vpl %.3e m/s\n",
	    argv[0],shear_modulus_si,s_wave_speed_si,rsf->shear_mod_over_2cs_si_for_damping,
	    rsf->f0,rsf->dc,rsf->v0,rsf->vpl);
    fprintf(stderr,"%s: sigma0 %.6e tau0 %.6e Pa vinit %.3e m/s rand_amp %g\n",
	    argv[0],sigma_init,tau_init,vel_init,rand_amp);
    fprintf(stderr,"%s: rtol %.1e dt_init %g s dt_max %g s stop %g yr evol law: %i\n",
	    argv[0],rtol,dt_init,dt_max,medium->stop_time/SEC_PER_YEAR,rsf->state_law);
  }
  /* 
     now, read in a,b variations (stored in fault[].mu_sa, fault[].mu_db)
  */
  read_rsf(rsf_file,medium,fault);
  /* optional per-cell initial tau,vel (e.g. BP5 nucleation patch) */
  if(have_ic){
    ic_tau=(PetscReal *)malloc((size_t)n*sizeof(PetscReal));
    ic_vel=(PetscReal *)malloc((size_t)n*sizeof(PetscReal));
    if((!ic_tau)||(!ic_vel)){
      fprintf(stderr,"%s: per-cell IC alloc failed\n",argv[0]);
      exit(-1);
    }
    iin = myopen(rsf_ic_file,"r");
    for(ii=0;ii < n;ii++)
      if(fscanf(iin,"%lf %lf",(ic_tau+ii),(ic_vel+ii))!=2){
	fprintf(stderr,"%s: error reading tau vel for patch %i from %s\n",
		argv[0],ii,rsf_ic_file);
	exit(-1);
      }
    fclose(iin);
    HEADNODE
      fprintf(stderr,"%s: read per-cell initial tau,vel from %s\n",argv[0],rsf_ic_file);
  }
  /* optional per-cell D_c (e.g. reduced D_RS in the BP5 nucleation patch) */
  if(have_dc){
    rsf->dc_vec=(PetscReal *)malloc((size_t)n*sizeof(PetscReal));
    if(!rsf->dc_vec){
      fprintf(stderr,"%s: per-cell dc alloc failed\n",argv[0]);
      exit(-1);
    }
    iin=myopen(rsf_dc_file,"r");
    for(ii=0;ii < n;ii++)
      if(fscanf(iin,"%lf",(rsf->dc_vec+ii))!=1){
	fprintf(stderr,"%s: error reading dc for patch %i from %s\n",
		argv[0],ii,rsf_dc_file);
	exit(-1);
      }
    fclose(iin);
    HEADNODE
      fprintf(stderr,"%s: read per-cell D_c from %s\n",argv[0],rsf_dc_file);
  }
  /* optional per-cell state evolution law, e.g. aging and slip law on parts of a fault */
  if(set->have_law){
    PetscCheck(!rsf->two_state,PETSC_COMM_WORLD,PETSC_ERR_SUP,"-state_law_file: not with -rsf_two_state"); /* -fd_mode: rsf_fd_setup */
    rsf->law_vec=(PetscInt *)malloc((size_t)n*sizeof(PetscInt));
    if(!rsf->law_vec){
      fprintf(stderr,"%s: per-cell state law alloc failed\n",argv[0]);
      exit(-1);
    }
    iin=myopen(set->rsf_law_file,"r");
    for(ii=0;ii < n;ii++){
      if((fscanf(iin,"%i",&law)!=1)||(law < RSF_AGING_LAW)||(law > RSF_KT_LAW)){
	fprintf(stderr,"%s: error reading state law for patch %i from %s\n",
		argv[0],ii,set->rsf_law_file);
	exit(-1);
      }
      rsf->law_vec[ii] = law;
    }
    fclose(iin);
    HEADNODE
      fprintf(stderr,"%s: read per-cell state evolution law from %s\n",argv[0],set->rsf_law_file);
  }
  /* optional per-cell initial normal stress sigma0 [Pa] (e.g. depth-dependent
     sigma on a dipping thrust); companion to -calc_sigma_dot */
  if(have_sigma){
    rsf->sigma_vec=(PetscReal *)malloc((size_t)n*sizeof(PetscReal));
    if(!rsf->sigma_vec){
      fprintf(stderr,"%s: per-cell sigma alloc failed\n",argv[0]);
      exit(-1);
    }
    iin=myopen(rsf_sigma_file,"r");
    for(ii=0;ii < n;ii++)
      if(fscanf(iin,"%lf",(rsf->sigma_vec+ii))!=1){
	fprintf(stderr,"%s: error reading sigma0 for patch %i from %s\n",
		argv[0],ii,rsf_sigma_file);
	exit(-1);
      }
    fclose(iin);
    HEADNODE
      fprintf(stderr,"%s: read per-cell initial normal stress from %s\n",argv[0],rsf_sigma_file);
  }
  /* 
     create and calculate interaction matrices, scaled from interact's
     internal shear modulus to SI - see compress_interaction_matrix
     for ways how to test H matrix packages and such

     NOTE on conventions: interact uses the physics (extension
     positive) convention for stress.  the RSF formulation, like HBI,
     needs sigma compression positive, hence the NEGATIVE scale factor
     for the normal stress interaction matrix.  the shear convention
     is consistent as is: positive slip reduces the shear traction on
     the slipping patch (negative diagonal), so backslip -vpl produces
     positive loading
  */
  
  PetscCall(PetscBarrier(NULL));
  PetscCall(PetscTime(&tb0));
  calc_petsc_Isn_matrices(medium,fault,use_hmatrix,
			  shear_modulus_si/medium->elastic.shear,0,rsf->slip_mode,
			  &medium->Is,medium->Is_hctx); /* shear stress */
  PetscCall(PetscBarrier(NULL));
  PetscCall(PetscTime(&tb1));
  HEADNODE
    fprintf(stderr,"rsf_solve: Is (shear) interaction matrix build wall = %12.4f s\n",(tb1-tb0));
  if(rsf->calc_sigma_dot){
    PetscCall(PetscBarrier(NULL));
    PetscCall(PetscTime(&tb0));
    calc_petsc_Isn_matrices(medium,fault,use_hmatrix,
			    -shear_modulus_si/medium->elastic.shear,1,rsf->slip_mode,
			    &medium->In,medium->In_hctx); /* normal stress, compression positive */
    PetscCall(PetscBarrier(NULL));
    PetscCall(PetscTime(&tb1));
    HEADNODE
      fprintf(stderr,"rsf_solve: In (normal) interaction matrix build wall = %12.4f s\n",(tb1-tb0));
  }

  if(use_hmatrix)		/* this should only print simple info,
				   not full matrix for H matrix */
    PetscCall(MatView(medium->Is,PETSC_VIEWER_STDOUT_WORLD));
  /* 
     preallocate the RHS work vectors with the matrix row layout
  */
  PetscCall(MatCreateVecs(medium->Is,&rsf->vel,&rsf->tau_dot));
  if(rsf->calc_sigma_dot)
    PetscCall(VecDuplicate(rsf->tau_dot,&rsf->sigma_dot));
  /*
     compute backslip stressing rates sinc[0] (shear) and sinc[1]
     (normal, compression positive) from slip rate -vpl, made
     available on all nodes
  */
  /* per-patch loading: -rsf_vpl_file gives one plate rate [m/s] per patch
     (replacing the uniform -vpl in the backslip loading products), and
     -rsf_stress_rate_file gives per-patch additive loading rates
     "tau_dot sigma_dot" [Pa/s] (two columns; sigma_dot is ignored unless
     -calc_sigma_dot), e.g. from an external mantle flow or viscoelastic
     model. Both are added to the backslip stressing rates once at setup;
     loading is constant in time */
  PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_vpl_file",vpl_file,STRLEN,&have_vplf));
  PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_stress_rate_file",srate_file,STRLEN,&have_sratef));
  PetscCall(MatCreateVecs(medium->Is,&islip_rate_vec,&stress_rate));
  if(have_vplf){
    /* per-patch plate rate: all ranks read the file (same pattern as the
       per-cell D_c input), the owned range is placed into the slip rate
       vector, and the area-weighted mean is kept as the effective vpl
       for the slip budget reference */
    vpl_cell = (PetscReal *)malloc((size_t)medium->nrflt*sizeof(PetscReal));
    if(!vpl_cell){
      fprintf(stderr,"%s: per-patch vpl alloc failed\n",argv[0]);
      exit(-1);
    }
    lin = myopen(vpl_file,"r");
    for(i=0;i < medium->nrflt;i++)
      if(fscanf(lin,"%lf",(vpl_cell+i)) != 1){
	fprintf(stderr,"%s: error reading vpl for patch %i from %s\n",
		argv[0],i,vpl_file);
	exit(-1);
      }
    fclose(lin);
    vpl_wsum = vpl_asum = 0.0;
    for(i=0;i < medium->nrflt;i++){
      vpl_wsum += vpl_cell[i]*4.0*fault[i].l*fault[i].w;
      vpl_asum += 4.0*fault[i].l*fault[i].w;
    }
    vpl_eff = (vpl_asum > 0.0) ? (vpl_wsum/vpl_asum) : rsf->vpl;
    PetscCall(VecGetOwnershipRange(islip_rate_vec,&vrs,&vre));
    PetscCall(VecGetArray(islip_rate_vec,&varr));
    for(i=vrs;i < vre;i++)
      varr[i-vrs] = -vpl_cell[i];
    PetscCall(VecRestoreArray(islip_rate_vec,&varr));
    HEADNODE
      fprintf(stderr,"%s: read per-patch vpl from %s (area-weighted mean %.6e m/s)\n",
	      argv[0],vpl_file,(double)vpl_eff);
    rsf->vpl = vpl_eff;		/* budget reference and diagnostics */
  }else{
    PetscCall(VecSet(islip_rate_vec,-rsf->vpl));
  }
  for(i=0;i < ((rsf->calc_sigma_dot)?(2):(1));i++){
    if(i==0)
      PetscCall(MatMult(medium->Is,islip_rate_vec,stress_rate)); /* shear */
    else
      PetscCall(MatMult(medium->In,islip_rate_vec,stress_rate)); /* normal */
    /* assign to the faults for every node */
    PetscCall(VecScatterCreateToAll(stress_rate,&ctx,&xout));
    PetscCall(VecScatterBegin(ctx,stress_rate,xout,INSERT_VALUES,SCATTER_FORWARD));
    PetscCall(VecScatterEnd(  ctx,stress_rate,xout,INSERT_VALUES,SCATTER_FORWARD));
    PetscCall(VecGetArray(xout,&values));
    for(j=0;j < medium->nrflt;j++) /* store the backslip loading rates */
      fault[j].sinc[i] = values[j];
    PetscCall(VecRestoreArray(xout,&values));
    PetscCall(VecScatterDestroy(&ctx));
    PetscCall(VecDestroy(&xout));
  }
  /* optional visco-elastic hereditary stressing (rsf_ve.c): parses
     -ve_mode etc., assembles the Prony amplitude operators and the
     memory-state vectors; a no-op that leaves everything untouched
     when the option is absent.  Needs the -vpl slip-rate vector as
     the loading reference of the h forcing. */
  PetscCall(rsf_ve_setup(par,islip_rate_vec,shear_modulus_si/medium->elastic.shear));
  /* fully dynamic extension: parses -fd_mode and friends, allocates
     rsf->fd; a no-op leaving rsf->fd NULL when the option is absent */
  PetscCall(rsf_fd_setup(par,shear_modulus_si,s_wave_speed_si));
  PetscCall(VecDestroy(&stress_rate));
  PetscCall(VecDestroy(&islip_rate_vec));
  if(have_sratef){
    /* additive per-patch loading rates on top of the backslip products;
       two columns tau_dot sigma_dot [Pa/s] per patch, read on all ranks;
       sinc[] is already global on every rank at this point */
    taud_cell = (PetscReal *)malloc((size_t)medium->nrflt*sizeof(PetscReal));
    sigd_cell = (PetscReal *)malloc((size_t)medium->nrflt*sizeof(PetscReal));
    if((!taud_cell) || (!sigd_cell)){
      fprintf(stderr,"%s: per-patch stress rate alloc failed\n",argv[0]);
      exit(-1);
    }
    lin = myopen(srate_file,"r");
    for(i=0;i < medium->nrflt;i++)
      if(fscanf(lin,"%lf %lf",(taud_cell+i),(sigd_cell+i)) != 2){
	fprintf(stderr,"%s: error reading tau_dot sigma_dot for patch %i from %s\n",
		argv[0],i,srate_file);
	exit(-1);
      }
    fclose(lin);
    for(i=0;i < medium->nrflt;i++){
      fault[i].sinc[0] += taud_cell[i];
      if(rsf->calc_sigma_dot)
	fault[i].sinc[1] += sigd_cell[i];
    }
    HEADNODE
      fprintf(stderr,"%s: added per-patch loading rates from %s%s\n",
	      argv[0],srate_file,
	      (rsf->calc_sigma_dot)?(" (tau_dot and sigma_dot)"):(" (tau_dot only; -calc_sigma_dot off, sigma_dot column ignored)"));
    free(taud_cell);free(sigd_cell);
  }
  if(vpl_cell)
    free(vpl_cell);

  /* 
     solution vector: local size has to be rsf->dim times the local
     matrix row range so that local patch i of the matrix layout owns
     entries [i*rsf->dim, (i+1)*rsf->dim) of x on the same rank
  */
  m=rsf->dim*n;
  PetscCall(VecCreate(PETSC_COMM_WORLD,&x));
  PetscCall(VecSetSizes(x,rsf->dim*medium->rn,m));
  PetscCall(VecSetFromOptions(x));
  /* 
     initialize x vector: uniform tau,sigma; state from inverting the
     velocity relation at vel_init, as in HBI initcond():
     psi = a log(2 v0/v sinh(tau/(sigma a)))
  */
  PetscCall(PetscRandomCreate(PETSC_COMM_WORLD,&prand));
  PetscCall(PetscRandomSetType(prand,PETSCRAND48));
  if(rand_amp > 0)
    PetscCall(PetscRandomSetInterval(prand,1.0-rand_amp,1.0+rand_amp)); 
  for (i = medium->rs,j=i*rsf->dim; i < medium->re; i++,j+=rsf->dim){
    PetscCall(PetscRandomGetValue(prand,&rand_fac));
    fault[i].s[NORMAL] = (rsf->sigma_vec)?(rsf->sigma_vec[i]):(sigma_init);	/* compression positive */
    /* STRIKE here is only for storage, can externally be
       corresponding to motion in strike, dip, or intermediate rake
       component, but we do distinguish between strike and normal
       stress
       

    */

    if(have_ic){
      fault[i].s[STRIKE] = ic_tau[i];	/* per-cell initial shear stress [Pa] */
      fault[i].u[0]      = ic_vel[i];	/* per-cell initial slip velocity [m/s] */
    }else{
      fault[i].s[STRIKE] = tau_init;
      fault[i].u[0] = vel_init;
    }
    /* state consistent with v = vel_init */
    state = fault[i].mu_sa*log(2.0*rsf->v0/fault[i].u[0]*sinh(fault[i].s[STRIKE]/fault[i].s[NORMAL]/fault[i].mu_sa));
    if(rand_amp > 0)
      state *= rand_fac;
    PetscCall(VecSetValue(x, (PetscInt)(j+0),state, INSERT_VALUES));
    PetscCall(VecSetValue(x, (PetscInt)(j+1),fault[i].s[STRIKE], INSERT_VALUES)); /* shear stress */
    PetscCall(VecSetValue(x, (PetscInt)(j+2),fault[i].s[NORMAL], INSERT_VALUES)); /* normal stress */
    PetscCall(VecSetValue(x, (PetscInt)(j+3),0.0, INSERT_VALUES)); /* total slip */
    if(rsf->two_state){
      /* second state variable at steady state for the initial velocity,
	 psi2 = f0 + phi2 = f0 - b2 ln(|v|/v0); the total psi in j+0 then
	 implies psi1 = psi - psi2 + f0 */
      vtmp = fabs(fault[i].u[0]);
      if(vtmp < rsf->vmin_state)
	vtmp = rsf->vmin_state;
      PetscCall(VecSetValue(x, (PetscInt)(j+4),rsf->f0 - rsf->b2*log(vtmp/rsf->v0), INSERT_VALUES));
    }
    /* check discretization against the quasi-static cohesive zone
       size Lb = G dc/(b sigma), using the smallest patch dimension */
    patch_l = 2.0*((fault[i].l < fault[i].w)?(fault[i].l):(fault[i].w));
    stable_l = shear_modulus_si*(rsf->dc_vec?rsf->dc_vec[i]:rsf->dc)/fault[i].mu_db/fault[i].s[NORMAL];
    if((patch_l > stable_l/3.)&&(!warned)){
      fprintf(stderr,"%s: WARNING: patch %010i: size %.3e m vs. Lb = G dc/(b sigma) %.3e m, coarser than Lb/3\n",
	      argv[0],i,patch_l,stable_l);
      fprintf(stderr,"%s: a %g b %g tau %.4e sigma %.4e psi %.4e v %.4e (suppressing further warnings)\n",
	      argv[0],fault[i].mu_sa,fault[i].mu_db,fault[i].s[STRIKE],fault[i].s[NORMAL],state,
	      vel_from_rsf(fault[i].s[STRIKE], fault[i].s[NORMAL], state,
			   fault[i].mu_sa,rsf->v0,dummy,(dummy+1),(dummy+2),medium));
      warned = PETSC_TRUE;
    }
  }
  PetscCall(VecAssemblyBegin(x));PetscCall(VecAssemblyEnd(x));
  free(ic_tau);			/* the per-cell initial values are in the state now */
  free(ic_vel);
  PetscCall(PetscRandomDestroy(&prand));
  /* 
     absolute tolerance vector: essentially zero for psi,tau,sigma
     (pure relative control as in HBI's |yerr/y| norm), loose for slip
     to exclude it from step size control
  */
  PetscCall(VecDuplicate(x,&vatol));
  for (i = medium->rs,j=i*rsf->dim; i < medium->re; i++,j+=rsf->dim){
    PetscCall(VecSetValue(vatol,(PetscInt)(j+0),atol_psi, INSERT_VALUES)); /* psi */
    PetscCall(VecSetValue(vatol,(PetscInt)(j+1),RSF_AERROR_TAU,  INSERT_VALUES)); /* tau [Pa] */
    PetscCall(VecSetValue(vatol,(PetscInt)(j+2),RSF_AERROR_SIGMA,  INSERT_VALUES)); /* sigma [Pa] */
    PetscCall(VecSetValue(vatol,(PetscInt)(j+3),atol_slip,INSERT_VALUES)); /* slip [m] */
    if(rsf->two_state)
      PetscCall(VecSetValue(vatol,(PetscInt)(j+4),atol_psi, INSERT_VALUES)); /* psi2 */
  }
  PetscCall(VecAssemblyBegin(vatol));PetscCall(VecAssemblyEnd(vatol));
  /*
    Create timestepper context
  */
  PetscCall(TSCreate(PETSC_COMM_WORLD,&ts));
  PetscCall(TSSetProblemType(ts,TS_NONLINEAR));
  PetscCall(TSSetSolution(ts,x));
  if(set->use_imex){
    /*
      IMEX (-imex): TSARKIMEX with the local state terms implicit and
      the stress-transfer matvec explicit; the integrator choice is the
      ONLY difference to the default path, the ODE is identical.  See
      rsf_imex.c for the split, the block-diagonal implicit Jacobian,
      and the solver defaults (all overridable after TSSetFromOptions).
    */
    PetscCall(rsf_IMEX_setup(ts,par,&Jimex));
  }else{
    PetscCall(TSSetRHSFunction(ts, NULL, rsf_ODE_RHSFunction,par));
    /*
      adaptive embedded Runge-Kutta; HBI uses Cash-Karp RK5(4), which
      PETSc does not provide, Dormand-Prince 5(4) is the equivalent
      default here (override with -ts_rk_type) (see comments above,
      3bs might be better
    */
    PetscCall(TSSetType(ts,TSRK));
    PetscCall(TSRKSetType(ts,TSRK5DP));
  }
  /*
     NOTE on the integrator order: after the step-size controller (see the
     longer note further down), the RK order is the other large production
     lever.  5DP is kept as the default because its 5(4) order matches HBI's
     Cash-Karp for the cross-code comparison.  A lower-order embedded pair
     does fewer stage matvecs per accepted step -- 3BS (Bogacki-Shampine
     RK3(2)) costs 3 vs 6 for 5DP -- and, although it takes more (and more
     frequently rejected) steps, in our tests it still nets FEWER matvecs.
     Judged by the physically meaningful metric, the event RECURRENCE
     interval (which is far better converged than the absolute event phase:
     the phase drifts by ~rtol run-to-run, the interval does not),
       -ts_rk_type 3bs
     reproduced the 5DP recurrence to within ~0.005-0.02 yr (<~0.01% of the
     ~230 yr interval) at every resolution we tried -- BP5 2 km dense, 1 km
     dense AND HACApK, 0.5 km HACApK -- while reducing matvecs by very roughly
     24% (2 km), 35% (1 km) and 41% (0.5 km).  The saving appears to grow with
     resolution because finer meshes take more steps, so the cheaper-per-step
     method compounds.  Guidance (all specific to these single-host serial
     tests and one event sequence, so confirm per case): keep 5DP for anything
     compared against HBI; consider -ts_rk_type 3bs for production where a
     recurrence error of order 0.02 yr is acceptable (it stacks with
     -ts_adapt_type dsp below).  Do NOT loosen rtol below ~1e-4: at 1e-3 the
     rejection rate climbed enough that the run was both less accurate and not
     faster, and over long runs could make very slow progress.  In our runs
     2a (RK2(1)) needed far more matvecs (tiny steps) and 5bs did not behave
     well on the stiff coseismic phase; higher order (8vr) only repaid its
     per-step cost for very tight ABSOLUTE event times, not long multi-cycle
     runs.  A different problem, mesh, or machine could of course rank these
     differently.
  */
  /*
    Set the initial time and the initial timestep given above.
  */
  PetscCall(TSSetTime(ts,medium->time));	   /* initial time, set above */
  PetscCall(TSSetTimeStep(ts,dt_init));		   /* initial timestep */
  PetscCall(TSSetMaxSteps(ts,(PetscInt)1000000000)); /* do not stop on step count */
  /* HBI's rkqs retries shrinking steps without limit; PETSc defaults
     to a max of 10 consecutive rejections which is far too few for
     the interseismic -> coseismic dt collapse */
  PetscCall(TSSetMaxStepRejections(ts,-1));
  PetscCall(TSSetMaxSNESFailures(ts,-1)); /* domain errors count as solver failures */
  /* output times should not constrain the natural step size selection,
     allow rough final time as in ode_solve_test.c */
  PetscCall(TSSetExactFinalTime(ts,TS_EXACTFINALTIME_STEPOVER));
  /* HBI rkqs uses a pure relative infinity norm error measure */
  PetscCall(TSSetTolerances(ts,0.0,vatol,rtol,NULL));
  PetscCall(PetscOptionsHasName(NULL,NULL,"-ts_adapt_wnormtype",&flg));
  if(!flg)
    PetscCall(PetscOptionsSetValue(NULL,"-ts_adapt_wnormtype","infinity"));
  /* HBI rkqs: step growth limited to 2x, shrink to >= 0.5x */
  PetscCall(TSGetAdapt(ts,&adapt));
  PetscCall(TSAdaptSetClip(adapt,0.5,2.0));
  /* 
     NOTE on the step-size controller: the default PETSc RK controller
     ("basic") is used here because it mirrors HBI's rkqs (the clip and the
     infinity norm above), which matters for the cross-code comparison.  For
     PRODUCTION speed, the digital-signal-processing controller is often a
     bigger lever than anything in the RHS, because rejected steps each waste
     a full set of stage matvecs: on a BP5 2 km dense serial test,
       -ts_adapt_type dsp
     cut rejected steps by ~63% (188 -> 70) for the SAME accepted-step count,
     i.e. ~12% fewer matvecs and ~9% less time in TSStep, at equal tolerance.
     It does change the accepted step sequence, so event/recurrence times
     shift by ~rtol (e.g. first event 236.81 -> 236.85 yr at rtol=1e-4) and it
     no longer matches HBI's rkqs.  Recommendation: keep the default for
     anything compared against HBI; pass -ts_adapt_type dsp for production
     runs where reproducibility to << rtol is not required.  Numbers are
     specific to that test (resolution, tolerance, machine); confirm per case,
     since a different problem could trade rejections for more accepted steps.
  */
  /* cap the step at the monitor interval, cf. ode_solve_test.c, so
     the change-triggered monitor cannot be stepped over */
  PetscCall(TSAdaptSetStepLimits(adapt,0.0,(dt_max < dt_monitor)?(dt_max):(dt_monitor)));
  /* 
     reject steps whose stages leave the physical domain (overflow,
     non-positive normal stress); the equivalent of HBI rkqs' NaN/Inf
     guard, without this an overshooting stage can produce a NaN error
     estimate which the controller would silently accept
  */
  rsf_par_static = par;		/* need to assign this for the bounds
				   check */
  /*  */
  PetscCall(TSSetFunctionDomainError(ts,rsf_domain_check));
  PetscCall(TSSetFromOptions(ts));
  /*
     TSSetFromOptions resets the SNES KSP/PC to PETSc defaults (an iterative
     KSP over the full, elastically coupled operator), which discards the
     block-diagonal stage solver rsf_IMEX_setup installed and makes the implicit
     stages iterate against the dense/H stress-transfer matrix, orders of
     magnitude slower.  Reassert the intended per-cell direct solve here, after
     the options have been read, so it is the default while still overridable by
     an explicit -ksp_type/-pc_type on the command line (which we honor by only
     forcing it when the user did not set those). */
  if(set->use_imex)
    PetscCall(rsf_IMEX_set_stage_solver(ts));
  /*
     compact slip-rate field output: build the per-group grids and write
     each group's static geometry once (rank 0 only).  n fault groups
     give n separate grids, written to rsf_geom.gGGG.dat.  The group
     structures and scratch are handed to the monitor context and freed
     in the finalize routine
  */
  HEADNODE
    if(set->field_enable){
      rsf_ngroup = rsf_build_groups(medium,fault,&rsf_groups);
      rsf_vbuf = (double *)malloc((size_t)n*sizeof(double));
      if((rsf_ngroup < 1)||(!rsf_groups)||(!rsf_vbuf)){
	fprintf(stderr,"%s: field-output setup failed, disabling field output\n",argv[0]);
	if(rsf_vbuf){
	  free(rsf_vbuf);
	  rsf_vbuf=NULL;
	}
	rsf_free_groups(rsf_groups,rsf_ngroup);
	rsf_groups=NULL;
	rsf_ngroup=0;
	set->field_enable = PETSC_FALSE;
      }else{
	for(ii=0;ii < rsf_ngroup;ii++){
	  snprintf(geom_file,STRLEN,"rsf_geom.g%03d.dat",rsf_groups[ii].id);
	  rsf_write_group_geometry(rsf_groups+ii,fault,sigma_init,geom_file);
	}
	fprintf(stderr,"%s: field output on, %i fault group(s), one frame every %i accepted steps\n",
		argv[0],rsf_ngroup,set->field_step_interval);
      }
    }
  
  /* 
     set up the change/time triggered state monitor, the periodic
     field output, and the velocity threshold event tracker,
     cf. hmatrix_test/ode_solve_test.c
  */
  /* checkpoint/restart options; state travels entirely in the solution
     vector, see rsf_write_checkpoint in rsf_output.c */
  strcpy(ckpt_file,"rsf_checkpoint.bin");
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-rsf_checkpoint",&ckpt_every,NULL));
  {
    PetscReal ckpt_wall = 0.0;
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_checkpoint_wall",&ckpt_wall,NULL));
    uc->ckpt_wall = ckpt_wall;
    PetscCall(PetscTime(&uc->ckpt_last_wtime));
  }
  {
    /* SEAS-style per-station time series */
    char stat_file[300];
    PetscBool have_stat = PETSC_FALSE;
    PetscReal stat_dt_yr = 0.1, stat_vd = 1e-6;
    uc->nstat = 0;
    PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_stations",stat_file,
				    sizeof(stat_file),&have_stat));
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_station_dt_yr",&stat_dt_yr,NULL));
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_station_vdense",&stat_vd,NULL));
    if(have_stat){
      FILE *fs = fopen(stat_file,"r");
      char lbuf[256],nm[64];
      int ic;
      PetscBool is_rst = PETSC_FALSE;
      PetscCall(PetscOptionsHasName(NULL,NULL,"-rsf_restart",&is_rst));
      if(!fs)
	SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_FILE_OPEN,
		"rsf_solve: cannot open station file %s",stat_file);
      uc->stat_cell = NULL; uc->stat_name = NULL;
      while(fgets(lbuf,sizeof(lbuf),fs)){
	if(lbuf[0] == '#')continue;
	if(sscanf(lbuf,"%63s %d",nm,&ic) == 2){
	  uc->stat_cell = (int *)realloc(uc->stat_cell,(uc->nstat+1)*sizeof(int));
	  uc->stat_name = (char **)realloc(uc->stat_name,(uc->nstat+1)*sizeof(char *));
	  uc->stat_cell[uc->nstat] = ic;
	  uc->stat_name[uc->nstat] = strdup(nm);
	  uc->nstat++;
	}
      }
      fclose(fs);
      uc->stat_dt = stat_dt_yr * SEC_PER_YEAR;
      uc->stat_vdense = stat_vd;
      uc->stat_f = (FILE **)calloc(uc->nstat,sizeof(FILE *));
      uc->stat_last = (PetscReal *)malloc(uc->nstat*sizeof(PetscReal));
      for(i=0;i < uc->nstat;i++){
	uc->stat_last[i] = -1e300;
	if((uc->stat_cell[i] >= medium->rs) && (uc->stat_cell[i] < medium->re)){
	  char fn[128];
	  snprintf(fn,sizeof(fn),"fltst_%s.dat",uc->stat_name[i]);
	  uc->stat_f[i] = fopen(fn,(is_rst)?("a"):("w"));
	  if(!is_rst)
	    fprintf(uc->stat_f[i],"# station %s cell %d: t[s] slip[m] log10(|v|[m/s]) tau[MPa] sigma[MPa] log10(theta[s])\n",
		    uc->stat_name[i],uc->stat_cell[i]);
	  else
	    fprintf(uc->stat_f[i],"# restarted\n");
	}
      }
      HEADNODE
	fprintf(stderr,"%s: station time series for %d stations (dt %g yr, vdense %g m/s)\n",
		argv[0],uc->nstat,(double)stat_dt_yr,(double)stat_vd);
    }
  }
  PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_checkpoint_file",ckpt_file,300,NULL));
  PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_restart",restart_file,300,&have_restart));
  uc->ckpt_every = ckpt_every;
  uc->ckpt_step0 = 0;
  uc->step_offset = 0;
  strcpy(uc->ckpt_file,ckpt_file);
  uc->restarted = have_restart;
  uc->ckpt_dim = rsf->dim;
  uc->ckpt_slip_mode = rsf->slip_mode;
  uc->ckpt_law = rsf->state_law;
  uc->ckpt_pending = PETSC_FALSE;
  /*
     on a restart, load the checkpoint BEFORE the monitor, event tracker
     and catalog are initialised, so that they start from the restored
     state and time rather than from the fresh initial condition: the
     tracker's slipping flag, the seeded-event snapshot and the first
     monitor sample all derive from x and t here.  The TS itself is
     told about the restored time and step size further down.
  */
  uc->par = par;		/* rsf_read_checkpoint needs it; rsf_init_monitor_and_event sets it again */
  if(have_restart){
    PetscCall(rsf_read_checkpoint(restart_file,x,uc,&restart_t,&restart_dt,&restart_step));
    t_start = restart_t;
  }else{
    t_start = medium->time;
  }
  /* set up monitoring */
  PetscCall(rsf_init_monitor_and_event(uc,par,dt_monitor,adx_monitor,rdx_monitor,
				       monitor_tmin,event_tmin,vel_event,vel_event_hyst,
				       track_events,t_start,x,vel_init,
				       set->field_enable,set->field_step_interval,set->field_tmin,
				       rsf_groups,rsf_ngroup,rsf_vbuf,
				       set->monitor_by_group));
  /* SEAS catalog, rupture-time, slip-budget; reads x0 for the seeded event */
  PetscCall(rsf_init_catalog(uc,par,set,shear_modulus_si,rsf->vpl,x,t_start));
  if(rsf->ve_np > 0)		/* accepted-step h update, before output */
    PetscCall(TSMonitorSet(ts,rsf_ve_monitor,(void *)par,NULL));
  if(rsf->fd)			/* fully dynamic extension: accepted-step record for the history seeding */
    PetscCall(TSMonitorSet(ts,rsf_fd_monitor,(void *)par,NULL));
  PetscCall(TSMonitorSet(ts,rsf_TS_Monitor,(void *)uc,NULL));
  /* TS events: slot 0 the slip-rate crossing tracker (-track_events), the
     next slot the fully dynamic switch (-fd_mode), whose post-event callback
     runs the dynamic phase and replaces the solution; the event route is the
     one PETSc supports for discontinuous changes */
  uc->vel_event_index = track_events ? 0 : -1;
  uc->fd_event_index = rsf->fd ? (track_events ? 1 : 0) : -1;
  nevents_ts = (track_events ? 1 : 0) + (rsf->fd ? 1 : 0);
  if(nevents_ts > 0){
    if(!track_events) event_direction[0] = 1;	/* only the FD switch: upward crossing */
    PetscCall(TSSetEventHandler(ts,nevents_ts,event_direction,event_terminate,
				rsf_event_function,rsf_post_event,(void *)uc));
    /* locate the crossing to within 0.01 in log10(v) */
    PetscCall(TSSetEventTolerances(ts,1e-2,NULL));
  }
  /* 
     single TSSolve to the stop time

     NOTE: do NOT chop the integration into output intervals with
     repeated TSSolve calls and TS_EXACTFINALTIME_INTERPOLATE - each
     restart resumes from the interpolated rather than the true
     trajectory state, which introduces a systematic, tolerance-
     independent drift (verified against a reference integration);
     all output is instead handled in the monitor at accepted steps
     and by the event handler
  */
  PetscCall(TSSetMaxTime(ts,medium->stop_time));
  if(have_restart){		/* checkpoint already loaded above */
    PetscCall(TSSetTime(ts,restart_t));
    PetscCall(TSSetTimeStep(ts,restart_dt));
    /*
       do NOT hand the restored step count to PETSc.  TSSolve initialises
       the event handler (fvalue_prev, fsign_prev, ptime_prev of the
       velocity-threshold event) only when ts->steps == 0; with a nonzero
       step number those fields keep their PetscMalloc contents, and the
       first step after a restart then sees a spurious sign change against
       garbage, rolls back, and hands the step-size controller a bracket
       based on ptime_prev = 0.  Observed as an unrecoverable domain-check
       rejection storm (dt -> nan) on roughly two of three restarts taken
       mid-event, and as 25-30 rejections per accepted step otherwise.
       PETSc's counter therefore starts at 0 here and the absolute step is
       carried as an offset for the monitor and checkpoint bookkeeping;
       -ts_max_steps counts steps of THIS run.
    */
    uc->step_offset = restart_step;
    uc->ckpt_step0 = 0;
    HEADNODE
      fprintf(stderr,"%s: restart: absolute step %ld carried as an offset; -ts_max_steps counts steps of this run\n",
	      argv[0],(long)restart_step);
    if(restart_t >= medium->stop_time - 1.0){
      /* the checkpoint is already at (or past) the requested stop
	 time: the run is complete, and there is nothing to integrate.
	 skip TSSolve entirely rather than handing it a max time behind
	 its clock (harmless on some PETSc versions, an infinite stall
	 on others), and leave the checkpoint and output files untouched */
      restart_done = PETSC_TRUE;
      HEADNODE
	fprintf(stderr,"%s: restart: checkpoint t %.6f yr >= stop time %g yr, run already complete, nothing to do\n",
		argv[0],restart_t/SEC_PER_YEAR,medium->stop_time/SEC_PER_YEAR);
    }
  }
  if(rsf->ve_np > 0){
    /* h clock and slip reference at the (possibly restarted) start
       state; on restart the h states themselves were loaded by
       rsf_read_checkpoint */
    PetscReal tstart;
    const PetscScalar *xr;
    PetscScalar *sp;
    PetscCall(TSGetTime(ts,&tstart));
    if(!have_restart)
      rsf->ve_t0 = tstart;
    PetscCall(VecGetArrayRead(x,&xr));
    PetscCall(VecGetArray(rsf->ve_slip_prev,&sp));
    for(i=medium->rs,j=i*rsf->dim;i < medium->re;i++,j+=rsf->dim)
      sp[i-medium->rs] = xr[j-medium->rs*rsf->dim+3];
    PetscCall(VecRestoreArray(rsf->ve_slip_prev,&sp));
    PetscCall(VecRestoreArrayRead(x,&xr));
  }
  if(rsf->fd && rsf->two_state)
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
	    "-rsf_two_state is not implemented for the fully dynamic phases (-fd_mode)");
  if(rsf->fd && rsf->calc_sigma_dot && (!rsf->sigma_dot_interact))
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
	    "-sigma_dot_interact 0 is not implemented for the fully dynamic phases (-fd_mode)");
  if(rsf->calc_sigma_dot && (!rsf->sigma_dot_interact))
    HEADNODE
      fprintf(stderr,"%s: normal stress evolves from the loading rates only (-sigma_dot_interact 0)\n",argv[0]);
  if(!restart_done){
    if(rsf->fd){		/* first or restarted state already above the FD switch threshold */
      PetscCall(rsf_fd_initial(ts,par,x,have_restart));
      if(rsf->fd->nphase > 0)
	PetscCall(rsf_track_after_phase(ts,uc,x));
    }
    PetscCall(TSSolve(ts, x));
    if(ckpt_every > 0)
      PetscCall(rsf_write_checkpoint(ts,x,uc));
  }
  PetscCall(TSGetSolveTime(ts,&(medium->time)));
  PetscCall(rsf_finalize_monitor_and_event(uc));
  PetscCall(rsf_finalize_catalog(uc));
  
  /*View information about the time-stepping method and the solution at the end time.*/
  PetscCall(TSView(ts, PETSC_VIEWER_STDOUT_WORLD));

  PetscCall(MatDestroy(&medium->Is));
  
  PetscCall(VecDestroy(&rsf->vel));
  PetscCall(VecDestroy(&rsf->tau_dot));
  if(rsf->calc_sigma_dot){
    PetscCall(MatDestroy(&medium->In));
    PetscCall(VecDestroy(&rsf->sigma_dot));
  }
  PetscCall(VecDestroy(&x));
  PetscCall(VecDestroy(&vatol));

  /*  */
  if(Jimex)
    PetscCall(MatDestroy(&Jimex));
  PetscCall(rsf_fd_finalize(par));
  PetscCall(TSDestroy(&ts)); 
  PetscFunctionReturn(PETSC_SUCCESS);
}


/* 
   event function, cf. myEventFunction in ode_solve_test.c: locate
   crossings of the maximum slip velocity through the vel_event
   threshold (in log space); evaluated collectively
*/
PetscErrorCode rsf_event_function(TS ts,PetscReal t,Vec X,PetscScalar *fvalue,void *ctx)
{
  const PetscScalar *x;
  struct rsf_out_ctx *uc;
  struct med *medium;struct flt *fault;struct rsf_vars *rsf;
  PetscInt i,j;
  PetscReal v,lvmax,gvmax,d1,d2,d3;
  PetscFunctionBeginUser;
  uc = (struct rsf_out_ctx *)ctx;
  medium = uc->par->medium;
  rsf = medium->rsf;
  fault = uc->par->fault;
  lvmax = 0.0;
  PetscCall(VecGetArrayRead(X,&x));
  for (i = medium->rs, j=0; i < medium->re; i++, j+=rsf->dim) {
    v = fabs(vel_from_rsf(x[j+1],x[j+2],x[j],fault[i].mu_sa,rsf->v0,&d1,&d2,&d3,medium));
    if(v > lvmax)lvmax = v;
  }
  PetscCall(VecRestoreArrayRead(X,&x));
  PetscCallMPI(MPI_Allreduce(&lvmax,&gvmax,1,MPIU_REAL,MPI_MAX,PETSC_COMM_WORLD));
  /* hysteresis: once slipping, arrest only below vel_event * hyst,
     which debounces phantom crossings from dense-output oscillation
     through the near-singular coseismic acceleration */
  if(uc->vel_event_index >= 0)
    fvalue[uc->vel_event_index] = log10((gvmax > 1e-300)?(gvmax):(1e-300)) -
      log10(uc->vel_event * ((uc->slipping)?(uc->vel_event_hyst):(1.0)));
  if(uc->fd_event_index >= 0)	/* fully dynamic switch, rsf_fd.c */
    fvalue[uc->fd_event_index] = log10((gvmax > 1e-300)?(gvmax):(1e-300)) - log10(rsf->fd->vsw_eff);
  PetscFunctionReturn(PETSC_SUCCESS);
}


#endif
