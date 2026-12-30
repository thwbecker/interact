#include "interact.h"
#include "properties.h"
#ifdef USE_PETSC
#include "petsc_prototypes.h"
#include "rsf.h"

static void init_medium_rsf(struct med *medium)
{
  struct rsf_vars *rsf;
  /* the rsf parameter block hangs off medium and is allocated here,
     before any field is set; medium itself was calloc-ed in main */
  medium->rsf = (struct rsf_vars *)calloc(1,sizeof(struct rsf_vars));
  if(!medium->rsf){
    fprintf(stderr,"init_medium_rsf: rsf_vars allocation failed\n");
    exit(-1);
  }
  rsf = medium->rsf;
  /* 
     default frictional and loading parameters, can be overridden via
     options below; defaults follow the SEAS BP1 benchmark / HBI
     conventions where applicable
  */
  rsf->f0  = RSF_DEFAULT_FRICTION; 		/* f_0 reference friction */
  rsf->dc = RSF_DEFAULT_DC;		/* D_c [m] */
  rsf->vpl = RSF_DEFAULT_VPL;		/* plate motion [m/s] */
  rsf->v0 =  RSF_DEFAULT_V0;		/* reference speed [m/s] (HBI: vref) */
  /*  */
  rsf->calc_sigma_dot = FALSE; /* compute normal stress change? */
  rsf->sigma_dot_interact = PETSC_TRUE; /* ... including from fault slip? */
  /* optional per-cell D_c [m] (geometry order); NULL => use uniform
   rsf->dc.  Used for the BP5 nucleation patch (reduced D_RS) and
   read in the RHS, so it lives at file scope alongside the statics above */
  rsf->dc_vec = NULL;
  rsf->law_vec = NULL;		/* evolution law per patch, NULL: state_law */
  /* optional per-cell initial normal stress sigma0 [Pa] (geometry order);
     NULL => uniform sigma_init.  Read in the driver alongside dc_vec */
  rsf->sigma_vec = NULL;
  /* slip direction: 0 = strike (default, unchanged), 1 = dip (thrust), 4 = rake specified
     fault).  Parsed below as -rsf_slip_mode */
  rsf->slip_mode = STRIKE;
  /* 
   parameters for optional normal stress limiter, cf. HBI limitsigma
   (file scope since they are only used by the driver and RHS here) 
  */
  rsf->limit_sigma = PETSC_FALSE;
  rsf->state_law = RSF_AGING_LAW;  /* 1 aging (default), 2 slip law 3 PRZ 4: Sato 5: Tullis */

  rsf->vmin_state = 1e-16;         /* |v| floor in the slip law's ln(|v|/v0) */

  /* fixed constants of the two gated laws, at the values of the MATLAB reference
     implementation (Omega threshold 0.01, and Vc = v0/100). Not exposed as
     options for now; edit here if they need to change */
  rsf->sato_beta = 1e-2;
  rsf->domain_check_max_reject = 5000;
  rsf->domain_check_vmax = 0.0;
  rsf->domain_check_nreject = 0;
  rsf->kt_vc     = -1.0;		/* set from v0 below, after -v0 has been read */
  rsf->min_sigma = 1e6;
  rsf->max_sigma = 300e6; /* Pa */
  rsf->sigma_floor = 1e6; /* Pa, with -calc_sigma_dot */
  rsf->nfloor_qd = rsf->nfloor_fd = 0;

  rsf->two_state = PETSC_FALSE;	/* second state variable off */
  rsf->b2 = 0.0;
  rsf->dc2 = 0.0;
  rsf->dim = 4;/* psi,tau,sigma,u(slip) per patch; 5 with -rsf_two_state */
}
/*
  print a grouped summary of the rsf_solve command-line options and a few
  relevant PETSc options, then the caller exits.  triggered by -h.  kept here
  next to rsf_get_settings so the two stay in step: when an option is added to
  the parser above, add its line here too.  defaults shown match the values set
  in init_medium_rsf and rsf_get_settings.
*/
static void rsf_print_help(const char *prog)
{
  fprintf(stderr,"\n");
  fprintf(stderr,"rsf_solve: quasi-dynamic rate-and-state earthquake-cycle solver (PETSc TS),\n");
  fprintf(stderr,"           optionally visco-elastic (-ve_mode) or fully dynamic in coseismic phases (-fd_mode)\n");
  fprintf(stderr,"usage: %s [options]   (Petsc options can  also be placed in petsc_settings.yaml)\n",prog);
  fprintf(stderr,"\n");

  fprintf(stderr,"geometry and input files\n");
  fprintf(stderr,"  -geom_file <file>       fault geometry, one patch per row (default %s)\n",GEOMETRY_FILE);
  fprintf(stderr,"  -full_space <bool>      whole-space 3D or horizontal 2D Green functions (default 0 = half space/plane)\n");
  fprintf(stderr,"  -tv <int>               triangular patch evaluation mode (default 0)\n");
  fprintf(stderr,"\n");

  fprintf(stderr,"elastic and rate-and-state parameters\n");
  fprintf(stderr,"  -shear_modulus <Pa>     shear modulus G (default %.4e)\n",RSF_SHEAR_MODULUS_DEF);
  fprintf(stderr,"  -s_wave_speed <m/s>     shear wave speed c_s, sets radiation damping eta = G/(2 c_s)\n");
  fprintf(stderr,"                          (default %.4e; note smaller c_s means MORE damping)\n",
	  RSF_S_WAVE_SPEED_DEF);
  fprintf(stderr,"  -rd_fac <fac>           scale the radiation damping coefficient (default 1;\n");
  fprintf(stderr,"                          0 switches damping off, i.e. the c_s -> infinity limit;\n");
  fprintf(stderr,"                          caution: without damping the quasi-dynamic coseismic\n");
  fprintf(stderr,"                          phase is unregularized and integrators will fail at\n");
  fprintf(stderr,"                          instabilities; > 1 gives enhanced damping)\n");
  fprintf(stderr,"  -f0 <val>               reference friction f0 (default %g)\n",RSF_DEFAULT_FRICTION);
  fprintf(stderr,"  -dc <m>                 characteristic slip distance D_c (default %g)\n",RSF_DEFAULT_DC);
  fprintf(stderr,"  -v0 <m/s>               reference velocity (default %.2e)\n",RSF_DEFAULT_V0);
  fprintf(stderr,"  -vpl <m/s>              plate loading rate (default %.2e)\n",RSF_DEFAULT_VPL);
  fprintf(stderr,"  -rsf_slip_mode <%i|%i|%i>  slip direction: %i strike (default), %i dip (thrust), %i (rake)\n",
	  STRIKE,DIP,RAKE,STRIKE,DIP,RAKE);
  fprintf(stderr,"                          if mode is rake, will read rake angles from %s\n",FAULT_RAKE_FILE);
  fprintf(stderr,"\n");

  fprintf(stderr,"initial conditions and loading\n");
  fprintf(stderr,"  -sigma_init <Pa>        uniform initial normal stress (default %.2e)\n",
	  RSF_DEFAULT_NORMAL_STRESS);
  fprintf(stderr,"  -tau_init <Pa>          uniform initial shear stress (default f0*sigma_init + eta*vel_init)\n");
  fprintf(stderr,"  -vel_init <m/s>         uniform initial slip rate (default vpl)\n");
  fprintf(stderr,"  -rand_amp <val>         random initial-state multiplier amplitude (default 0)\n");

  fprintf(stderr,"  -rsf_file <file>        per-cell a b friction parameters (default %s)\n",RSF_PAR_FILE);
  fprintf(stderr,"  -rsf_ic_file <file>     per-cell initial tau[Pa] vel[m/s]; overrides uniform IC\n");
  fprintf(stderr,"  -rsf_dc_file <file>     per-cell D_c[m]; overrides uniform -dc\n");
  fprintf(stderr,"  -state_law_file <file>  per-cell state evolution law (integers as for -state_law, which it overrides);\n");
  fprintf(stderr,"                          not with -rsf_two_state or -fd_mode\n");
  fprintf(stderr,"  -rsf_sigma_file <file>  per-cell initial sigma0[Pa]; overrides uniform -sigma_init\n");
  
  fprintf(stderr,"  -rsf_vpl_file <f>       per-patch plate rate [m/s], one value per patch, replacing\n");
  fprintf(stderr,"                          the uniform -vpl in the backslip loading products\n");
  fprintf(stderr,"  -rsf_stress_rate_file <f> per-patch additive loading rates, two columns\n");
  fprintf(stderr,"                          tau_dot sigma_dot [Pa/s] (sigma_dot ignored unless\n");
  fprintf(stderr,"                          -calc_sigma_dot), e.g. from an external flow model\n");
  fprintf(stderr,"\n");
  
  fprintf(stderr,"normal-stress evolution and limiter (for dip slip / nonplanar faults)\n");
  fprintf(stderr,"  -calc_sigma_dot <bool>  evolve normal stress via the In matrix (default 0 = off)\n");
  fprintf(stderr,"  -sigma_dot_interact <bool> with -calc_sigma_dot: 1 (default) include the normal stress\n");
  fprintf(stderr,"                          change from slip on the faults; 0 evolve sigma from the loading\n");
  fprintf(stderr,"                          rates only (backslip, -rsf_stress_rate_file); not with -fd_mode\n");
  fprintf(stderr,"  -limit_sigma <bool>     clamp sigma to [min,max], as HBI limitsigma (default 0)\n");
  fprintf(stderr,"  -min_sigma <Pa>         limiter floor (default 1e6)\n");
  fprintf(stderr,"  -max_sigma <Pa>         limiter ceiling (default 300e6)\n");
  fprintf(stderr,"  -rsf_debug_domain       print the elements that fail the state domain check (diagnosis)\n");
  fprintf(stderr,"  -sigma_floor <Pa>       with -calc_sigma_dot: sigma does not decrease below this (QD and fully\n");
  fprintf(stderr,"                          2-D dynamic phases; opening is not modelled; 3-D dynamic phases clip at 0\n");
  fprintf(stderr,"                          instead); a cell that starts lower keeps its value; elements at the floor are\n");
  fprintf(stderr,"                          counted and reported (default 1e6, 0 switches it off)\n");

  fprintf(stderr,"\n");

  fprintf(stderr,"state evolution\n");
  fprintf(stderr,"  -state_law n            state evolution law: %i aging (default), %i slip, %i PRZ,\n",
	  RSF_AGING_LAW,RSF_SLIP_LAW,RSF_PRZ_LAW);
  fprintf(stderr,"                          %i Sato-type, %i Kato and Tullis composite\n",RSF_SATO_LAW,RSF_KT_LAW);
  fprintf(stderr,"                          aging: d psi/dt = b/dc (v0 exp((f0-psi)/b) - |v|)\n");
  fprintf(stderr,"                          slip:  d psi/dt = -(|v|/dc) (psi - psi_ss)\n");
  fprintf(stderr,"                          with psi_ss = f0 - b ln(|v|/v0); both share this\n");
  fprintf(stderr,"                          steady state, i.e. f_ss = f0 + (a-b) ln(|v|/v0)\n");
  fprintf(stderr,"                          PRZ (Perrin, Rice and Zheng 1995), theta form\n");
  fprintf(stderr,"                          d theta/dt = 1/2 (1 - (|v| theta/dc)^2):\n");
  fprintf(stderr,"                          d psi/dt = b/(2 dc) (v0 exp((f0-psi)/b)\n");
  fprintf(stderr,"                                              - v^2/v0 exp((psi-f0)/b))\n");
  fprintf(stderr,"                          aging, slip and PRZ share psi_ss = f0 - b ln(|v|/v0)\n");
  fprintf(stderr,"                          and the same linearization: comparable at equal dc\n");
  fprintf(stderr,"                          Sato and Kato-Tullis are the slip law plus a\n");
  fprintf(stderr,"                          gated aging healing term, d theta/dt = gate\n");
  fprintf(stderr,"                          - Omega ln Omega, Omega = |v| theta/dc, with\n");
  fprintf(stderr,"                          gate = exp(-Omega/beta), beta = 1e-2      (Sato)\n");
  fprintf(stderr,"                          gate = exp(-|v|/Vc),     Vc   = v0/100    (Kato-Tullis)\n");
  fprintf(stderr,"                          beta and Vc are fixed in rsf_init.c for now. NOTE the\n");
  fprintf(stderr,"                          Kato-Tullis gate does not vanish at |v| << Vc, which\n");
  fprintf(stderr,"                          raises psi_ss there by b*W(1) = 0.567 b (its known\n");
  fprintf(stderr,"                          steady-state offset); Sato has no such shift\n");
  fprintf(stderr,"  -vmin_state <m/s>       |v| floor in the slip law's ln(|v|/v0) (default 1e-16)\n");
  fprintf(stderr,"  -rsf_two_state <bool>   second state variable (default 0): psi = f0 + phi1 + phi2,\n");
  fprintf(stderr,"                          phi_k = b_k ln(v0 theta_k/dc_k), both evolving with -state_law;\n");
  fprintf(stderr,"                          b_1, dc_1 are the usual b and dc, f_ss = f0 + (a-b-b2) ln(|v|/v0)\n");
  fprintf(stderr,"                          (Gu et al. 1984; Becker 2000). Not with -imex or -fd_mode\n");
  fprintf(stderr,"  -rsf_b2 <val>           b of the second state variable (uniform)\n");
  fprintf(stderr,"  -rsf_dc2 <m>            dc of the second state variable [m] (uniform)\n");
  fprintf(stderr,"\n");

  fprintf(stderr,"time stepping\n");
  fprintf(stderr,"  -rtol <val>             ODE relative tolerance (default 1e-4)\n");
  fprintf(stderr,"                          absolute tolerances for tau: %e sigma %e psi %e\n",
	  RSF_AERROR_TAU,RSF_AERROR_SIGMA, RSF_AERROR_PSI);
  fprintf(stderr,"  -atol_slip <m>          absolute tolerance for slip entries (default 1e-3)\n");
  fprintf(stderr,"  -atol_psi <val>         absolute tolerance for psi entries (default %e, i.e.\n",RSF_AERROR_PSI);
  fprintf(stderr,"                          pure relative control). raise to ~1e-3 to stop the error\n");
  fprintf(stderr,"                          norm from resolving the fast state relaxation at rupture\n");
  fprintf(stderr,"                          fronts (PRZ), where dt otherwise collapses to ~1e-10 s\n");
  fprintf(stderr,"  -dt_init <s>            initial step size (default 1)\n");
  fprintf(stderr,"  -dt_max <s>             maximum step size (default 1e10)\n");
  fprintf(stderr,"  -imex                   IMEX (ARKIMEX) integration: local state terms implicit,\n");
  fprintf(stderr,"                          stress transfer explicit; helps stiff laws (e.g. PRZ)\n");
  fprintf(stderr,"                          during coseismic phases (default off = explicit RK).\n");
  fprintf(stderr,"                          The stage solvers use the options prefix imex_ (e.g.\n");
  fprintf(stderr,"                          -imex_ksp_type); unprefixed ksp/pc/snes options,\n");
  fprintf(stderr,"                          including those from petsc_settings.yaml, do not\n");
  fprintf(stderr,"                          affect them.\n");
  fprintf(stderr,"  -stop_time_yr <yr>      integration stop time (default 3000)\n");
  fprintf(stderr,"  -domain_check_vmax <m/s> > 0: also reject trial states whose slip rate exceeds this\n");
  fprintf(stderr,"                          (e.g. 100; default 0, off). Without it an explicit step can accept\n");
  fprintf(stderr,"                          a state with an absurd slip rate whose derivative overflows\n");
  fprintf(stderr,"  -domain_check_max_reject <n>  abort after n CONSECUTIVE out-of-domain trial\n");
  fprintf(stderr,"                          steps (default 5000; <= 0 disables). Such rejection\n");
  fprintf(stderr,"                          storms bypass the PETSc rejection limits and can\n");
  fprintf(stderr,"                          otherwise grind a run indefinitely\n");

  fprintf(stderr,"\n");

  fprintf(stderr,"monitor and event detection\n");
  fprintf(stderr,"  -print_interval_yr <yr> averaged-property output cadence (default 0.1)\n");
  fprintf(stderr,"  -dt_monitor_yr <yr>     monitor cadence, also caps the step (default 5)\n");
  fprintf(stderr,"  -rdx_monitor <val>      relative state-change monitor trigger (default 1e-4)\n");
  fprintf(stderr,"  -adx_monitor <val>      absolute state-change trigger, <=0 off (default 0)\n");
  fprintf(stderr,"  -monitor_tmin_yr <yr>   suppress monitor output before this time (default 0)\n");

  fprintf(stderr,"  -track_events <bool>    locate slip-rate threshold crossings (default 1 = on)\n");
  fprintf(stderr,"  -vel_event <m/s>        event onset threshold (default 1e-3)\n");
  fprintf(stderr,"  -vel_event_hyst <val>   arrest at vel_event*hyst, debounces (default 0.5)\n");
  fprintf(stderr,"  -event_tmin_yr <yr>     suppress event output before this time (default 0)\n");
  fprintf(stderr,"\n");

  fprintf(stderr,"check pointing and restart\n");
  fprintf(stderr,"  -rsf_checkpoint <N>     write a restart checkpoint every N accepted steps and once\n");
  fprintf(stderr,"                          after a regular finish (0: off); previous kept as .prev.\n");
  fprintf(stderr,"                          No checkpoint is written while an event is in progress;\n");
  fprintf(stderr,"                          one that falls due then is written after the arrest\n");
  fprintf(stderr,"  -rsf_checkpoint_wall <s> also checkpoint every s seconds of wallclock (0 = off);\n");
  fprintf(stderr,"                          robust cadence for heavy runs where step counts vary\n");
  fprintf(stderr,"  -rsf_checkpoint_file <f> checkpoint file name (%s)\n",RSF_CHECKPOINT_FILE);
  fprintf(stderr,"  -rsf_restart <f>        restart from a checkpoint; outputs append with a marker.\n");
  fprintf(stderr,"                          Rows written after that checkpoint by the interrupted run\n");
  fprintf(stderr,"                          are not removed. -ts_max_steps counts steps of this run;\n");
  fprintf(stderr,"                          the monitor step column stays absolute\n");
  fprintf(stderr,"\n");
  
  fprintf(stderr,"optional outputs (all default off)\n");
  fprintf(stderr,"  -rsf_catalog            write %s (per-event slip, drop, M0, Mw)\n",RSF_CATALOG_FILE);
  fprintf(stderr,"  -rsf_rupture_time       write %s (first event front times)\n", RSF_RUPTURE_TIME_FILE);
  fprintf(stderr,"  -slip_budget            write %s (slip vs plate-rate reference)\n",RSF_SLIP_BUDGET_FILE);
  fprintf(stderr,"  -rupture_vth <m/s>      rupture-front threshold for the two above (default vel_event)\n");
  fprintf(stderr,"  -field_step_interval <n> slip-rate field frame every n accepted steps (0 = off)\n");
  fprintf(stderr,"  -field_tmin_yr <yr>     suppress field frames before this time (default 0)\n");
  fprintf(stderr,"  -field_stress           also write shear-stress frames rsf_tau.gGGG.NNNNNN.bin\n");
  fprintf(stderr,"                          ((x,y,tau[MPa]) triples, same cadence/frame ids)\n");
  fprintf(stderr,"  -field_slip             also write signed slip frames rsf_slip.gGGG.NNNNNN.bin\n");
  fprintf(stderr,"                          ((x,y,slip[m]); input for off-fault stress reconstruction)\n");
  fprintf(stderr,"  -slip_line_dt_yr <yr>   tmp_rsf slip-line snapshot cadence (default off)\n");
  fprintf(stderr,"  -rsf_monitor_by_group <bool> also write one monitor file per fault group (default 0);\n");
  fprintf(stderr,"                          with -rsf_catalog this also splits the event catalog by group\n");
  fprintf(stderr,"  -rsf_stations <file>    SEAS-style per-cell time series: file lines are NAME CELL_INDEX;\n");
  fprintf(stderr,"                          writes fltst_NAME.dat (t slip log10|v| tau sigma log10theta)\n");
  fprintf(stderr,"  -rsf_station_dt_yr <dt> station output interval when quiescent (default 0.1 yr)\n");
  fprintf(stderr,"  -rsf_station_vdense <v> station |v| above which every accepted step is written (default 1e-6)\n");
  fprintf(stderr,"  -rsf_series_file <f>    compact all-cell binary time series (training data): header int32\n");
  fprintf(stderr,"                          magic,ncell,nfield; records double t[s] + nfield float32[ncell] blocks\n");
  fprintf(stderr,"                          log10|v| tau[MPa] log10theta[s] slip[m] sigma[MPa], nfield 5\n");
  fprintf(stderr,"                          (6 with -rsf_two_state: theta of the first state variable,\n");
  fprintf(stderr,"                          then log10 theta2[s])\n");
  fprintf(stderr,"                          (with -rsf_restart the file is cut back to its complete\n");
  fprintf(stderr,"                          records up to the checkpoint time and continued)\n");
  fprintf(stderr,"  -rsf_series_dt_yr <dt>  series interval when quiescent (default 1 yr)\n");
  fprintf(stderr,"  -rsf_series_vdense <v>  max|v| above which every accepted step is written (default 1e-6)\n");
  fprintf(stderr,"  -rsf_series_stride <n>  every n-th accepted step while max|v| exceeds vdense (default 1)\n");
  fprintf(stderr,"  -rsf_series_mode <m>    0: records by -rsf_series_dt_yr, -rsf_series_vdense and\n");
  fprintf(stderr,"                          -rsf_series_stride (default)\n");
  fprintf(stderr,"                          1: change based, at the first accepted step at which some cell's\n");
  fprintf(stderr,"                          log10|v| changed by dlogv, or tau or sigma by dstress, since the\n");
  fprintf(stderr,"                          last record, or dtmax has passed\n");
  fprintf(stderr,"  -rsf_series_dlogv <d>   mode 1: log10|v| change threshold (default 0.1)\n");
  fprintf(stderr,"  -rsf_series_dstress <d> mode 1: tau and sigma change threshold [MPa] (default 0.1)\n");
  fprintf(stderr,"  -rsf_series_dtmax_yr <dt> mode 1: maximum record interval (default 5 yr)\n");
  fprintf(stderr,"  -rsf_series_final <bool> also record the final accepted step (default 0)\n");
  fprintf(stderr,"\n");

  fprintf(stderr,"visco-elastic medium (rudimentary; details in src/rsf_solve/rsf_ve.c)\n");
  fprintf(stderr,"  -ve_mode <1|2|3>        switch on hereditary (Prony) stressing: 1 uniform Maxwell\n");
  fprintf(stderr,"                          medium (2-D antiplane only, single exponential), 2 elastic\n");
  fprintf(stderr,"                          plate over Maxwell half space (2-D antiplane), 3 external\n");
  fprintf(stderr,"                          kernel from -ve_prony_file (default off, elastic)\n");
  fprintf(stderr,"  -ve_tmaxwell_yr <yr>    Maxwell time of the relaxing medium\n");
  fprintf(stderr,"  -ve_plate_h <m>         elastic plate thickness (mode 2)\n");
  fprintf(stderr,"  -ve_g2fac <f>           substrate/plate rigidity ratio (mode 2, default 1)\n");
  fprintf(stderr,"  -ve_np <n>              exponential terms (mode 2, default 6, max 6)\n");
  fprintf(stderr,"  -ve_prony_file <f>      mode 3 kernel file (shared relaxation times, per-pair\n");
  fprintf(stderr,"                          amplitudes, K0 block checked against Is)\n");
  fprintf(stderr,"  -ve_prony_k0tol <t>     mode 3 K0 consistency tolerance (default 0.05, abort at 5x)\n");
  fprintf(stderr,"  -ve_h_init <0|1>        memory states start at the backslip steady state (1,\n");
  fprintf(stderr,"                          default) or at zero (0, virgin medium)\n");
  fprintf(stderr,"  -ve_h_stage <0|1>       stage-consistent sink forcing (1, default) or frozen (0)\n");
  fprintf(stderr,"                          Not combined with -fd_mode; checkpoints are not\n");
  fprintf(stderr,"                          interchangeable between elastic and VE runs\n");
  fprintf(stderr,"\n");
  fprintf(stderr,"fully dynamic coseismic phases (details in rsf_solve_fd.md; defaults are the recommended settings)\n");
  fprintf(stderr,"  -fd_mode <0|1|-1>       1: coseismic phases with inertia and waves (space-time boundary integral:\n");
  fprintf(stderr,"                          static operators plus a hereditary correction), QD in between; -1: only\n");
  fprintf(stderr,"                          report the switch crossings; 0: off (default; QD runs bit-identical)\n");
  fprintf(stderr,"                          2-D: in-plane or antiplane, whole or half plane (in-plane half plane by\n");
  fprintf(stderr,"                          exact reflected-wave tables), straight or polyline segments; 3-D: planar\n");
  fprintf(stderr,"                          faults of squares, several planes, free surface by mirror, opening layer or\n");
  fprintf(stderr,"                          virtual surface. Aging law, 2-D also slip law; not with -ve_mode or -rsf_two_state.\n");
  fprintf(stderr,"                          MPI ranks and OpenMP threads (tables and history products)\n");
  fprintf(stderr," switching between QD and FD\n");
  fprintf(stderr,"  -fd_vsw <m/s>           switch QD -> FD when the max slip rate exceeds this (default 1e-3)\n");
  fprintf(stderr,"  -fd_vback <m/s>         FD -> QD after the max slip rate stayed below this for one window (1e-4)\n");
  fprintf(stderr,"  -fd_back_eps <f>        > 0: FD -> QD instead once every slip rate changed by less than this\n");
  fprintf(stderr,"                          fraction over one window (quasi-steady; 0 = off, recommended 0.05 in 3-D)\n");
  fprintf(stderr,"  -fd_back_vmax <m/s>     largest slip rate allowed at that hand-back (default vsw/2)\n");
  fprintf(stderr,"  -fd_back_dyn <Pa>       3-D: FD -> QD once the FD traction equals the QD one to within this for\n");
  fprintf(stderr,"                          -fd_back_nwin steps (default 10) and max v < vsw (3-D default 1e4, 2-D off)\n");
  fprintf(stderr,"  -fd_reentry <f>         after a phase, the next opens only above f vsw until the peak rate has\n");
  fprintf(stderr,"                          fallen below -fd_vback (3-D default 10, 2-D 1)\n");
  fprintf(stderr,"  -fd_dt_restart <s>      first QD step after a phase (default 1e-2 in 3-D; 2-D: the step before the phase\n");
  fprintf(stderr,"                          unless this is given)\n");
  fprintf(stderr," time marching\n");
  fprintf(stderr,"  -fd_cfl <f>             c_s dt / dx of the fine step (default 0.52 in-plane, 0.5 otherwise)\n");
  fprintf(stderr,"  -fd_nl <0|1>            1: second-order marching (Noda, Sato and Kurihara 2020; default);\n");
  fprintf(stderr,"                          0: the earlier first-order scheme\n");
  fprintf(stderr,"  -fd_xi <f>              variable step dt <= xi D_c / max v (default 0.25)\n");
  fprintf(stderr,"  -fd_kmax <n>            longest step in fine steps, a power of two (default 64)\n");
  fprintf(stderr,"  -fd_coarse <0|1>        long steps start at multiples of kmax and the history over aligned blocks\n");
  fprintf(stderr,"                          is summed with block kernels (exact, kmax times cheaper; default 1)\n");
  fprintf(stderr,"  -fd_kmax3 <0|1>         3-D: allow steps of several substeps (experimental; default 0)\n");
  fprintf(stderr," history window and 2-D tables\n");
  fprintf(stderr,"  -fd_tol <f>             window tolerance: an entry's window ends where its lag increments stay\n");
  fprintf(stderr,"                          below f times its static envelope (default 1e-2; in-plane half plane 1e-3;\n");
  fprintf(stderr,"                          in-plane whole plane, pairs not parallel, e.g. curved: 1e-4)\n");
  fprintf(stderr,"  -fd_hp_keep <0|1>       in-plane half plane: keep every lag of the reflected window whatever\n");
  fprintf(stderr,"                          -fd_tol (default 1; 0 cuts them, too much slip on dipping faults)\n");
  fprintf(stderr,"  -fd_tail <0|1>          in-plane dense tables: the increments beyond each window, with the\n");
  fprintf(stderr,"                          large-time series to infinity, are added to its last kept lag (default 1;\n");
  fprintf(stderr,"                          0 drops them, which made half-plane events 10 to 20 percent too small)\n");
  fprintf(stderr,"  -fd_lmax <n>            cap on the window in fine steps (default 0 = none; in-plane with -fd_tail 1 not below\n");
  fprintf(stderr,"                          10 S times over the largest distance on the faults)\n");
  fprintf(stderr,"  -fd_ctol <f>            compression tolerance of the dense tables, relative to each entry's\n");
  fprintf(stderr,"                          envelope (default 1e-5 fd_tol, 1e-7 without -fd_tol; 0 = no compression)\n");
  fprintf(stderr,"  -fd_conv <0|2>          history convolution: 0 direct sum, 2 hybrid partitioned FFT (default;\n");
  fprintf(stderr,"                          about 3x the memory of 0, results the same to roundoff)\n");
  fprintf(stderr,"  -fd_conv_block <n>      partition length of -fd_conv 2, a power of two (default 0 = automatic)\n");
  fprintf(stderr,"  -fd_gate_tol <f>        tolerance of the tables' statics against Is/In (default 0.05; abort at 5x)\n");
  fprintf(stderr,"  -fd_length_scale <m>    geometry unit in metres (default 1)\n");
  fprintf(stderr,"  -fd_no_poly             2-D: keep straight runs; do not join short runs into polylines\n");
  fprintf(stderr," free surface, 2-D in-plane half plane (reflected-wave tables)\n");
  fprintf(stderr,"  -fd_hp_method <cdh|dwn> Cagniard-de Hoop (default, exact samples) or discrete wavenumbers\n");
  fprintf(stderr,"  -fd_hpdwn_win <f>       reflected window in S times along the longest image path (default 1.5)\n");
  fprintf(stderr,"  -fd_hp_mem <bytes>      memory for one block of receiver rows' reflected series, per rank\n");
  fprintf(stderr,"                          (0: a quarter of the memory divided by the ranks on the machine)\n");
  fprintf(stderr," free surface, 3-D half space\n");
  fprintf(stderr,"  -fd_layer <n>           vertical strike-slip fault reaching the surface: complete the mirror image\n");
  fprintf(stderr,"                          with opening elements on the surface, +-n fault elements across the trace\n");
  fprintf(stderr,"                          (default 0: mirror only); -fd_layer_m <m> elements of dx/m (2);\n");
  fprintf(stderr,"                          -fd_layer_margin <n> beyond the fault ends (default: as -fd_layer)\n");
  fprintf(stderr,"  -fd_surface <0|1>       a planar fault of any dip (1 also for a vertical strike-slip fault): full\n");
  fprintf(stderr,"                          virtual free surface, three unknowns per surface element; normal-stress\n");
  fprintf(stderr,"                          changes need -calc_sigma_dot. -fd_surface_m <m> elements of dx/m (4),\n");
  fprintf(stderr,"                          -fd_surface_ext <n> margin in fault elements (the fault width),\n");
  fprintf(stderr,"                          -fd_surface_grade <0|1> rows graded by distance (1), -fd_surface_extend <n>\n");
  fprintf(stderr,"                          rows continuing the plane above the surface, -fd_surface_band <m> width\n");
  fprintf(stderr,"                          of the surface across the strike (the plane's depth extent)\n");
  fprintf(stderr,"  -fd_hs_static <0|1>     any geometry: whole-space dynamics with the exact half-space statics (no\n");
  fprintf(stderr,"                          reflected waves; default 0)\n");
  fprintf(stderr," output and safeguards\n");
  fprintf(stderr,"  -fd_stations i,j,...    patch indices written during each phase to fd_phase_<n>_st<i>.dat\n");
  fprintf(stderr,"                          (t, slip, slip rate, shear stress, max slip rate, substeps); the final\n");
  fprintf(stderr,"                          slip of each phase goes to fd_phase_<n>_slip.dat\n");
  fprintf(stderr,"  -fd_vmax_abort <m/s>    stop a 2-D phase when a slip rate is non-finite or above this (1e3)\n");
  fprintf(stderr,"  -fd_max_steps <n>       abort a phase after this many steps (default 2e6)\n");
  fprintf(stderr,"\n");
  fprintf(stderr,"fully dynamic phases: development, checks and diagnostics (not needed for production runs)\n");
  fprintf(stderr,"  -fd_profile <0|1>       time the history, static, solve and push parts of each phase\n");
  fprintf(stderr,"  -fd_verbose <0|1>       table set-up details (DWN blocks and frequencies)\n");
  fprintf(stderr,"  -fd_et <f>              collocation offset in steps (default 1, end of step; first-order scheme)\n");
  fprintf(stderr,"  -fd_reorder <0|1>       reverse Cuthill-McKee order of the band of the step operators (default 1)\n");
  fprintf(stderr,"  -fd_force_dense <0|1>   dense tables also for parallel straight pairs (default 0)\n");
  fprintf(stderr,"  -fd_poly_full <0|1>     dense pairs computed over the full window before compression (default 0)\n");
  fprintf(stderr,"  -fd_ct_explicit <n>     lags kept explicit in the compressed tables (default: the code's choice)\n");
  fprintf(stderr,"  -fd_hpcdh_every <0|1>   Cagniard-de Hoop: every lag evaluated, no anchors (default 0)\n");
  fprintf(stderr,"  -fd_hpcdh_nohead <0|1>  Cagniard-de Hoop: leave out the S-P-S head wave (default 0; a check)\n");
  fprintf(stderr,"  -fd_sig_maxit <n>       2-D: most friction solves per step until the normal stress agrees with\n");
  fprintf(stderr,"                          its slip rates to 1e-4 (default 12; 1: once, as before 2026-12-23)\n");
  fprintf(stderr,"  -fd_hpdwn_q <n>         DWN: time refinement (4); -fd_hpdwn_eva <f> evanescent cutoff (25);\n");
  fprintf(stderr,"                          -fd_hpdwn_wit <f> omega_I T (18); -fd_hpdwn_mem <bytes> block memory\n");
  fprintf(stderr,"  -fd_mpi_allrows         every MPI rank builds all table rows (a check of the row split)\n");
  fprintf(stderr,"  -fd_table_hash          print a hash of all 2-D tables (the same on any number of ranks)\n");
  fprintf(stderr,"  -fd_table_statics <0|1> 3-D: the tables' own statics instead of Is (experiments)\n");
  fprintf(stderr,"  -fd_dump_mode <m/s>     write all slip rates once when one first exceeds this\n");
  fprintf(stderr,"  -fd_debug               state and step diagnostics of the phases\n");
  fprintf(stderr,"  -fd_debug_reentry       check the state handed back to QD\n");
  fprintf(stderr,"  -fd_nk <0|1>            3-D long steps by Newton-Krylov (experimental)\n");
  fprintf(stderr,"  -fd_strips <0|1>        3-D: surface strips also for planes with a shared strike\n");
  fprintf(stderr,"  -fd_force_msurf         3-D: the several-fault surface path even where not needed\n");
  fprintf(stderr,"  -fd_surf_trim <m>       3-D: virtual surface only within this distance of the traces\n");
  fprintf(stderr,"  3-D solver internals: -fd3d_kdamp <f> (0.5), -fd3d_active <0|1> (1), -fd3d_dp <0|1> (1),\n");
  fprintf(stderr,"       -fd3d_dp_tol <f> (1e-10), -fd3d_corners <0|1> (1), -fd_strips_solver <lu|circ|bj> (by size),\n");
  fprintf(stderr,"       -fd_strips_trim <0|1> (1), -fd_surf_jacobi <0|1> (0), -fd_surf_aa <0|1> (1),\n");
  fprintf(stderr,"       -fd_msurf_cut <m>, -fd_msurf_taper <m>; diagnostics -fd3d_debug, -fd_debug_iters,\n");
  fprintf(stderr,"       -fd_strips_diag, -fd3d_dp_diag <0|1>, -fd3d_dump <file>\n");
  fprintf(stderr,"  test drivers only (fd3d_test): -fd3d_nk, -fd3d_h6_junction, -fd3d_h6_gap\n");
  fprintf(stderr,"\n");
  fprintf(stderr,"interaction-matrix backend\n");
  fprintf(stderr,"  -use_hmatrix <0..5>     0 dense (default) 1 HTOOL 2 H2OPUS 3 HACApK 4 hmmvp 5 BigWham\n");
  fprintf(stderr,"  -hacapk_ztol <val>      HACApK compression tolerance\n");
  fprintf(stderr,"  -hacapk_eta <val>       HACApK admissibility eta\n");
  fprintf(stderr,"  -hacapk_inorm <int>     HACApK tolerance norm (1 = absolute, 3 = matrix-relative, default)\n");
  fprintf(stderr,"  -hacapk_verb <int>      HACApK verbosity (0 = error, 1 stand., 2 debug)\n");
  fprintf(stderr,"  -hmmvp_tol <val>        hmmvp compression tolerance\n");
  fprintf(stderr,"  -hmmvp_eta <val>        hmmvp admissibility eta\n");
  fprintf(stderr,"  -hmmvp_inorm <int>      hmmvp tolerance norm (1 = block-relative, default, 3 = matrix-relative)\n");
  fprintf(stderr,"  -hmmvp_nthreads <int>   hmmvp compression threads\n\n");

  
  fprintf(stderr,"relevant PETSc options (a full list is printed by -help)\n");
  fprintf(stderr,"  -ts_rk_type <3bs|5dp|...>   Runge-Kutta variant (rsf uses an explicit RK)\n");
  fprintf(stderr,"  -ts_adapt_type <basic|none> step-size adaptation\n");
  fprintf(stderr,"  -ts_max_steps <n>           cap the number of accepted steps\n");
  fprintf(stderr,"  -ts_monitor                 print time and step at every accepted step\n");
  fprintf(stderr,"  -log_view                   PETSc performance and timing summary at the end\n");
  fprintf(stderr,"  -mat_htool_compressor <SVD|fullACA|partialACA>  HTOOL compressor choice\n");
  fprintf(stderr,"  -options_file <file>        read options from a file (petsc_settings.yaml auto-read)\n");
  fprintf(stderr,"  -help                       PETSc's full registered-option dump\n");
  fprintf(stderr,"\n");

  fprintf(stderr,"output files (change filename in includes/filenames.h)\n");
  fprintf(stderr,"  %s         time series on the adaptive monitor cadence (-dt_monitor,\n",RSF_MONITOR_FILE);
  fprintf(stderr,"                          -adx_monitor, -rdx_monitor): step, time[s], time[yr], dt[s],\n");
  fprintf(stderr,"                          log10(max|v|), mean_slip, mean_mu, max_sigma, min_sigma,\n");
  fprintf(stderr,"                          log10(mean|v|). The last is appended, so columns 1 to 9\n");
  fprintf(stderr,"                          are unchanged from earlier versions\n");
  fprintf(stderr,"                          Flushed as it is written\n");
  fprintf(stderr,"  %s   with -rsf_monitor_by_group, the same columns reduced over\n",RSF_MONITOR_GROUP_FORMAT);
  fprintf(stderr,"                          the patches of one fault group (last geometry column)\n");
  fprintf(stderr,"  %s           one row per field frame (-field_step_interval): frame, step,\n",RSF_VEL_TIME_FILE);
  fprintf(stderr,"                          time[yr], time[s], log10(max|v|), mean|v|, std|v|, min|v|,\n");
  fprintf(stderr,"                          mean_slip. The |v| statistics are slip SPEEDS (v is signed).\n");
  fprintf(stderr,"                          This is the index for the tmp_rsf/rsf_vel.gGGG.NNNNNN.bin\n");
  fprintf(stderr,"                          frames and replaces the former rsf_stats.dat\n");
  fprintf(stderr,"  %s          one row per slip-rate threshold crossing (-vel_event)\n",RSF_EVENTS_FILE);
  fprintf(stderr,"  %s         one row per completed event (with -rsf_catalog)\n",RSF_CATALOG_FILE);
  fprintf(stderr,"  %s   the same events split by fault group, when\n",RSF_CATALOG_GROUP_FORMAT);
  fprintf(stderr,"                          -rsf_catalog and -rsf_monitor_by_group are both set\n");
  fprintf(stderr,"  rsf_geom.gGGG.dat       per-group patch geometry for the field frames\n");
  fprintf(stderr,"  fltst_NAME.dat          per-station time series (with -rsf_stations)\n");
  fprintf(stderr,"  <-rsf_series_file>      all-cell binary series (log10|v|, tau, log10 theta, slip,\n");
  fprintf(stderr,"                          sigma, and log10 theta2 with -rsf_two_state)\n");
  fprintf(stderr,"\n");

  fprintf(stderr,"examples\n");
  fprintf(stderr,"  strike-slip BP5 at 2 km, dense, with an event catalog:\n");
  fprintf(stderr,"    %s -geom_file geom_bp5_2km.in -rsf_file rsf_bp5_2km.dat \\\n",prog);
  fprintf(stderr,"       -rsf_ic_file ic_bp5_2km.in -rsf_dc_file dc_bp5_2km.in \\\n");
  fprintf(stderr,"       -sigma_init 25e6 -dc 0.14 -stop_time_yr 240 -rsf_catalog\n");
  fprintf(stderr,"  dip-slip thrust with evolving normal stress, hmmvp backend:\n");
  fprintf(stderr,"    %s -geom_file geom_thrust.in -rsf_file rsf_thrust.dat -rsf_ic_file ic_thrust.in \\\n",prog);
  fprintf(stderr,"       -sigma_init 58e6 -dc 0.02 -rsf_slip_mode 1 -calc_sigma_dot -limit_sigma \\\n");
  fprintf(stderr,"       -use_hmatrix 4 -hmmvp_tol 1e-4 -rsf_catalog\n");
  fprintf(stderr,"  SEAS BP1 (2-D antiplane half plane) with fully dynamic coseismic phases:\n");
  fprintf(stderr,"    %s -geom_file geom_bp1.in -rsf_file rsf_bp1.dat -rsf_ic_file ic_bp1.in \\\n",prog);
  fprintf(stderr,"       -dc 0.008 -sigma_init 50e6 -vpl 1e-9 -stop_time_yr 520 -fd_mode 1 -fd_lmax 6000\n");
  fprintf(stderr,"       (inputs and the full option set: fully_dynamic/benchmarks/run_bp1_fd.sh)\n");
  fprintf(stderr,"\n");
}

/*
   gather all run settings: defaults, then PetscOptions overrides (which
   also pick up the optional petsc_settings.yaml read in main).  Fills
   struct rsf_solve_settings and the medium fields that have a home there, so
   the solver routine sees a fully prepared configuration
*/
PetscErrorCode rsf_get_settings(int argc,char **argv,struct interact_ctx *par,
				struct rsf_solve_settings *set)
{
  struct med *medium = par->medium;
  /* material parameters */
  PetscReal shear_modulus_si =  RSF_SHEAR_MODULUS_DEF, s_wave_speed_si =  RSF_S_WAVE_SPEED_DEF;
  PetscBool use_full_space=PETSC_FALSE;
  PetscInt tvmode = 0;		/* triangle evaluation mode */
  PetscInt use_hmatrix=IHMAT_TYPE_DENSE;
  PetscReal sigma_init,tau_init,vel_init,rtol,atol_slip,atol_psi,dt_init,dt_max,rand_amp,tmp;
  PetscReal dt_monitor,rdx_monitor,adx_monitor,monitor_tmin,vel_event,vel_event_hyst,event_tmin;
  PetscBool track_events;
  char geom_file[STRLEN]=GEOMETRY_FILE,rsf_file[STRLEN]=RSF_PAR_FILE,
    rsf_ic_file[STRLEN]="",rsf_dc_file[STRLEN]="",rsf_sigma_file[STRLEN]="",rsf_law_file[STRLEN]="";
  PetscBool have_ic=PETSC_FALSE,have_dc=PETSC_FALSE,have_sigma=PETSC_FALSE,have_law=PETSC_FALSE;
  PetscBool read_value;
  struct rsf_vars *rsf;
  PetscInt field_step_interval=0;PetscReal field_tmin_yr=0.0;PetscBool fset=PETSC_FALSE;
  /* output defaults */
  PetscBool cat_enable=PETSC_FALSE,rup_enable=PETSC_FALSE,budget_enable=PETSC_FALSE;
  PetscReal rupture_vth=-1.0;
  PetscReal rd_fac ;
  PetscFunctionBeginUser;
  /* -h prints the grouped option summary and exits (before any setup).  PETSc's
     own -help still works and dumps the full registered-option list. */
  {
    PetscBool help=PETSC_FALSE;
    PetscCall(PetscOptionsHasName(NULL,NULL,"-h",&help));
    if(help){
      int rank=0;
      MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
      if(rank==0)
	rsf_print_help(argv[0]);
      fflush(stdout);
      PetscCall(PetscFinalize());
      exit(0);
    }
  }
  /* 
     default frictional and loading parameters, can be overridden via
     options below; defaults follow the SEAS BP1 benchmark / HBI
     conventions where applicable
  */
  init_medium_rsf(medium);
  rsf = medium->rsf;
  
  /* initial conditions, can overwrite below */
  sigma_init = RSF_DEFAULT_NORMAL_STRESS;		/* [Pa] */
  tau_init = -1;		/* [Pa], if < 0, will use f0 * sigma_init */
  vel_init = rsf->vpl;	        /* [m/s] */
  rand_amp = 0;			/* random multiplier amplitude for initial state, e.g. 0.05 */
  
  /* time stepping controls, can override below */
  rtol = 1e-4;			/* HBI eps_r default */
  atol_psi  = RSF_AERROR_PSI;	/* default: effectively zero, pure relative
				   control on psi */
  atol_slip = 1e-3;		/* [m] absolute tolerance for the slip entries,
				   effectively excluding slip from error control as in HBI */
  dt_init = 1.0;		/* [s], HBI dtinit default */
  dt_max = 1e10;		/* [s], HBI dtmax default */
  /* 
     timestepping 
  */
  dt_monitor = 5.0;		/* [yr], also caps the step size */
  rdx_monitor = 1e-4;		/* relative state change trigger */
  adx_monitor = 0.0;		/* absolute state change trigger, <= 0: off */
  monitor_tmin = 0.0;		/* [yr] suppress monitor output before */
  vel_event = 1e-3;		/* [m/s] event velocity threshold, cf. HBI velth */
  vel_event_hyst = 0.5;		/* arrest at vel_event * hyst, debounces spurious
				   crossings from interpolant oscillation during
				   the rapid coseismic acceleration */
  event_tmin = 0.0;		/* [yr] suppress event output before */

  rd_fac = 1.0;			/* full damping by default */
  
  medium->time = medium->slip_line_time = 0.;
  medium->stop_time = 3000*SEC_PER_YEAR;	      /* stop time */
  /* output */
  medium->print_interval = 0.1*SEC_PER_YEAR;	      /* for average property output */
  /*
     velocity-field snapshots to tmp_rsf/ (written in rsf_TS_Monitor): a
     full-field dump for slip-evolution visualization, NOT required for the
     BP5 benchmark quantities, so it defaults OFF here.  The earlier default
     (1 yr) writes one frame per model-year; over a multi-century BP5 run
     that is ~10^3 frames, each roughly the size of the on-fault field (~1 MB
     at 0.5 km / N=16000), and the monitor does not purge tmp_rsf between
     runs -- so repeated runs ACCUMULATE frames and can fill the working
     disk.  A full disk then makes the snapshot writes (and the
     rsf_monitor.dat writes) fail, which is easy to misread as a solver
     stall.  Opt in when you want the frames, e.g. -slip_line_dt_yr 1 for the
     fine SEAS-style interseismic cadence or a coarser value (say 10-20 yr)
     for a cycle-scale view, and clean tmp_rsf between runs either way.
  */
  medium->slip_line_dt = 1.0e9*SEC_PER_YEAR;	      /* OFF; opt in via -slip_line_dt_yr */
  /* 
     field output settings 
  */
  field_step_interval=0;
  field_tmin_yr=0.0;
  
  /* 
     H matrix

     options for this code: 
     0 dense 1 htools 2 h2opus 
     3 hacapk 4 hmmvp 5 BIGWHAM, 
     see petsc_prototypes.h 
  */
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-use_hmatrix", &use_hmatrix,&read_value));
  /* HTOOL (use_hmatrix==IHMAT_TYPE_HTOOLS ) 
     compressor default: prefer sympartialACA over
     PETSc's built-in SVD default.  On the SEAS BP5 4000-cell test (1 core),
     the SVD compressor spent ~48 s assembling the H-matrix vs ~6.5 s for
     HACApK and ~8 s for sympartialACA, for no measurable accuracy gain
     (recurrence and the full max|V| trace agree with the dense solution to
     <0.01 yr and <0.005 in log10|V| at epsilon<=1e-4 -- the error floor is
     set by the ODE rtol, not the H-matrix tolerance).  Override on the
     command line with -mat_htool_compressor {SVD,fullACA,partialACA}. See
     rsf_solve.md for the full HTOOL/HACApK/dense performance comparison. */
  medium->use_hmatrix = use_hmatrix;
  if(medium->use_hmatrix)
    set_hmat_defaults_and_options(medium,medium->use_hmatrix);

  
  PetscCall(PetscOptionsGetString(NULL, NULL, "-geom_file", geom_file, STRLEN,&read_value));
  PetscCall(PetscOptionsGetBool(NULL, NULL, "-full_space", &use_full_space,&read_value)); /* use read in or default */
  medium->full_space = (my_boolean)use_full_space;
  PetscCall(PetscOptionsGetString(NULL, NULL, "-rsf_file", rsf_file, STRLEN,&read_value));
  /* physical parameters */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-shear_modulus",&shear_modulus_si,NULL)); /* G [Pa] */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-s_wave_speed",&s_wave_speed_si,NULL));   /* c_s [m/s] */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-f0",&rsf->f0,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-dc",&rsf->dc,NULL));     /* [m] */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-vpl",&rsf->vpl,NULL));   /* [m/s] */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-v0",&rsf->v0,NULL));     /* reference velocity [m/s] */
  /* radiation damping coefficient eta = rd_fac G/(2 c_s).  -rd_fac
     scales it: 1 (default) is the standard quasi-dynamic damping, 0
     switches damping off (the c_s -> infinity limit; note that
     SMALL c_s means MORE damping, so vs = 0 is not the off switch),
     values > 1 give enhanced damping.  CAUTION with rd_fac = 0 on
     velocity-weakening faults: the damping is what regularizes the
     coseismic phase in the quasi-dynamic approximation, and without
     it the slip rate is unbounded during instabilities, so expect the
     integrator to fail at events; intended use is stable sliding,
     nucleation, or slow-slip studies. */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rd_fac",&rd_fac,NULL));
  if(rd_fac < 0){
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"-rd_fac must be >= 0, got %g",rd_fac);
  }
  if(rd_fac != 1.0)
    HEADNODE
      fprintf(stderr,"rsf_get_settings: radiation damping scaled by rd_fac = %g * (eta = %.4e Pa s/m)\n",
	      rd_fac,shear_modulus_si /(2.0*s_wave_speed_si));
  /* here is where the radiation damping gets recaled */
  rsf->shear_mod_over_2cs_si_for_damping = rd_fac * shear_modulus_si /(2.0*s_wave_speed_si);  
 
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-sigma_init",&sigma_init,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-tau_init",&tau_init,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-vel_init",&vel_init,NULL));
  /* optional per-cell initial conditions (tau[Pa] vel[m/s] per patch,
     one row per patch in geometry order) for e.g. the SEAS BP5
     nucleation patch; when given, overrides uniform tau_init/vel_init */
  PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_ic_file",rsf_ic_file,STRLEN,&have_ic));
  /* optional per-cell D_c file (one D_c[m] per patch, geometry order);
     overrides the uniform -dc per cell, e.g. the reduced D_RS in the
     SEAS BP5 nucleation patch */
  PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_dc_file",rsf_dc_file,STRLEN,&have_dc));
  /* optional per-cell state evolution law (one integer per patch, geometry order) */
  PetscCall(PetscOptionsGetString(NULL,NULL,"-state_law_file",rsf_law_file,STRLEN,&have_law));
  /* optional per-cell initial normal stress file (one sigma0[Pa] per patch,
     geometry order); overrides uniform -sigma_init per cell.  Natural companion
     to -calc_sigma_dot for a dipping or nonplanar fault where sigma0 varies */
  PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_sigma_file",rsf_sigma_file,STRLEN,&have_sigma));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rand_amp",&rand_amp,NULL));
  if(tau_init < 0){
    /* default uniform prestress from the quasi-dynamic strength balance,
       tau = sigma f + eta v, with f = f0 at v = v0. The radiation-damping term
       rd_fac*eta*vel_init is added here for consistency; it is tiny at plate rate
       (rd_fac eta*vpl ~ 5e-3 Pa) but matters if vel_init is set to a seismic rate */
    tau_init = rsf->f0 * sigma_init + rsf->shear_mod_over_2cs_si_for_damping * vel_init;
  }
  /* evolve normal stress (dsigma/dt from the In interaction matrix)?  Off by
     default; needed for nonplanar or dipping faults where slip changes the
     normal stress.  Previously only settable in code */
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-calc_sigma_dot",&rsf->calc_sigma_dot,NULL));
  /* with -calc_sigma_dot, -sigma_dot_interact 0 keeps only the loading
     rates in d sigma/dt and drops the change from slip on the faults
     (the In matrix is still built, since the backslip loading uses it) */
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-sigma_dot_interact",&rsf->sigma_dot_interact,NULL));
  /* slip direction for the rate-and-state solve: 0 strike (default), 1 dip.
     Dip slip is what a thrust or normal fault needs and is the case that
     exercises the normal-stress path meaningfully */
  {
    PetscInt sm = rsf->slip_mode;
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-rsf_slip_mode",&sm,NULL));
    if((sm != STRIKE) && (sm != DIP) && (sm != RAKE)){
      fprintf(stderr,"rsf_get_settings: -rsf_slip_mode must be %i (strike), %i (dip), r %i (rake); got %i\n",
	      STRIKE,DIP,RAKE,(int)sm);
      exit(-1);
    }
    rsf->slip_mode = (int)sm;
  }
  /* normal stress limiter as in HBI's limitsigma (default off here,
     irrelevant for planar faults) */
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-limit_sigma",&rsf->limit_sigma,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-min_sigma",&rsf->min_sigma,NULL)); /* [Pa] */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-max_sigma",&rsf->max_sigma,NULL)); /* [Pa] */
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-sigma_floor",&rsf->sigma_floor,NULL)); /* [Pa] */
  rsf->debug_domain = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-rsf_debug_domain",&rsf->debug_domain,NULL));
  /* state evolution law: 1,2,3,4,5, 1 default ageing */
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-state_law",&rsf->state_law,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-vmin_state",&rsf->vmin_state,NULL)); /* [m/s] */
  /* optional second state variable */
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-rsf_two_state",&rsf->two_state,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_b2",&rsf->b2,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_dc2",&rsf->dc2,NULL));
  if(rsf->two_state){
    if((rsf->b2 <= 0.0) || (rsf->dc2 <= 0.0)){
      if(medium->comm_rank == 0)
	fprintf(stderr,"rsf_get_settings: -rsf_two_state needs -rsf_b2 > 0 and -rsf_dc2 > 0\n");
      exit(-1);
    }
    rsf->dim = 5;		/* psi,tau,sigma,slip,psi2 */
    if(medium->comm_rank == 0)
      fprintf(stderr,"rsf_get_settings: two state variables, b2 %g dc2 %g m, law %i for both\n",
	      (double)rsf->b2,(double)rsf->dc2,(int)rsf->state_law);
  }
  /* rejection-storm guard, see rsf_domain_check in rsf_engine.c */
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-domain_check_max_reject",&rsf->domain_check_max_reject,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-domain_check_vmax",&rsf->domain_check_vmax,NULL));
  if((rsf->state_law < RSF_AGING_LAW) || (rsf->state_law > RSF_KT_LAW)){
    if(medium->comm_rank == 0)
      fprintf(stderr,"rsf_get_settings: -state_law has to be %i (aging), %i (slip), %i (PRZ), %i (Sato) or %i (Kato-Tullis), not %i\n",
	      RSF_AGING_LAW,RSF_SLIP_LAW,RSF_PRZ_LAW,RSF_SATO_LAW,RSF_KT_LAW,(int)rsf->state_law);
    exit(-1);
  }
  /* Kato and Tullis Vc scales with the reference velocity, so it has to be set
     after -v0 has been parsed */
  if(rsf->kt_vc < 0)
    rsf->kt_vc = 1e-2 * rsf->v0;
  
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rtol",&rtol,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-atol_slip",&atol_slip,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-atol_psi",&atol_psi,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-dt_init",&dt_init,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-dt_max",&dt_max,NULL));
  tmp = medium->stop_time/SEC_PER_YEAR;
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-stop_time_yr",&tmp,NULL));
  medium->stop_time = tmp * SEC_PER_YEAR;
  tmp = medium->print_interval/SEC_PER_YEAR;
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-print_interval_yr",&tmp,NULL));
  medium->print_interval = tmp * SEC_PER_YEAR;
  tmp = medium->slip_line_dt/SEC_PER_YEAR;
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-slip_line_dt_yr",&tmp,NULL));
  medium->slip_line_dt = tmp * SEC_PER_YEAR;
  /* 
     monitor and event controls, cf. hmatrix_test/ode_solve_test.c:
     the state monitor logs when the relative or absolute state change
     since the last logged state exceeds the limits, or at least every
     dt_monitor; events are slip velocity threshold crossings located
     by the TS event handler
  */
 
  track_events = PETSC_TRUE;
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-dt_monitor_yr",&dt_monitor,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rdx_monitor",&rdx_monitor,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-adx_monitor",&adx_monitor,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-monitor_tmin_yr",&monitor_tmin,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-vel_event",&vel_event,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-vel_event_hyst",&vel_event_hyst,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-event_tmin_yr",&event_tmin,NULL));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-track_events",&track_events,NULL));
  set->monitor_by_group = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-rsf_monitor_by_group",&set->monitor_by_group,NULL));
  set->use_imex = PETSC_FALSE;
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-imex",&set->use_imex,NULL));
  if(set->use_imex && rsf->two_state){
    if(medium->comm_rank == 0)
      fprintf(stderr,"rsf_get_settings: -rsf_two_state is not implemented for -imex\n");
    exit(-1);
  }
  /* other outputs */
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-rsf_catalog",&cat_enable,NULL));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-rsf_rupture_time",&rup_enable,NULL));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-slip_budget",&budget_enable,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rupture_vth",&rupture_vth,NULL));

  /* triangular patch evaluation scheme, cf. -tv of interact */
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-tv",&tvmode,NULL));
  medium->tri_eval_mode = (MODE_TYPE)tvmode;
  /* convert all from years to secodns */
  dt_monitor *= SEC_PER_YEAR;
  monitor_tmin *= SEC_PER_YEAR;
  event_tmin *= SEC_PER_YEAR;
  /*
     optional compact slip-rate field output for later GMT
     visualization; off unless -field_step_interval > 0 is given.  A
     frame is written every field_step_interval accepted steps, so the
     cadence follows the solver's own step density (fine through
     nucleation and rupture, coarse through the interseismic) rather
     than model time.  -field_tmin_yr optionally suppresses early frames
  */
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-field_step_interval",&field_step_interval,&fset));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-field_tmin_yr",&field_tmin_yr,NULL));
  set->field_step_interval = (fset && (field_step_interval > 0))?(field_step_interval):(0);
  set->field_enable = (set->field_step_interval > 0)?(PETSC_TRUE):(PETSC_FALSE);
  set->field_tmin = field_tmin_yr * SEC_PER_YEAR;
  /* cat output */
  set->cat_enable = cat_enable;
  set->rup_enable = rup_enable;
  set->budget_enable = budget_enable;
  set->rupture_vth = rupture_vth;
  /* 
     hand the gathered settings to the solver routine 
  */
  set->shear_modulus_si = shear_modulus_si;
  set->s_wave_speed_si  = s_wave_speed_si;
  set->sigma_init = sigma_init;
  set->tau_init   = tau_init;
  set->vel_init   = vel_init;
  set->rand_amp   = rand_amp;
  set->rtol       = rtol;
  set->atol_slip  = atol_slip;
  set->atol_psi   = atol_psi;
  /* a loosened psi tolerance removes the error-control constraint on dt, but
     on the fully explicit path error control is the only thing holding dt at
     or below the explicit STABILITY limit of the state relaxation, which for
     PRZ at rupture fronts is 2 dc/(|v| Omega), of order 1e-9 s.  Loosening
     atol_psi there produces out-of-domain trial stages and rejection storms
     rather than speed.  The combination that works is -imex, where the state
     term is integrated implicitly and the loosened tolerance lets the
     controller stop resolving the fast transient. */
  if((!set->use_imex) && (atol_psi > RSF_AERROR_PSI) && (medium->comm_rank == 0))
    fprintf(stderr,"rsf_get_settings: WARNING: -atol_psi %g loosened without -imex: on the explicit\n"
	    "rsf_get_settings: WARNING: path this invites domain-rejection storms for stiff state laws\n"
	    "rsf_get_settings: WARNING: (PRZ in particular); combine -atol_psi with -imex instead\n",
	    (double)atol_psi);
  set->dt_init    = dt_init;
  set->dt_max     = dt_max;
  set->dt_monitor   = dt_monitor;
  set->rdx_monitor  = rdx_monitor;
  set->adx_monitor  = adx_monitor;
  set->monitor_tmin = monitor_tmin;
  set->vel_event      = vel_event;
  set->vel_event_hyst = vel_event_hyst;
  set->event_tmin     = event_tmin;
  set->track_events   = track_events;
  set->have_ic = have_ic;
  set->have_dc = have_dc;
  set->have_law = have_law;
  set->have_sigma = have_sigma;
  strncpy(set->geom_file,  geom_file,  STRLEN);
  strncpy(set->rsf_file,   rsf_file,   STRLEN);
  strncpy(set->rsf_ic_file,rsf_ic_file,STRLEN);
  strncpy(set->rsf_dc_file,rsf_dc_file,STRLEN);
  strncpy(set->rsf_law_file,rsf_law_file,STRLEN);
  strncpy(set->rsf_sigma_file,rsf_sigma_file,STRLEN);
  PetscFunctionReturn(PETSC_SUCCESS);
}

#endif
