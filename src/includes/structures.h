/* 
   DEFINITION OF THE MEDIUM AND FAULT STRUCTURES
   and some other stuff, like the two fault group 
*/

struct el_par{
  /* elastic parameters, latter are redundant but pre-computed for speed */
  double shear,poisson;		/* those are set */  
  double alpha,mu2,lambda;	/* those are derived */
};

/*

  FAULT STRUCTURE
  this structure should hold all variables that are
  associated with an individual fault patch


  WARNING:
  don't forget to change fltswap and the like if you
  add components

*/

struct flt{
  COMP_PRECISION u[3];/* slip on fault in strike, dip, and tensile
			 direction */
  COMP_PRECISION s[3];/* stress in strike, dip, and normal direction  */
  COMP_PRECISION sinc[3]; /* assuming that the background stress
			     increases linearly, these are the
			     increments in strike, dip, and normal
			     direction,s=a*t+b

			     for RSF, [2] are shear and normal
			  */
  COMP_PRECISION x[3]; /* 
			  location of center of patch or point
			  source or centroid location for 
			  triangles
		       */
#ifdef ALLOW_NON_3DQUAD_GEOM
  MODE_TYPE type;/* 
		    element types:
		    #define OKADA_PATCH 0
		    #define POINT_SOURCE 10

		    #define TRIANGULAR 20
		    #define TRIANGULAR_M244 21
		    #define TRIANGULAR_M236 22
		    #define TRIANGULAR_HYBR 23
		    #define TRIANGULAR_MIXED 24
		    
		    #define TWO_DIM_SEGMENT_PLANE_STRAIN 30
		    #define TWO_DIM_SEGMENT_PLANE_STRESS 40
		    #define TWO_DIM_HALFPLANE_PLANE_STRAIN 50
		    #define IQUAD 60
		 */
  
  COMP_PRECISION *xn; /* coordinates of the three nodes of the
			 triangular or irregular quad element */
#endif
  float pos[2]; /* position in the group of patches
		   assuming linear fault */
  COMP_PRECISION l, w, area;  /* 
				 fault HALF width and total area for rectangular patches, 
				 length is area/(4w)
				 otherwise w and l will hold the area of the triangle
			      */
  float strike, dip;    /* 
			   fault orientation in degrees, 
			   strike is in degrees clockwise 
			   from North, dip is in degrees, too, the
			   angle from horizontal so that dip=90 
			   means vertical 
			*/
  COMP_PRECISION r[2];			/* fraction of strike and dip for rake dependence */
  double cos_alpha,/* cos and sin alpha, which is
		      angle counterclockwise from East,
		      ie. 90 - strike */
    sin_alpha;
  COMP_PRECISION normal[3],t_strike[3],t_dip[3]; /* normal and
						    tangential (strike
						    and dip direction)
						    unit vectors */
  COMP_PRECISION mu_db,mu_sa; /* 
				 dynamic and static friction coefficients, or b and a
			      */
  float f_initial,taud;/* initial f ratio and stress drop
				 */
  float cf[2];// coulomb correction for normal stress, or rake components
#ifdef LATENCY
  float last_activation_time;/* last time of slip for 
				latency operation mode */
#endif
  unsigned int group; /* fault patch can have a 
			 group assigned */
  MODE_TYPE mode[3];/* 
		       activational mode in each direction
		    */
  my_boolean active; /* fault is active in the current
			solver */
};


/*

  fault group structure holds all non-local information that interact
  has about groups of fault patches, such as those making up specific
  fault surfaces within a set
  
*/

struct fgrp{
  my_boolean active; /* if set, at least one of the patches of this group
		   is slipping */
  float moment, sarea, cent[3], 
    slip[6];/* temporary moment release slip,
	       moment, and slipping area on fault
	       groups, slip in [strike,dip,normal, x,y,z]
	       
	    */
  float strike[3], dip[3], normal[3]; /* mean orientation */
};

#ifdef USE_PETSC
/* 
   shared MATSHELL context for H matrix libraries whose matvec
   operates on GLOBAL vectors (HACApK, hmmvp): 
   scatter the distributed
   x to a full-length local copy, multiply, copy back the locally
   owned slice of the (global) result
*/
typedef struct{
  void *handle;			/* opaque library handle */
  Vec xall;			/* full-length local copy of x */
  VecScatter scat;		/* distributed x -> xall */
  double *ball;			/* full-length result work array */
  PetscInt rs,re;		/* local ownership range */
#ifdef USE_BIGWHAM
  /* BigWham only (NULL/0 for HACApK, hmmvp): interact's operator is the
     strike-slip -> strike-stress N x N sub-block, while BigWham is 3N x 3N
     in its per-element local frame. x3/y3 are 3N scratch for that
     projection, nelt = N, bscale folds in sign/scale to interact's
     stress convention. */
  double *x3,*y3;
  PetscInt nelt;
  double bscale;
#endif
  /* locally owned diagonal entries (self interactions), precomputed at
     assembly time while the kernel context is alive, so that
     MatGetDiagonal (and thus PCJACOBI) works on the shell operators */
  PetscScalar *diag;
} hmat_helper_shell_ctx;

/* 
   
   parameters for an rsf_solve type rate state friction run

*/

struct rsf_vars{
  /*  */
  COMP_PRECISION f0,shear_mod_over_2cs_si_for_damping,dc,v0,vpl,vmin;
  /* preallocated work vectors for the RSF ODE right hand side
     (created once in rsf_solve, layout matching Is/In rows) */
  Vec vel,tau_dot,sigma_dot;
  /* checkpoints (rsf_checkpoint.c): the last right-hand side (NULL if not needed) and whether it belongs to
     the current state; the one read from a checkpoint (NULL if none), which evaluations at restart_rhs_time
     return: the first stage of the first step, also if that step is repeated with a shorter time step */
  Vec last_rhs,restart_rhs;
  PetscBool last_rhs_valid;
  PetscReal restart_rhs_time;
  PetscBool calc_sigma_dot;
  /* with calc_sigma_dot: include the normal stress change from slip on
     the faults (In times slip rate, default); off (-sigma_dot_interact 0)
     leaves only the loading rates (backslip, -rsf_stress_rate_file) */
  PetscBool sigma_dot_interact;
  /* optional per-cell D_c [m] (geometry order); NULL => use uniform
     medium->dc.  Used for the BP5 nucleation patch (reduced D_RS) and
     read in the RHS, so it lives at file scope alongside the statics above 
     gets init in init_medium_rsf
  */
  PetscReal *dc_vec;
  PetscInt *law_vec;		/* state evolution law per patch (-state_law_file), NULL: state_law for all */
  /* optional per-cell initial normal stress sigma0 [Pa] (geometry order);
     NULL => use uniform sigma_init.  Read in the driver where s[NORMAL] is
     set, analogous to dc_vec.  Companion to the calc_sigma_dot path: lets the
     normal-stress evolution start from a depth-dependent or otherwise
     nonuniform sigma (e.g. a dipping thrust) rather than a single value */
  PetscReal *sigma_vec;
  /* slip direction the rate-and-state solve operates on: STRIKE (0, default,
     the BP-style strike-slip case) or DIP (1, for a thrust or normal fault).
     Selects the source slip direction and the shear component of the Is
     interaction matrix; the In (normal-stress) matrix is unaffected.  Set via
     -rsf_slip_mode; STRIKE reproduces the original behavior exactly */
  int slip_mode;
  /* 
   parameters for optional normal stress limiter, cf. HBI limitsigma
   (file scope since they are only used by the driver and RHS here) 
  */
  PetscBool limit_sigma;
  PetscReal min_sigma , max_sigma;
  /* normal-stress floor with -calc_sigma_dot (one-sided: sigma does not decrease below it; opening
     is not modelled): QD in the RHS, FD in the dynamic phases; elements at the floor are counted
     and reported (largest number seen, QD and FD) */
  PetscReal sigma_floor;
  PetscBool debug_domain;	/* -rsf_debug_domain: print the elements that fail the domain check */
  int nfloor_qd, nfloor_fd;
  /* state evolution law: 0 = aging (default), 1 = slip law. Both share the same
     steady state psi_ss = f0 - b ln(|v|/v0); they differ in how psi relaxes to it.
     vmin_state floors |v| inside the slip law's ln(|v|/v0) so that v -> 0 is safe. */
  PetscInt  state_law;
  PetscReal vmin_state;
  /* optional second state variable (-rsf_two_state, cf. Ruina 1983,
     Gu et al. 1984, Becker 2000): friction psi = f0 + phi1 + phi2 with
     phi_k = b_k ln(v0 theta_k/dc_k), both following -state_law; b_1 and
     dc_1 are the usual per-cell b and dc, b2 and dc2 uniform.  The state
     vector then carries phi2 as a fifth entry per patch (rsf->dim = 5)
     and the first entry remains the total psi - f0 */
  PetscBool two_state;
  PetscReal b2,dc2;
  /* extra constants of the two gated (composite) laws, held fixed for now at the
     values used in the MATLAB reference implementation (see rsf_solve.md):
     sato_beta  dimensionless Omega threshold of the Sato-type law
     kt_vc      [m/s] velocity threshold Vc of the Kato and Tullis composite law */
  PetscReal sato_beta,kt_vc;
  PetscInt domain_check_max_reject;  /* abort after this many CONSECUTIVE
					domain-check rejections (storm guard,
					-domain_check_max_reject, <= 0 off) */
  PetscInt domain_check_nreject;     /* running count, reset on accept */
  PetscReal domain_check_vmax;       /* > 0: a state whose slip rate exceeds this [m/s] is out of
					domain (-domain_check_vmax; default 0, off) */
  /*
     visco-elastic hereditary stressing (Prony representation of the
     step-response interaction kernel, see src/rsf_ve.c and
     rsf_ve_implementation_plan.md steps 3 and 5): OFF unless
     ve_np > 0, in which case the shear stressing rate gains the sink
     - sum_p h_p/tau_p with per-patch memory states h_p forced by
     C_p (v - vpl), updated by an exact-exponential recurrence
     between accepted steps (the memory-light "step" h mode)
  */
#define RSF_VE_MAX_NP 8
  PetscInt  ve_np;		/* number of exponential terms, 0 = off */
  PetscInt  ve_mode;		/* 1: uniform Maxwell, 2: layered antiplane */
  PetscInt  ve_hstage;		/* 1 (default): stage-consistent sink forcing
				   (within-step h forcing from the stage state's
				   own slip increment, under TS error control);
				   0: frozen decay-only sink (forcing lagged to
				   the last accepted step; cheaper, np fewer
				   matvecs per RHS, but first-order in the
				   interseismic velocity variation, which can
				   bias recurrence in relaxation-sensitive
				   near-critical problems) */
  PetscReal ve_tau[RSF_VE_MAX_NP]; /* relaxation times [s] */
  Mat       ve_C[RSF_VE_MAX_NP];   /* amplitude operators [Pa/m], Is layout */
  Vec       ve_h[RSF_VE_MAX_NP];   /* memory states [Pa], Is row layout */
  /*
     OPTIONAL SECOND FAMILY: hereditary relaxation of the FAULT
     NORMAL traction, on the SAME tau ladder (the relaxation
     spectrum is a property of the medium, not of the traction
     component).  Only for external kernels (-ve_mode 3) whose file
     carries the normal blocks, and only when the elastic normal
     path is active (-calc_sigma_dot): the two switch on together,
     so sigma is either fully elastic-plus-hereditary or not
     evolving at all, never a mix.  ve_normal == PETSC_FALSE leaves
     every VE code path bit-identical to the shear-only version
  */
  PetscBool ve_normal;		 /* normal family active */
  Mat       ve_Cn[RSF_VE_MAX_NP];  /* normal amplitudes [Pa/m], In layout */
  Vec       ve_hn[RSF_VE_MAX_NP];  /* normal memory states [Pa] */
  Vec       ve_slip_prev;	/* slip at the last h update [m] */
  Vec       ve_negvpl;		/* -vpl per patch [m/s] (loading reference) */
  Vec       ve_vrel,ve_work;	/* scratch, Is row layout */
  PetscReal ve_t0;		/* time of the last h update [s] */
  /*  */
  short int dim;
  /* fully dynamic extension (src/rsf_solve/rsf_fd.c); NULL unless
     -fd_mode is given, in which case the dynamic phases are marched
     outside the TS by a monitor-attached scheme */
  struct fd_vars *fd;
};
#endif	/* end petsc branch */




/* 

   MEDIUM STRUCTURE 
   
   holds all general information for an interact or rsf_solve run that
   is not fault-related

*/
struct med{
  /* nr of patches */
  int nrflt;
  /* number of fault slip modes, strike, dip, normal */
  int nrmode;
  /* nr of groups */
  int nrgrp;
  // fault group structures
  struct fgrp *fault_group;
  /* 
     properties
  */
  struct el_par elastic;


  
  /* 
     interaction matrix 
     and switches
  */
  struct icm **i;// is I matrix is in memory, this holds the values
  I_MATRIX_PREC *val; /* if I or A matrices are in sparse storage, 
			 this holds the values */
  I_MATRIX_PREC imax,imean,/* max and mean of interaction 
			      matrix entries, and cutoff 
			      value for sparse storage */
    i_mat_cutoff;
  int nmat1,nmat2;// integer with matrix dimensions for files
  size_t i_matrix_prec_size; // precision of matrix
  unsigned int *is1, *is2;// pointers for sparse storage, if wanted
  my_boolean suppress_interactions;/* no interaction but
				   within the same group
				   (self-effect) and effect
				   of slip on magic group
				   MASTER_FAULT_GROUP
				*/
  // note that internally, numbering starts with 0
  // such that the first inputted patch is number 0 and not 1
#define MASTER_FAULT_GROUP 0
  /* 
     boundary condition solution items, 
     first for the unconstrained (SVD) part and
     then *_con for the non-negative, constrained part
     of the equations
     
  */
  int nreq,nreq_con;/* number of active equations 
		       that have to 
		       be satisfied */
  int naflt,naflt_con; /* number of active faults 
			  <= nreq */
  int *nameaf,*nameaf_con; /* names of active faults in 
			      these eqs */
  my_boolean *sma,*sma_con;/* active slide modes of the
			   active faults in order of their 
			   activation
			*/
  short int solver_mode; // type of solver used for A x = b system
  A_MATRIX_PREC *rhs_b,*xsol,*rhs_b_con,*xsol_con; /* b (rhs) and x (solution) 
					      vectors of system */

  // switch that activates all patches along a fault
  // group if one patch is active
  my_boolean whole_fault_activations;
  // switch that deactivates the whole fault if one
  // patch goes inactive
  my_boolean whole_fault_deactivations;
  //
  // if single patches slip, there stess drop can trigger other patches
  // if this flag is set, will keep triggering patches slipping until no more
  // activations take place (default)
  my_boolean keep_slipping;
  //
  // try to restart given a events.bin file
  my_boolean attempt_restart;

  /*  */
  my_boolean fault_rake_init;
  
  // count the number of active groups for whole fault 
  // mode search for patches that should be slipping
  int nr_active_groups;
  /*
    nr of iteration at fixed time, total iterations, and 
    maximum number of solver iterations that were actually
    needed at one point
  */
  int iter, total_iter, max_iter_realized;
  /* 
     how to compute group local locations: 0: old 1: new
  */
  int group_geom_mode;
  struct timespec init_time;
  /* 
     geometrical boundaries for fault geometry 
  */
  COMP_PRECISION xmin[3],xmax[3];
  /* fault length and width extrema */
  COMP_PRECISION lmean,wmean;
  /* geometrical boundaries for stress output, plotting */
  COMP_PRECISION pxmin[3],pxmax[3];
  /* number of columns and rows and slices 
     in stress and displacement field output matrices */
  int n[3];
#ifdef SUM_ARR_PREC_IN_DOUBLE
 #define SUM_ARR_PREC double
#else
 #define SUM_ARR_PREC float
#endif
  /* stress and displacement field output matrices */
  SUM_ARR_PREC *s,*u;

  // stress and displacement input locations and nr of input locations
  float *xoloc;int olocnr;
  /* 
     timing and printing issues 
  */
#ifdef USE_PETSC
  PetscReal time,dt0,dt,stop_time,time_to_failure;
  PetscReal print_interval,slip_line_dt,old_moment_time,slip_line_time;
#else
  COMP_PRECISION time,dt0,dt,stop_time,time_to_failure;
  COMP_PRECISION print_interval,slip_line_dt,old_moment_time,slip_line_time;
#endif
  my_boolean full_space;		/* 0 = Okada half-space (default), 1 = infinite-medium
					   (full-space) Okada real-source term only; set into
					   dc3d via SET_DC3D_FULLSPACE before assembly. 
					   
					   for 2D: 0: half plane
					   (plane strai) 1: full plane
					   (plane stress or plane
					   strain)

					*/
  my_boolean is_2d,plane_stress;	/* for 2D */
  int nr_timesteps;
  /* triangle mode type */
  MODE_TYPE tri_eval_mode;    /* 
				 0: (default) plain centroid evaluation (CTR) for all triangular
				 patches, in operators and evaluations alike
				 1: Noda M244 multi-point evaluation used throughout
				 2: Noda M236 multi-point evaluation used throughout
				 3: Noda HYB  multi-point evaluation used throughout
				 4: split scheme: single-point (CTR) when assembling operators that
				 are solved for slip (multi_point_eval == FALSE at the call
				 site), HYB multi-point when evaluating stress for given slip
				 (multi_point_eval == TRUE); this combines a stable, invertible
				 operator with the most accurate traction evaluation and is the
				 recommended production setting

			      */
  /*
    material properties that don't change within the medium
  */
  COMP_PRECISION pressure,cohesion,min_stress_drop;
  /* 
     total seismic moment release 
  */
  COMP_PRECISION total_moment;
  /* 
     files for output 
  */
  FILE *(*flt_stress_out),*events_out,
    *cevents_out,*(*slip_line_out),*stress_stat_out;
  /* 
     files for input, I matrix 
  */
  FILE *i_mat_in;
  // some switches
  my_boolean flt_stress_init,events_init,save_amat,slip_line_init,
    print_bulk_fields,use_slip_files,use_sparse_storage,
    use_old_imat,use_old_amat,save_imat,check_for_interaction_feedback,
    read_oloc_from_file,suppress_nan_output,
    twod_approx_is_plane_stress,print_plane_coord,
    variable_time_step,debug,no_interactions;
  /* calculation mode and state switches */
  int op_mode,op_state,stress_state_init;
  /* 
     internal checks, initialization flags
  */
  my_boolean geometry_init,bc_init,pos_init,int_mat_init,
    bulk_field_init,read_int_mat_from_file,
    moment_release_init;
  //
  // maximum number of fault groups that will lead
  // to individual output files
  //
  short int max_nr_flt_files;
  // how many modes are active?
  short int nr_flt_mode;
  
  // matrix filenames
  char mfname[STRLEN],hfname[STRLEN],geomfile[STRLEN];
  /*

    re-used arrays for spatial correlation calculations
    spcorr_interval is the time interval between updates

  */
  float *cr_w1,*cr_w2,*cr_w3;
  COMP_PRECISION *cr_xr,*cr_r,spcorr_interval;
  int *cr_nr;

  /* for SVD */
  COMP_PRECISION wcutoff;
  /*  */
  /* 
     for PGPLOTTING X WINDOWS OUTPUT 
  */
#ifdef USE_PGPLOT
#define MAX_NR_X_WINDOWS 3
  /* plotting issues */
  my_boolean nr_xwindows,moment_array_init;
  int lw_def,*active_flt_list,nr_active_flt;
  int x_window[MAX_NR_X_WINDOWS];
  float tloc[3];
  /* for plotting of moment release on fault one */
  float *momrel;
  int grp0_n,grp0_m;
  /* timing issues */
  COMP_PRECISION time_tic_interval,l_time_tic_interval,
    x_plot_time,x_plot_interval;
  COMP_PRECISION x_scroll_time,x_scroll_interval,
    x_scroll_inc;
#endif
  /*  */
  my_boolean force_petsc;
  /* -npsfse: if true, skip the post slip fault stress evaluation after a
     one step solve (assemble, solve, print slip only). default false. */
  my_boolean no_post_slip_fault_stress_eval;
  /* how to evaluate the post slip fault stress in one-step mode:
     -1: automatic (parallel routine if comm_size > 1, else serial)
      0: -spsfse, serial add_solution() on every rank
      1: -ppsfse, parallel par_add_solution_stress() even on one rank */
  int post_slip_fault_stress_par;
  unsigned int myfault0,myfaultn;
#ifdef USE_PETSC
  PetscMPIInt comm_size, comm_rank;
  PetscInt    rs, re, rn;
  Mat         Is,In;
  Mat         Pnear;		/* near-field sparse preconditioner matrix (one-step PETSc solve, -near_pc_radius) */
  PetscReal   near_pc_radius;	/* > 0: build Pnear from entries with |x_i - x_j| < radius */

  PetscInt use_hmatrix;		/* 0,1,2,3,4 (5 = BigWham full-space, if compiled) */
  struct rsf_vars *rsf;

#ifdef USE_PETSC_HMAT
  PetscReal h2opus_eta;		/* 0.6 */
  PetscInt  h2opus_leafsize;	/* 32 */
  PetscInt  h2opus_basisord;	/* 8 */

  /* H2OPUS */
  KDTree  kdtree;
  kd_node kd_nodes;
  int kdtr_visited;
#endif
#ifdef USE_HMMVP
  PetscReal hmmvp_tol, hmmvp_eta;
  int hmmvp_nthreads;
  PetscInt hmmvp_inorm;		/* tolerance norm: 1=block-local (tm_brem_fro), else matrix-global (tm_mrem_fro) */
#endif
#ifdef USE_HACAPK
  PetscReal hacapk_ztol, hacapk_eta;
  PetscInt hacapk_inorm;		/* 1 or 3 */
  PetscInt hacapk_verb;
#endif
#ifdef USE_BIGWHAM
  PetscReal bigwham_eta, bigwham_eps_aca; /* admissibility, ACA tolerance */
  PetscInt bigwham_max_leaf, bigwham_nthreads;
#endif
  hmat_helper_shell_ctx *Is_hctx,*In_hctx;
  
#else
  unsigned int comm_size,comm_rank;
#endif
};



/*
  parameters needed by the derivative function or if we need other
  stuff to pack everything
*/
struct interact_ctx{
  struct flt *fault;
  struct med *medium;
  MODE_TYPE src_slip_mode,rec_stress_mode;
};



//  structure needed by plotting routines
struct pa{
  float x[5],y[5],z[5];
};
/*

  geometrical quantities about a fault group only used to determine
  fault[].pos[] in interact and to convert from patch format to group
  format after that, the memory is freed again */

struct geog{
  int nrflt;
  /* center of mass (average location of mid point) and min,max and
    range in strike and dip direction */
  COMP_PRECISION center[3],
    pmin[2],pmax[2],prange[2];
  // average vectors in strike and dip direction
  // (normalized)
  COMP_PRECISION strike_vec[3],dip_vec[3];
};


/* 
   interaction coefficient structure
   
   this is the building block of the interaction matrix
   storage, if kept in memory
*/
struct icm{
  I_MATRIX_PREC s[NRMODE_DEF][3];
};
/*
  
  for sorting integer lists (permutations)

 */
struct slist{
  COMP_PRECISION x;
  int i;
};


// typedefs for segseg

#define	SEGSEG_DIM 2               /* Dimension of points */
typedef	int tPointi[SEGSEG_DIM];   /* Type integer point */
typedef	double tPointd[SEGSEG_DIM];   /* Type double point */




/* the structures for blockinvert type programs */
#include "blockinvert_structures.h"




