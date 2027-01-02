#ifndef __READ_RSF_HEADER__
/* 
   rate-and-state state evolution laws, for rsf->state_law (-state_law) 
*/
#define RSF_AGING_LAW 1
#define RSF_SLIP_LAW  2
#define RSF_PRZ_LAW   3
#define RSF_SATO_LAW  4
#define RSF_KT_LAW    5


/* 

   default values

*/
#define RSF_SHEAR_MODULUS_DEF 3.204e10
#define RSF_S_WAVE_SPEED_DEF 3464.0
#define RSF_DEFAULT_FRICTION 0.6
#define RSF_DEFAULT_DC 0.008
#define RSF_DEFAULT_VPL 1e-9
#define RSF_DEFAULT_V0 1e-6
#define RSF_DEFAULT_NORMAL_STRESS  5.0e7

/* 

   defaultt absolute error tolerance for ODE integration

*/
/* number of per patch quantities summed for the monitor means: slip, mu,
   |v|.  the last is appended to the monitor output as column 10,
   log10(mean|v|), so columns 1 to 9 keep the meaning they had before and
   mean |v| is the last column.  the mean shear stress is not written
   separately: it is controlled by mu, already in column 7 */
#define MGRP_NSUM 3

/* default relative tolerances of the time steps: 5dp (explicit, default), and
   the second order -imex, for which each factor of 100 costs 10 times the
   steps; see strike_slip_networks/antiplane_2d/accuracy/README.md */
#define RSF_RTOL_DEF 1e-7
#define RSF_RTOL_IMEX_DEF 1e-4
/* psi and tau are held without f0 and pass through zero, so that -rtol is taken
   relative to this friction (times sigma for tau); it is the default f0 but does
   not change with -f0 */
#define RSF_TOL_FRICTION 0.6
#define RSF_AERROR_PSI 1e-12 /* psi, and tau/sigma */
#define RSF_AERROR_SIGMA 1e-3 /* sigma [Pa] */

/* 
   context for the monitor and event functions, following the layout
   in hmatrix_test/ode_solve_test.c; the RHS keeps using the plain
   interact_ctx which is shared with the matrix assembly routines
*/
/*
   one regular grid per fault group (the last column of the geometry
   input).  An n-group simulation produces n separate grids; each
   group's coordinates are measured in that group's own strike/dip
   frame, so faults with different orientations still grid cleanly
*/
struct rsf_group_grid{
  int id;			/* fault group id from the geometry */
  int np;			/* number of patches in this group */
  int *idx;			/* global patch indices, geometry order */
  double *xs,*ys;		/* on-fault coordinates [m], group frame, min-shifted */
  float *buf;			/* 3*np scratch for the xyz frame writes */
  double xmin,xmax,ymin,ymax,dx,dy;
  int nx,ny,regular;
};

#define RSF_MONITOR_FLUSH 5.0	/* [s] wall clock between flushes of the monitor files */
struct rsf_out_ctx{
  struct interact_ctx *par;	/* fault geometry and medium */
  /* change/time triggered state monitor */
  PetscReal old_time,dt_monitor,adx_monitor,rdx_monitor,monitor_tmin;
  Vec Xold;
  FILE *fout_monitor;
  PetscLogDouble monitor_flushed;	/* wall clock when the monitor files were last flushed */
  /*
     optional per fault group monitor (-rsf_monitor_by_group): the same
     columns as fout_monitor, on the same cadence, but reduced over the
     patches of one group of the geometry input instead of over the whole
     fault.  mgrp_n == 0 means the feature is off and none of the arrays
     below are allocated.  mgrp_map is rank local, length medium->rn, and
     holds the group slot of each owned patch; mgrp_np holds the GLOBAL
     patch count per group, so the per group means need no extra reduction
  */
  int mgrp_n;			/* number of distinct groups, 0: off */
  int *mgrp_id;			/* group ids, first seen order, length mgrp_n */
  int *mgrp_np;			/* global patches per group, length mgrp_n */
  int *mgrp_map;		/* owned patch -> group slot, length medium->rn */
  PetscReal *mgrp_lsum,*mgrp_gsum; /* MGRP_NSUM*mgrp_n: sum slip, sum mu,
				      sum |v| */
  PetscReal *mgrp_lmx,*mgrp_gmx;   /* 3*mgrp_n: max|v|, max sigma, -min sigma */
  FILE **mgrp_fout;		/* rank 0: one file per group, length mgrp_n */
  /* periodic full-field output (stats line, velocity snapshots) */
  PetscReal next_print_time;
  int field_out;
  VecScatter gather;
  Vec gathered;
  /* slip velocity threshold crossing events */
  PetscBool track_events,slipping;
  PetscInt vel_event_index,fd_event_index; /* slots in the TS event vector, -1 if absent (fd: rsf_fd.c switch) */
  PetscReal vel_event,vel_event_hyst,event_tmin;
  int nevent;
  FILE *fout_event;
  /*
     compact per-fault slip-rate field output for later GMT
     visualization (see rsf_build_groups / rsf_TS_Monitor).  Geometry
     is written once per group to rsf_geom.gGGG.dat; the per-frame
     log10|v| field goes to tmp_rsf/rsf_vel.gGGG.NNNNNN.bin as
     xyz2grd-ready float triples, and rsf_vel.times indexes frames by
     step and time.  The cadence is a fixed number of accepted steps
     rather than model time, so frames densify automatically through
     nucleation and rupture (many small steps) and thin out through
     the long interseismic (few large steps)
  */
  PetscBool field_enable;
  PetscInt field_step_interval;	/* write a frame every this many accepted steps */
  PetscReal field_tmin;		/* [s] suppress field output before this model time */
  PetscBool field_stress;	/* with field frames: also write shear-stress
				   frames rsf_tau.gGGG.NNNNNN.bin, (x,y,tau[MPa])
				   float triples on the same cadence and frame
				   numbering (-field_stress) */
  /* SEAS-style per-station time series (-rsf_stations FILE): one
     ASCII file fltst_<name>.dat per station cell, columns
     t[s] slip[m] log10|v| tau[MPa] sigma[MPa] log10(theta[s]);
     dense output while |v| > stat_vdense, else every stat_dt */
  int nstat;			/* number of stations, 0: off */
  int *stat_cell;		/* global cell index per station */
  char **stat_name;		/* station names */
  FILE **stat_f;		/* owning-rank file handles (NULL if not owned) */
  PetscReal stat_dt;		/* max output interval [s] */
  PetscReal stat_vdense;	/* |v| above which every step is written */
  PetscReal *stat_last;		/* last output time per station */
  /* compact all-cell time series (-rsf_series_file FILE): one binary
     file, rank 0 only; header int32 magic, int32 ncell, int32 nfield;
     then per record double time[s] followed by nfield float32 arrays of
     length ncell: log10|v|[m/s], tau[MPa], log10(theta[s]), slip[m],
     sigma[MPa] (normal stress, compression positive).
     Records are taken at accepted steps only.  series_mode 0 (default):
     every series_stride-th accepted step while max|v| > series_vdense
     (stride 1 by default), else every series_dt of model time.  series_mode 1 (-rsf_series_mode 1):
     change based, a record whenever, since the last record, some
     cell's log10|v| changed by series_dlogv, or its tau or sigma by
     series_dstress, or series_dtmax of model time passed.
     series_final (-rsf_series_final) adds a record of the final
     accepted step.  Intended as training data */
  PetscBool series_enable;
  FILE *series_f;		/* rank 0 handle */
  PetscReal series_dt;		/* max output interval [s] */
  PetscReal series_vdense;	/* max|v| above which every step is written */
  PetscReal series_last;	/* last output time */
  long series_n;		/* records written */
  float *series_buf;		/* rank 0: 5*nrflt scratch */
  PetscInt series_mode;		/* 0: time and vdense, 1: change based */
  PetscInt series_stride;	/* mode 0: every n-th step while dense */
  PetscInt series_kdense;	/* mode 0: dense steps since the phase began */
  PetscReal series_dlogv;	/* mode 1: log10|v| change threshold */
  PetscReal series_dstress;	/* mode 1: tau, sigma change threshold [MPa] */
  PetscReal series_dtmax;	/* mode 1: max output interval [s] */
  PetscBool series_final;	/* write the final accepted step */
  PetscBool series_have_prev;	/* series_buf holds a written record */
  float *series_prev;		/* rank 0: 5*nrflt, last written record */
  PetscBool series_at_crossing;	/* a threshold was crossed: record this step, the start or end of an event */
  PetscBool series_skip_first;	/* restart: the file already has the record at t_restart */
  int series_nfield;		/* 5, or 6 with -rsf_two_state (log10 theta2 added) */
  PetscReal series_t_restart;	/* restart time */
  PetscBool field_slip;		/* likewise signed slip frames
				   rsf_slip.gGGG.NNNNNN.bin (x,y,slip[m]),
				   the input for off-fault stress
				   reconstruction (-field_slip) */
  int field_frame;
  FILE *fout_field_times;
  struct rsf_group_grid *groups;	/* rank 0: one per fault group */
  int ngroup;
  double *vbuf;			/* rank 0: per-patch |v| scratch, length nrflt */
  /*
    Task 1: SEAS-style event catalog, rupture-time field, and slip-budget
    diagnostic.  All three are opt-in and default off; when off none of the
    arrays below are allocated and the monitor/event hooks are no-ops.  The
    per-cell arrays are rank-local, length medium->rn (owned patches), indexed
    by local k with global patch i = medium->rs + k.
  */
  /*
     checkpoint/restart, see rsf_checkpoint.c: written every ckpt_every
     accepted steps (0: off) or ckpt_wall seconds of wall clock, after
     each dynamic phase, and after a regular end of the run
  */
  PetscInt ckpt_every;
  PetscReal ckpt_wall;		/* [s] wallclock checkpoint cadence
				   (-rsf_checkpoint_wall, 0 = off); a
				   robust companion to the step cadence,
				   whose meaning varies with problem size */
  PetscLogDouble ckpt_last_wtime;
  PetscBool ckpt_pending;	/* a checkpoint fell due while an event was in
				   progress; written at the first accepted step
				   after the arrest instead.  Checkpoints are
				   never taken mid-event: a restart from one would
				   have to reconstruct the tracker's per-event
				   state (ruptured mask, onset snapshots), which
				   the checkpoint does not carry */
  PetscInt step_offset;		/* absolute step of PETSc's step 0 (the restored
				   step on restart, 0 otherwise).  PETSc's own
				   counter is left at 0 on restart so that
				   TSSolve runs TSEventInitialize, see the
				   restart block in rsf_solve.c */
  PetscInt ckpt_step0;		/* step at (re)start; suppresses the spurious
				   re-write the monitor would otherwise emit at
				   the restart step itself (step %% ckpt_every
				   can be 0 there, and the TS time step is not
				   yet valid at that first monitor call) */
  char ckpt_file[300];
#define RSF_CKPT_MAXFILE 256
#define RSF_CKPT_NAMELEN 64
  PetscReal ckpt_t_seen;	/* latest time at which the event function was evaluated */
  PetscReal ckpt_t_event;	/* time after the last threshold crossing and its dynamic phase, if any */
  int ckpt_nfile;		/* rank 0: text output files that a restart continues */
  FILE *ckpt_f[RSF_CKPT_MAXFILE];
  char ckpt_name[RSF_CKPT_MAXFILE][RSF_CKPT_NAMELEN];
  /* read from a checkpoint, until the output is set up (rsf_restore_output) */
  PetscBool ckpt_have_extra,ckpt_rup_done;
  PetscReal ckpt_old_time,ckpt_next_print,ckpt_series_last,*ckpt_stat_last;
  PetscInt ckpt_kdense;
  int ckpt_nevent,ckpt_field_out,ckpt_nstat,ckpt_nfile_read;
  PetscInt64 ckpt_len_read[RSF_CKPT_MAXFILE],*ckpt_stat_len;
  char ckpt_name_read[RSF_CKPT_MAXFILE][RSF_CKPT_NAMELEN];
  Vec ckpt_Xold;
  PetscBool restarted;
  PetscInt ckpt_dim,ckpt_slip_mode,ckpt_law; /* stashed for the metadata */
  PetscBool cat_enable;		/* -rsf_catalog: write rsf_catalog.dat */
  PetscBool rup_enable;		/* -rsf_rupture_time: write rsf_rupture_time.dat (event 1) */
  PetscBool budget_enable;	/* -slip_budget: write rsf_slip_budget.dat */
  PetscReal rupture_vth;	/* [m/s] rupture-front threshold (default = vel_event) */
  PetscReal shear_modulus;	/* [Pa] G, for the seismic-moment sum */
  PetscReal vpl;		/* [m/s] plate rate, for the slip budget */
  PetscReal total_area;		/* [m^2] summed patch area, for the slip budget */
  FILE *fout_catalog;
  FILE *fout_budget;
  PetscReal *snap_tau0;		/* [Pa] onset shear-stress snapshot, length rn */
  PetscReal *snap_slip0;	/* [m]  onset slip snapshot, length rn */
  int       *cell_ruptured;	/* 1 if cell exceeded rupture_vth this event, length rn */
  PetscReal *rup_time;		/* [s] first-crossing time after event-1 onset, or -1; length rn */
  PetscReal peakv_local;	/* running max |v| this event on this rank [m/s] */
  PetscReal onset_time;		/* [s] onset time of the current event */
  PetscBool ev_open;		/* an onset snapshot is captured; event is open */
  int ncat;			/* completed catalog events (arrests written) */
  PetscBool rup_armed;		/* event-1 rupture-time capture is active */
  PetscBool rup_done;		/* event 1 finished; rup_time is frozen */
  /*
     optional per fault group catalog (-rsf_catalog together with
     -rsf_monitor_by_group): for every event that RSF_CATALOG_FILE
     records, one extra row per group that actually ruptured, carrying
     that group's own ruptured cells, slip, drop, moment and magnitude,
     plus the first and last time any of its cells was above
     rupture_vth.  The event brackets are the SAME global onset/arrest
     crossings, so RSF_CATALOG_FILE is unchanged and the two are row
     consistent through the shared event index.  cgrp_n == 0 means the
     feature is off and none of the arrays below are allocated.  The
     group partition itself (mgrp_n, mgrp_id, mgrp_map) is the one the
     per group monitor already built
  */
  int cgrp_n;			/* number of groups, 0: off */
  int *cgrp_id;			/* OWN copy of the group ids, length cgrp_n.  Not a
				   pointer to mgrp_id: rsf_solve calls
				   rsf_finalize_monitor_and_event BEFORE
				   rsf_finalize_catalog, so mgrp_id is already
				   freed by the time the summary below is printed */
  FILE **cgrp_fout;		/* rank 0: one file per group, length cgrp_n */
  int *cgrp_ncat;		/* rank 0: rows written per group */
  PetscReal *cgrp_peak;		/* [m/s] running max |v| this event, per group */
  PetscReal *cgrp_t0;		/* [s] first time a cell of the group ruptured */
  PetscReal *cgrp_t1;		/* [s] last such time */
  PetscReal *cg_lsum,*cg_gsum;	/* 7*cgrp_n reduction scratch (sums) */
  PetscReal *cg_lmx,*cg_gmx;	/* 4*cgrp_n (maxima) */
  PetscReal *cg_lmn,*cg_gmn;	/* 1*cgrp_n (minima) */
};
/*
   all run settings gathered up front by rsf_get_settings and consumed
   by rsf_solve_run, so that parameter handling and the solver proper
   live in separate routines; quantities that already have a natural
   home in struct med (f0, dc, vpl, v0, stop_time, print_interval,
   slip_line_dt, use_hmatrix, full_space, tri_eval_mode) are stored
   there and not duplicated here
*/

struct rsf_solve_settings{
  PetscReal shear_modulus_si,s_wave_speed_si;	    /* G [Pa], c_s [m/s] */
  PetscReal sigma_init,tau_init,vel_init,rand_amp;  /* initial conditions */
  PetscReal rtol,atol_slip,atol_psi,dt_init,dt_max; /* time stepping.  atol_psi
			defaults to RSF_AERROR_PSI, i.e. rtol alone
			controls psi; raise to ~1e-3 to keep the
			error norm from resolving the fast state relaxation
			at rupture fronts (PRZ) */
  PetscReal dt_monitor,rdx_monitor,adx_monitor,monitor_tmin; /* monitor */
  PetscReal vel_event,vel_event_hyst,event_tmin;    /* event tracking */
  PetscBool track_events;
  PetscInt field_step_interval;			    /* compact field output cadence [steps] */
  PetscReal field_tmin;				    /* [s] field output time floor */
  PetscBool field_enable;
  PetscBool monitor_by_group;	/* -rsf_monitor_by_group: per group monitor files */
  PetscBool have_ic,have_dc,have_sigma,have_law;
  PetscBool use_imex;		/* -imex: ARKIMEX with implicit local state terms (rsf_imex.c) */
  /* Task 1 outputs (all default off) */
  PetscBool cat_enable;		/* -rsf_catalog */
  PetscBool rup_enable;		/* -rsf_rupture_time */
  PetscBool budget_enable;	/* -slip_budget */
  PetscReal rupture_vth;	/* -rupture_vth [m/s]; <=0 means use vel_event */
  char geom_file[STRLEN],rsf_file[STRLEN],rsf_ic_file[STRLEN],rsf_dc_file[STRLEN],rsf_sigma_file[STRLEN],rsf_law_file[STRLEN];
};


PetscErrorCode rsf_get_settings(int,char **,struct interact_ctx *,struct rsf_solve_settings *);
PetscErrorCode rsf_solve_run(int,char **,struct interact_ctx *,struct rsf_solve_settings *);
int rsf_build_groups(struct med *,struct flt *,struct rsf_group_grid **);
void rsf_free_groups(struct rsf_group_grid *,int);
void rsf_write_group_geometry(const struct rsf_group_grid *,struct flt *,double,const char *);
PetscErrorCode rsf_finalize_event(struct rsf_out_ctx *,PetscReal,Vec);
PetscErrorCode rsf_track_after_phase(TS,struct rsf_out_ctx *,Vec);
PetscErrorCode rsf_init_monitor_and_event(struct rsf_out_ctx *,struct interact_ctx *,
						 PetscReal,PetscReal,PetscReal,PetscReal,
						 PetscReal,PetscReal,PetscReal,PetscBool,
						 PetscReal,Vec,PetscReal,
						 PetscBool,PetscInt,PetscReal,
						 struct rsf_group_grid *,int,double *,
						 PetscBool);
PetscErrorCode rsf_finalize_monitor_and_event(struct rsf_out_ctx *);
PetscErrorCode rsf_event_function(TS,PetscReal,Vec,PetscScalar *,void *);
PetscErrorCode rsf_post_event(TS,PetscInt,PetscInt[],PetscReal,Vec,PetscBool,void *);



/* context access for the domain check, whose callback has no user pointer */
extern struct interact_ctx *rsf_par_static;
#define __READ_RSF_HEADER__
#endif
