/*
  fully dynamic extension of rsf_solve: data hung off rsf->fd
  (src/rsf_solve/rsf_fd.c). NULL unless -fd_mode is given. See
  fully_dynamic/docs/fd_c_design.md for the design and milestones.
*/
#ifndef FD_H
#define FD_H
#include <stdio.h>
#include "fd_fft.h"
#include "fd_tables.h"
#include "fd_segments.h"
#include "fd_march.h"
#include "fd3d.h"

struct fd_vars {
  /* options */
  PetscInt  mode;		/* 0 off (rsf->fd stays NULL), 1 dynamic phases, -1 hand-over exercise only */
  PetscReal vsw;		/* QD to FD switch slip rate [m/s] */
  PetscReal vback;		/* FD to QD return threshold [m/s], held for one window */
  PetscReal vmax_abort;		/* a dynamic phase stops with an error above this slip rate [m/s] or at a non-finite one */
  PetscReal tol;		/* window tolerance relative to the static interaction envelope */
  PetscReal ctol;		/* compression tolerance of dense tables (fd_plan.md D2) */
  PetscReal et;			/* collocation offset in units of dt_min (1 end of step, >1 Peirce-Siebrits) */
  PetscReal xi;			/* variable step: dt <= xi dc / V_max */
  PetscInt  kmax;		/* largest substep multiple (power of two) */
  PetscReal cfl;		/* beta dt_min / dx */
  /* checks and experiments (formerly environment variables; 2026-12-06) */
  PetscBool debug;		/* -fd_debug: state and step diagnostics of the phases */
  PetscBool debug_reentry;	/* -fd_debug_reentry: check the state handed back to QD */
  PetscReal surf_trim;		/* -fd_surf_trim: experiment, 3-D virtual surface only within this distance of the traces (0: all) */
  PetscBool force_msurf;	/* -fd_force_msurf: several-fault surface path even where not needed */
  PetscReal tol_dense;		/* window tolerance of non-parallel pairs (curved faults, junctions) in the whole plane, in-plane; -fd_tol if given */
  PetscBool no_poly;		/* -fd_no_poly: no joining of straight runs into polylines (2-D) */
  PetscBool mpi_allrows;	/* -fd_mpi_allrows: every rank builds all table rows (a check of the row split) */
  PetscInt  lmax;		/* cap on the window in fine-grid lags, 0 = prototype bound */
  PetscReal gate_tol;		/* static gate tolerance */
  PetscReal length_scale;	/* geometry unit in metres */
  /* medium */
  int mode2d;			/* FD_MODE_INPLANE or FD_MODE_ANTIPLANE */
  PetscBool halfplane;
  PetscBool hpdwn;              /* in-plane half plane by exact kernels (fd_plan.md M10) */
  int mpi_rank, mpi_size;        /* 2-D dense tables split by receiver rows (fd_plan.md M8) */
  PetscReal dump_mode;          /* diagnostic: rate above which the rates are written once (-fd_dump_mode) */
  int dump_done;
  PetscReal mu,nu,rho,alpha,beta,dt_min;
  PetscInt  max_steps;		/* abort a phase beyond this many steps */
  PetscInt  conv,conv_block;	/* history convolution: 2 hybrid (partitioned FFT for short, direct for long substeps), 0 direct; partition length */
  PetscReal back_eps,back_vmax;	/* quasi-steady hand-back criterion (0: off) */
  PetscInt  coarse;		/* coarse history for aligned long steps (1: on) */
  PetscReal dt_restart;		/* TS step after a phase [s] */
  PetscBool dt_restart_set;	/* -fd_dt_restart given: used in 2-D too (otherwise PETSc's step before the phase) */
  /* 3-D (fd3d_*.c): square elements on one plane */
  PetscBool dim3, mirror3;
  PetscInt nl;			/* 1: second-order time marching (Noda et al. 2020) */
  PetscInt kmax3;		/* 3-D: 1 allows steps of several substeps (experimental) */
  PetscInt layer_w, layer_m, layer_margin;	/* 3-D half space: free-surface layer (half-width and margin in fault elements, refinement) */
  PetscInt surface_opt, surf_ext, surf_m;	/* 3-D half space: 1 forces the full virtual surface; its margin in fault elements; refinement */
  PetscBool surf3;			/* the 3-D marcher uses the full virtual surface */
  PetscInt hs_static;			/* 3-D half space: whole-space dynamics with exact half-space statics (any geometry) */
  PetscReal reentry, vsw_eff;		/* re-entry hysteresis factor (3-D default 10), current switching threshold */
  PetscReal back_dyn;			/* > 0: hand back when |tau_FD - tau_QD| < back_dyn [Pa] everywhere (3-D) */
  PetscInt back_nwin;			/* for this many steps in a row (default 10) */
  PetscInt surf_grade;		/* 1 (default): surface rows fine next to the trace, widening outwards */
  PetscInt surf_extend, next3;	/* extension rows above the surface (-1: 1 if the fault reaches the surface, else 0) */
  PetscBool surf_m_default;		/* -fd_surface_m not given: refine to keep cS dt/hs >= 2 */
  struct fd3d_tab *tab3;
  struct fd3d *f3;
  int nx3, nz3;
  struct fd3d *f3b;			/* two parallel planes (stepovers): the second plane's marcher */
  struct fd3d_pair *pair3;		/* and their coupling; NULL for one plane */
  struct fd3d_multi *multi3;		/* several planes of any orientation (G2); NULL otherwise */
  struct fd3d_strips *strips3;		/* several faults of any strike, a surface strip each (H6) */
  PetscInt strips_opt;			/* -fd_strips 1: use the strips also for a shared strike */
  PetscReal surf_band;			/* -fd_surface_band: half width of a strip (m; 0: the fault's depth extent) */
  struct fd3d_msurf *msurf3;		/* several faults sharing the strike with one virtual surface (G3b) */
  struct fd3d_tab *tabm3[FD3D_MULTI_MAX];
  int nm3, off3[FD3D_MULTI_MAX];
  double sgn3[FD3D_MULTI_MAX];		/* marcher slip = sgn3 x interact's slip, per plane */
  int n3tot;				/* marcher elements over both planes (2 nx nz) */
  Vec v3a, v3b;			/* work vectors for the exact static operator */
  VecScatter sc3, scX, scV;		/* MPI: full copies on every rank of v3b, the state, the slip rates */
  Vec v3all, Xall, Vall;
  /* segments, sources (real plus images), tables, marcher system */
  struct fd_seglist *segs;
  PetscInt nsrc;
  struct fd_segment *srcseg;
  int *src_of,*src_rev;
  struct fd_pair **pairs;	/* pairs[source*nseg + receiver] */
  struct fd_sys *sys;
  PetscInt *g_of_s;		/* global element index of segment-order index */
  int M,L;			/* padded FFT length, longest window */
  double nbytes;
  /* stations written during phases */
  PetscInt nstat,stat[16];
  int sstat[16];
  FILE *fstat[16];
  /* snapshots of all elements during phases, rsf_fd_output.c */
  PetscReal snap_dt,snap_vmin,snap_next;	/* interval [s] (0: off), smallest peak slip rate [m/s], time of the next one */
  FILE *snap_f;
  float *snap_buf;
  /* accepted-step record for the history seeding */
  PetscInt nrec,irec,nrec_used;
  PetscReal *rec_t;
  double *rec_v;		/* nrec x N, segment order */
  /* state */
  PetscInt  nphase;		/* dynamic phases run so far */
  PetscInt  nflag;		/* accepted steps above vsw seen by the monitor */
  /* 2-D, for the event catalog and the rupture times: of the last dynamic phase, by global element index (NULL: not asked for) */
  PetscReal ph_vth;		/* rupture-front slip rate [m/s] */
  PetscReal *ph_vpk,*ph_t0,*ph_t1;	/* peak slip rate [m/s], first and last time at or above ph_vth [s] (-1: never) */
};
#endif
