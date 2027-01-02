#ifndef FD_OPTS_H
#define FD_OPTS_H
/*
  Settings of the fully dynamic code that are not part of a routine's interface: method choices,
  memory limits, checks and diagnostics (2026-12-06; they replace the FD_* environment variables
  read before). One global instance, fd_opt, initialised with the defaults (fd_opts.c). rsf_solve
  sets it from its options (rsf_fd.c), the test drivers from the same options on their command
  lines (fd_opts_args); both through the one table of fd_opts.c. The library only reads it.
*/
#define FD_HP_CDH 0
#define FD_HP_DWN 1

struct fd_opts {
  /* reflected half-plane tables (fd_tables.c, fd_hpcdh.c, fd_hpdwn.c) */
  int hp_method;          /* -fd_hp_method cdh|dwn: Cagniard-de Hoop (default) or DWN */
  double hp_mem;          /* -fd_hp_mem: bytes per rank for a block of receiver rows' series (0: a quarter of the memory, in rsf_solve
                             divided by the ranks on the machine) */
  int hpcdh_every;        /* -fd_hpcdh_every: evaluate every lag (no anchors and interpolation; a check) */
  int hpdwn_q;            /* -fd_hpdwn_q: DWN time refinement (default 4) */
  double hpdwn_win;       /* -fd_hpdwn_win: reflected window in S times along the longest image path (1.5) */
  double hpdwn_eva;       /* -fd_hpdwn_eva: DWN evanescent cutoff (25) */
  double hpdwn_wit;       /* -fd_hpdwn_wit: DWN imaginary frequency times the window (18) */
  double hpdwn_mem;       /* -fd_hpdwn_mem: bytes for a DWN receiver block (0: a quarter of the memory) */
  /* 2-D tables (fd_tables.c) */
  double ctol;            /* -fd_ctol: compression tolerance of the dense tables, relative to each entry's
                             static envelope (1e-7; 0: no compression) */
  int force_dense;        /* -fd_force_dense: dense tables also for parallel straight pairs (a check) */
  int poly_full;          /* -fd_poly_full: dense pairs built with full windows, then compressed (a check) */
  int ct_explicit;        /* -fd_ct_explicit: lags kept explicit in the compressed tables (-1: the caller's) */
  int hp_keep;            /* -fd_hp_keep: in-plane half plane, keep every lag of the reflected window (1, default),
                             or cut the entries' windows by -fd_tol (0, before 2026-12-21) */
  int tail;               /* -fd_tail: the increments beyond each dense entry's window added to its last kept
                             lag, with the large-time series beyond the computed lags (exact for a slip rate constant over the
                             window; in-plane dense pairs; 1) */
  /* 2-D marching (fd_march.c, fd_tables.c) */
  int reorder;            /* -fd_reorder: reverse Cuthill-McKee order of the band (1, default) */
  int profile;            /* -fd_profile: time the parts of each dynamic phase */
  int verbose;            /* -fd_verbose: set-up details (DWN blocks and frequencies) */
  /* 3-D (fd3d_*.c) */
  int fd3d_nk;            /* -fd3d_nk: Newton-Krylov local solves in the test drivers (rsf_solve: -fd_nk) */
  double fd3d_kdamp;      /* -fd3d_kdamp: damping of the Jacobi sweeps (0.5) */
  int fd3d_active;        /* -fd3d_active: active-set Jacobi sweeps (1, default) */
  int fd3d_dp;            /* -fd3d_dp: partitioned dense tables of several planes (1, default) */
  double fd3d_dp_tol;     /* -fd3d_dp_tol: their tolerance (1e-10) */
  int fd3d_corners;       /* -fd3d_corners: cross tables by shared corners (1, default) */
  int strips_solver;      /* -fd_strips_solver lu|circ|bj: strips' solver (-1: by size, default) */
  int strips_trim;        /* -fd_strips_trim: trim strip cells nearer another trace (1, default) */
  int surf_jacobi;        /* -fd_surf_jacobi: Jacobi inner iteration of the virtual surface (a check) */
  int surf_aa;            /* -fd_surf_aa: Anderson acceleration of the fault-surface iteration (1, default) */
  double msurf_cut;       /* -fd_msurf_cut: experiment, fault-surface coupling within this distance only (0: off) */
  double msurf_taper;     /* -fd_msurf_taper: cosine taper beyond that cutoff (m) */
  int fd3d_h6_junction;   /* -fd3d_h6_junction 0|1|2: h6strike test geometry (1 corner, 2 branch) */
  double fd3d_h6_gap;     /* -fd3d_h6_gap: h6strike test, gap at the junction (m) */
  char fd3d_dump[256];    /* -fd3d_dump <file>: h6step test state dump (empty: none) */
  int fd3d_debug;         /* -fd3d_debug: report non-converging Jacobi solves */
  int debug_iters;        /* -fd_debug_iters: iteration counts of the surface solves */
  int strips_diag;        /* -fd_strips_diag: strips' solver statistics */
  int fd3d_dp_diag;       /* -fd3d_dp_diag: partitioned tables' statistics */
  int sig_maxit;          /* -fd_sig_maxit: at most this many friction solves per step for a consistent normal stress (2-D, rate and state) */
  int hpcdh_nohead;       /* -fd_hpcdh_nohead: leave out the S-P-S head wave (the tables before 2026-12-23; a check) */
};

extern struct fd_opts fd_opt;

/* set one setting by name (as on the command line, e.g. "-fd_hp_method") from its value's text
   (NULL or empty: 1 for a switch); returns 1 if the name is a setting, 0 otherwise, -1 for a bad
   value */
int fd_opts_set(const char *name, const char *val);
/* the name of setting k (k = 0, 1, ...; NULL beyond the last; rsf_solve looks each up in its
   options) */
const char *fd_opts_name(int k);
/* the test drivers' command line: removes every "-name value" pair (name in lower case) from argv,
   sets the settings above among them and keeps the others for fd_arg; returns the new argc;
   positional arguments (including negative numbers and "-") stay */
int fd_opts_args(int argc, char **argv);
/* a test driver's own switch given as "-name value" (fd_opts_args), NULL if not given */
const char *fd_arg(const char *name);

#endif
