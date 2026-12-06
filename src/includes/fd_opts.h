#ifndef FD_OPTS_H
#define FD_OPTS_H
/*
  Settings of the fully dynamic code that are not part of a routine's interface: method choices,
  memory limits, diagnostics (2026-12-06; they replace the FD_* environment variables read before).
  One global instance, fd_opt, set to its defaults at start-up (static initialisation in
  fd_opts.c). rsf_solve sets it from its -fd_* options (rsf_fd.c), the test drivers from the same
  options on their command lines (fd_opts_args). The library only reads it.
*/
#define FD_HP_CDH 0
#define FD_HP_DWN 1

struct fd_opts {
  /* reflected half-plane tables (fd_tables.c, fd_hpcdh.c, fd_hpdwn.c) */
  int hp_method;          /* -fd_hp_method cdh|dwn: Cagniard-de Hoop (default) or DWN */
  double hp_mem;          /* -fd_hp_mem: bytes for a block of receiver rows' series (0: a quarter of the memory) */
  int hpcdh_every;        /* -fd_hpcdh_every: evaluate every lag (no anchors and interpolation; a check) */
  int hpdwn_q;            /* -fd_hpdwn_q: DWN time refinement (default 4) */
  double hpdwn_win;       /* -fd_hpdwn_win: reflected window in S times along the longest image path (1.5) */
  double hpdwn_eva;       /* -fd_hpdwn_eva: DWN evanescent cutoff (25) */
  double hpdwn_wit;       /* -fd_hpdwn_wit: DWN imaginary frequency times the window (18) */
  double hpdwn_mem;       /* -fd_hpdwn_mem: bytes for a DWN receiver block (0: a quarter of the memory) */
  /* tables (fd_tables.c) */
  double ctol;            /* -fd_ctol: compression tolerance of the dense tables, relative to each entry's
                             static envelope (1e-7; 0: no compression) */
  int force_dense;        /* -fd_force_dense: dense tables also for parallel straight pairs (a check) */
  int poly_full;          /* -fd_poly_full: dense pairs built with full windows, then compressed (a check) */
  int ct_explicit;        /* -fd_ct_explicit: lags kept explicit in the compressed tables (-1: the caller's) */
  /* marching (fd_march.c) */
  int reorder;            /* -fd_reorder: reverse Cuthill-McKee order of the band (1, default) */
  int profile;            /* -fd_profile: time the parts of each dynamic phase */
  int verbose;            /* -fd_verbose: set-up details (DWN blocks and frequencies) */
};

extern struct fd_opts fd_opt;

/* the test drivers' command line: removes the options above, each with its value, from argv,
   sets them, returns the new argc. Other arguments, including unknown -fd_ ones, are left in place. */
int fd_opts_args(int argc, char **argv);

#endif
