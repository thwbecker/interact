/*
  fully dynamic extension, 3-D: one planar fault of equal square elements on a
  regular grid in a whole space, slip along one fixed in-plane direction
  (rsf_solve's fixed rake). Port of fully_dynamic/proto/tada_quad.py and fd3d.py.

  Kernels: stress response to a constant slip rate on a quadrantal fault
  (Tada 2006, GJI 164, Appendix A); a square element is four quadrants.
  Frame: fault plane x3 = 0, slip along x1, element grid axes x1 (index i,
  nx elements) and x2 (index j, nz elements). The traction computed is
  sigma_31 (shear along the slip direction).

  Tables: W[l](di, dj) = K[l] - Ks dt, K[l] = S(l dt) - S((l-1) dt), stored
  as 2-D FFTs of size Mx x Mz (powers of two >= 2n - 1); W vanishes exactly
  beyond the lag at which the S wave from an element's far corner has passed.
*/
#ifndef FD3D_H
#define FD3D_H
#include <complex.h>
#include "fd_fft.h"

/* storage precision of the tables and the history ring: double by default
   (the tests compare with the prototype at 1e-8); -DFD3D_SINGLE halves the
   memory again at about 1e-5 relative differences in slip-weakening runs */
#ifdef FD3D_SINGLE
typedef float _Complex fd3d_cplx;
#else
typedef double _Complex fd3d_cplx;
#endif

/* quadrant Green's function L_31/1 (dimensionless) and the element ramp stress */
double fd3d_L31(double x1, double x2, double x3, double t, double cL, double cT);
double fd3d_square_ramp(double x1, double x2, double x3, double t, double a, double cL, double cT, double rho);
/* full stress tensor (11, 22, 33, 12, 31, 32), comp 1 slip along x1 or 3 opening, rectangle a1 x a2 */
void fd3d_rect_ramp_tensor(double x1, double x2, double x3, double t, double a1, double a2,
                           double cL, double cT, double rho, int comp, double s[6]);

#ifdef USE_PETSC
#include <mpi.h>
#define FD3D_MPI 1
#endif
struct fd3d_tab {
  int nx, nz, Mx, Mz, L;
  /* MPI (fd_plan.md S2): the stored half spectra (tables W_hat, the marcher's history) are
     split by blocks of kx rows, rank r keeping rows xr0 .. xr0 + nxr - 1; everything else is
     replicated. Without MPI (or one rank) xr0 = 0, nxr = Mx. */
  int mpi_rank, mpi_size, xr0, nxr;
  int *rcounts, *rdispls;       /* per rank: number and offset of its rows times Mh (complex values) */
#ifdef FD3D_MPI
  MPI_Comm comm;
#endif
  double dx, dt, cL, cT, rho;
  int Mh;                       /* stored spectrum: kz = 0..Mz/2 (Hermitian half), Mx (Mz/2 + 1) values */
  fd3d_cplx *W_hat;             /* L x (Mx Mh), lag l at index l - 1 */
  double _Complex *Ks_hat;      /* static stress per unit slip, Mx Mz */
  double k1[3][3];              /* first-lag kernel on the 3 x 3 stencil, [di + 1][dj + 1] */
  double ks_self;
  int slipcomp;                 /* 1: slip along grid axis 1 (default), 2: along axis 2 */
  double *ks_off;               /* static stress per unit slip by offset, (2 nx - 1) x (2 nz - 1), [di + nx - 1][dj + nz - 1] */
  fd_fft_plan px, pz, ix, iz;   /* forward and backward 1-D plans */
  double _Complex *work;        /* Mx Mz */
};
struct fd3d_tab *fd3d_tab_create(int nx, int nz, double dx, double dt, double cL, double cT, double rho, int lmax);
/* comp 2: slip along grid axis 2 (e.g. dip slip with axis 1 along strike), traction s32 */
struct fd3d_tab *fd3d_tab_create_c(int nx, int nz, double dx, double dt, double cL, double cT, double rho, int lmax, int comp);
void fd3d_tab_free(struct fd3d_tab *t);
void fd3d_fft2(const struct fd3d_tab *t, double _Complex *a, int sign);   /* in place, unnormalised */
/* the rows 0 .. nrow - 1 (the others zero) and the columns j0 .. j0 + nj - 1 only (fd3d_*.c) */
void fd3d_fft2_part(const struct fd3d_tab *t, double _Complex *a, int sign, int nrow, int j0, int nj);
#ifdef FD3D_MPI
/* communicator for the tables created next (default: one rank, no MPI calls) */
void fd3d_set_comm(MPI_Comm comm);
#endif

/* marcher state (scalar slip) */
struct fd3d {
  struct fd3d_tab *t;
  int N, nhist, hk;
  /* free surface by a mirror image (vertical fault, slip along strike, element row 0
     adjacent to the surface): the tables cover 2 nzp rows, image row nzp - 1 - j carries
     the slip of row j. nzp = t->nz and mirror = 0 without it */
  int nzp, mirror;
  int c0, nc, *ccounts, *cdispls;   /* MPI: own columns c0 .. c0 + nc - 1 for the local solves; per-rank counts/offsets (elements) */
  /* optional external static operator (e.g. interact's exact half-space Is):
     out = Ks delta in element order; NULL: the tables' own static operator */
  void (*static_fn)(void *ctx, const double *delta, double *out);
  void *static_ctx;
  double time;
  double *delta, *V, *tau, *tau0, *sigma, *H, *work;
  fd3d_cplx *hist;              /* ring of L slices of FFT(V), half spectrum */
  double _Complex *acc;
  /* coarse history for aligned steps of Kc substeps (0: off) */
  int Kc;
  /* friction: 0 slip weakening, 1 rate and state (aging law) */
  int law;
  /* 0: piecewise-constant slip rate, end-of-step collocation (first order);
     1: second-order marching after Noda, Sato and Kurihara (2020): midpoint slip
     rates in the history, tau = H + (K1 + eta I)(V_old + V)/2 - eta V, trapezoid slip */
  int next;                     /* extension rows above the top row (surface-breaking faults), 0: none */
  int nl;
  /* operators for steps of k = 2^ik substeps (fd3d_step_k), built on first use */
  double _Complex *kop_B[8], *kop_C[8];
  double kop_self[8], kop_self_top[8];
  int generic;                  /* test: k = 1 also through the iterative k-step path */
  double kdamp;                 /* relaxation of the long-step iteration (default 0.5) */
  double *Vold;                 /* slip rates at the start of the current step */
  const double *vpres;          /* tests: prescribed fault slip rates for the next step (NULL: friction) */
  double *thnew;                /* internal: state at the end of a step being iterated (layer) */
  struct fd3d_layer *layer;     /* free-surface layer of opening elements (NULL: none) */
  double mu_s, mu_d, d0;                        /* slip weakening (uniform) */
  double *coh;                                   /* cohesion per element (NULL: none); strength coh + mu max(sigma, 0) */
  int path; double *dpath;                       /* path = 1: weakening by the accumulated slip path dpath (allocate it) */
  int sw_saturate;
  int nk;                                        /* long steps (rate and state): 1 Newton-Krylov, 0 damped Jacobi */                               /* 1: piecewise-linear strength solved exactly past d0 within a step */
  double *a, *b, *Lc, *theta, f0, V0;           /* rate and state */
  int *locked;                                  /* optional: no slip */
};
struct fd3d *fd3d_create(struct fd3d_tab *t);
/* mirror = 1: the tables were built for 2 nzp rows, see struct fd3d */
struct fd3d *fd3d_create2(struct fd3d_tab *t, int nzp, int mirror);
/* next > 0: the fault plane continues above the top row by next rows tied to row 0 (table nzp + next rows) */
struct fd3d *fd3d_create3(struct fd3d_tab *t, int nzp, int mirror, int next);
void fd3d_free(struct fd3d *f);
/* one fine step with an optional extra load (Pa, N values, may be NULL); returns Jacobi iterations */
int fd3d_step(struct fd3d *f, const double *load);
/* free-surface layer for a vertical strike-slip fault with its mirror image (fd_plan.md,
   stage A): opening-only rectangles on the surface plane z = 0, zero normal traction at
   their centres. Dense real-space tables in this first version (small problems, tests).
   Geometry: fault plane y = 0, strike along x, fault element (i, j) centred at
   (x0f + (i + 1/2) dx, 0, -(j + 1/2) dx); layer element (p, q) centred at
   (xs0 + (p + 1/2) hx, ys0 + (q + 1/2) hy, 0). */
struct fd3d_layer {
  int ns, nxs, nys, L, hk, nhist;
  double hx, hy, xs0, ys0, x0f, eta_p;
  double *Wss, *Kss, *Wfs, *Kfs, *Wsf, *Ksf;   /* [l][rcv][src]: layer<-layer, layer<-fault (with image), fault<-layer */
  double *K1ss, *K1fs, *K1sf;                    /* first lags */
  double *V, *Vold, *delta, *H, *tau;            /* layer opening rates, opening, known part, normal traction */
  double *hs, *hf;                               /* history rings of midpoint rates: layer (L x ns), fault (L x N) */
  double *Bss_lu; int *piv;                      /* factorised layer self operator */
  /* FFT-structured version (fft = 1): the layer is a narrow strip on a lattice of hx = dx/m
     along strike; layer-layer tables 2-D Toeplitz (Mx2 x My2), fault<->layer tables Toeplitz
     along strike (Mx) with dense (fault row) x (layer row) blocks per wavenumber */
  int fft, m, Mx, Mh, Mx2, My2, Mh2, nx, nz;
  double c0;
  fd_fft_plan pf, pb, pf2x, pb2x, pf2y, pb2y;
  double _Complex *Wss2, *Kss2, *K1ss2;          /* [l][Mx2*Mh2], half spectra in y */
  double _Complex *Wfs_h, *Kfs_h, *K1fs_h;       /* [l][k][q][j], k < Mh */
  double _Complex *Wsf_h, *Ksf_h, *K1sf_h;       /* [l][k][j][q] */
  double _Complex *hs2, *hsx, *hfx;              /* rings: layer 2-D, layer rows, fault rows (spectral) */
  double self_ss;                                /* self coefficient of the first-lag layer operator */
  long n_steps, n_outer, n_inner;                /* iteration statistics */
  /* full surface (surf = 1, dipping faults, no mirror): three unknowns per surface element
     (slip along x, along y, opening), zero traction (sxz, syz, szz); fault receivers carry
     the shear traction along the slip and the normal traction (tension positive) */
  int surf, fcomp;                               /* fcomp: 1 strike slip, 2 dip slip */
  double dip, ytop, ztop;                        /* fault: dip, top edge line (y, z) */
  double _Complex *T2[5][3];                     /* surface-surface: (0,0) (0,1) (1,0) (1,1) (2,2); [W lags | Ks | K1]; [k][q'][q] */
  double *yc, *wy, *self_c;                      /* row centres and widths; first-lag self coefficients [comp][row] */
  int k0, nk, mpi_size;                          /* MPI: this rank's along-strike wavenumbers of the surface tables */
  double _Complex *pre_lu; int *pre_piv;        /* the surface solve's preconditioner: LU of the first-lag blocks per own wavenumber */
#ifdef FD3D_MPI
  MPI_Comm comm;
#endif
  double _Complex *Tfs[3][3];                    /* fault -> surface traction c: [k][q][j] */
  double _Complex *Tsf[2][3][3];                 /* surface comp c -> fault traction r (0 shear, 1 normal): [k][j][q] */
  double self_sh, self_op;                       /* first-lag self coefficients: surface shear, opening */
  double *V3, *Vold3, *delta3, *H3;              /* surface unknowns, 3 x ns (component major) */
  double _Complex *h2_3, *hsx3;                  /* rings: 3 components */
  double *sig0, *tn;                             /* fault: normal stress at the phase start, normal traction change */
  void (*static_n_fn)(void *ctx, const double *delta, double *out);   /* exact static normal traction (e.g. -In delta) */
  int normal_coupling;                           /* 1: the fault's normal stress follows tn (default 1 in tests) */
  void *static_n_ctx;
};
struct fd3d_layer *fd3d_layer_create(struct fd3d *f, double x0f, int nxs, int nys, double hx, double hy,
                                     double xs0, double ys0, int L);
void fd3d_layer_free(struct fd3d_layer *ly);
/* FFT version: strip of nys rows of width hx = dx/m centred on the trace (y from -nys hx/2),
   nxs columns starting at xs0 (on the lattice relative to the fault's x0f), window L */
struct fd3d_layer *fd3d_layer_create_fft(struct fd3d *f, double x0f, int m, int nxs, int nys, double xs0, int L);
/* full virtual surface for a planar fault of any dip (no mirror): fault element (i, j) centred at
   (x0f + (i + 1/2) dx, ytop - (j + 1/2) dx cos(dip), ztop - (j + 1/2) dx sin(dip)), slip fcomp
   (1 strike, 2 dip, in the fault frame e1 = x, e2 = up dip; fsign -1 reverses the marcher's slip
   direction); surface lattice dx/m starting at (xs0, ys0) with nxs x nys elements */
struct fd3d_layer *fd3d_surf_create(struct fd3d *f, double x0f, double ytop, double ztop, double dip_deg, int fcomp,
                                    int m, int nxs, int nys, double xs0, double ys0, int L, double fsign);
/* the same with rows of given centres yc[q] and widths wy[q] (graded rows, e.g. fine next to the trace) */
struct fd3d_layer *fd3d_surf_create_rows(struct fd3d *f, double x0f, double ytop, double ztop, double dip_deg, int fcomp,
                                         int m, int nxs, int nys, double xs0, const double *yc, const double *wy, int L, double fsign);
int fd3d_step_layer(struct fd3d *f, const double *load);

/* two parallel planes (stepovers, fd_plan.md P1): marchers f[0] and f[1] on the same table
   (same lattice; elements outside a segment locked), plane 1 at normal offset W (along the
   source frame's e3) from plane 0. The cross interaction enters explicitly (the planes must be
   farther apart than one P-wave step: checked at creation). Shear and normal traction from the
   other plane; with normal_coupling the friction sees sigma = sig0 - tn. With exact statics
   (f->static_fn) the static cross part must be in static_fn (both planes' slips); otherwise it
   comes from the cross tables. */
struct fd3d_pair {
  struct fd3d *f[2];
  double W, k1c;
  fd3d_cplx *Wsh[2], *Wno[2];                    /* index q: source plane q to receiver 1 - q */
  double _Complex *Ksh[2], *Kno[2];
  double *ks_off[2][2];                          /* static [shear, normal] per unit slip by offset (as the table's ks_off), source plane q */
  int normal_coupling;
  double *sig0[2], *tn[2];
  /* optional exact statics: shear traction on both planes from both planes' slips (e.g. interact's
     Is); the marchers' own static_fn are then set to return these parts */
  void (*static_fn)(void *ctx, const double *delta0, const double *delta1, double *out0, double *out1);
  void *static_ctx;
  double *sbuf[2];
  /* optional exact static normal traction of plane p from both planes' slips (tension positive) */
  void (*static_n_fn)(void *ctx, int p, const double *delta_other, const double *delta_own, double *out);
  void *static_n_ctx;
};
struct fd3d_pair *fd3d_pair_create(struct fd3d *f0, struct fd3d *f1, double W, int comp);
void fd3d_pair_free(struct fd3d_pair *pp);
int fd3d_pair_step(struct fd3d_pair *pp, const double *load0, const double *load1);

/* one step of k = 1, 2, 4, ..., 64 fine substeps (k = 1: fd3d_step); returns iterations,
   -1 on bad arguments, -2 if the iteration did not converge (state unchanged: retry with smaller k) */
int fd3d_step_k(struct fd3d *f, const double *load, int k);
void fd3d_push(struct fd3d *f, const double *V);   /* one slice into the history ring */
void fd3d_reset(struct fd3d *f);                   /* empty history, zero slip and time */

/* several planar faults of any orientation, whole space (fd_plan.md G1) */
#define FD3D_MULTI_MAX 8
struct fd3d_mplane {
  double O[3];          /* corner of cell (0, 0) at the top (strike origin, up-dip edge) */
  double E[3][3];       /* rows: e1 (strike), e2 (up dip), e3 = e1 x e2 */
  double dx;            /* cell size */
  int comp;             /* slip along e1 (1) or e2 (2) */
  int mirror;           /* half space by the free-surface image (vertical strike-slip plane, top row at z = 0;
                           its marcher created with fd3d_create2(t, nz, 1) on a table of 2 nz rows) */
};
struct fd3d_dtab {      /* dense coupling, active receivers x active sources (fd_plan.md H6 step 6) */
  int nr, nc, L;        /* stored rows and columns (active cells only), lags */
  int *ridx, *cidx;     /* stored row / column -> index in the full receiver / source vector */
  double *Ks, *K1;      /* static slope and first lag (own rows, nrl x nc) */
  /* MPI (fd_plan.md H7): the lag data below are kept for this rank's rows only; rown: owner of
     each stored row, lrow: its local row (-1: another rank's), nrl local rows */
  int *rown, *lrow, nrl;
  int *lo, *hi;         /* per local entry (nrl x nc): lags lo..hi (1-based) hold the nonzero increments; hi < lo: none */
  size_t *woff;         /* per local entry: offset of lag lo in W */
  double *W;            /* packed increments minus the static slope times dt */
  size_t nw, nwcap;
  /* domain partitioning (fd_plan.md gate 2, D1): outside the wavefront strips the increments
     are a quadratic in the lag (a constant before the first arrival, a quadratic between the P
     and the S strip of each source and image); per local entry nm[e] runs of lags are kept as
     coefficients (mid[moff[e] ..], in increasing lag order), the other lags explicitly in W */
  int dp;               /* 1: partitioned */
  unsigned char *nm;
  size_t *moff;
  struct fd3d_dpmid { int a, b; double c[3]; } *mid; /* lags a..b (1-based), c: coefficients of 1, y, y^2, y = l/FD3D_DP_LNORM */
  size_t nmd, nmdcap;
  double *wk;           /* work space (L) */
  size_t nent, nmid, nlag_win; /* statistics: entries, entries with a middle, lags of the dense windows */
  size_t nmaxed;        /* statistics: entries that used all FD3D_DP_MAXMID runs */
};
#define FD3D_DP_LNORM 1024.0
/* prefix moments of one source's history for the partitioned tables: P[k][m] = sum over lags
   l = 2..m of y_l^k v(l), y_l = l/FD3D_DP_LNORM, k = 0, 1, 2, m = 0..L (n values each) */
struct fd3d_dpref {
  int n, L, lav;
  double *P;            /* (3 x (L + 1) x n) */
  const double **vl;    /* vl[l]: the source vector at lag l, l = 2..lav */
};
struct fd3d_mpair {     /* source q to receiver p, dense, receiver x source */
  int L, nr, ns, has_k1;
  /* MPI (fd_plan.md H7): the lag tables Ws, Wn hold this rank's receiver rows r0 .. r0 + nrl - 1
     only (L x nrl x ns); the static and first-lag blocks Ks, Kn, K1s, K1n are complete on every
     rank (nr x ns). One rank: r0 = 0, nrl = nr. */
  int r0, nrl;
  /* the lag tables as partitioned dense tables (gate 2, D1): rows = receiver cells (own rows
     only), columns = source cells; Ks, Kn, K1s, K1n point into them */
  struct fd3d_dtab hs, hn;
  double *Ks, *Kn, *K1s, *K1n;
};
struct fd3d_multi;
struct fd3d_multi_slot { struct fd3d_multi *m; int p; };
struct fd3d_multi {
  int np, implicit, maxit, last_iters, Lb;
  /* MPI (fd_plan.md H7): the planes' tables share one communicator; the receiver rows of plane p
     are split in blocks, rank r owning rows rdsp[p][r] .. rdsp[p][r] + rcnt[p][r] - 1 */
  int mpi_rank, mpi_size;
  int *rcnt[FD3D_MULTI_MAX], *rdsp[FD3D_MULTI_MAX];
  struct fd3d_dpref pr[FD3D_MULTI_MAX];          /* prefix moments of the planes' histories (gate 2) */
#ifdef FD3D_MPI
  MPI_Comm comm;
#endif
  long hk;
  double tol;
  struct fd3d *f[FD3D_MULTI_MAX];
  struct fd3d_mplane g[FD3D_MULTI_MAX];
  struct fd3d_mpair c[FD3D_MULTI_MAX][FD3D_MULTI_MAX];
  double *ring[FD3D_MULTI_MAX];          /* real-space history slices per plane */
  int normal_coupling;
  double *sig0[FD3D_MULTI_MAX], *tn[FD3D_MULTI_MAX];
  /* optional exact statics: shear on every plane from all planes' slips (fills out[p]) */
  void (*static_fn)(void *ctx, double **delta, double **out);
  void *static_ctx;
  double *sbuf[FD3D_MULTI_MAX];
  struct fd3d_multi_slot slot[FD3D_MULTI_MAX];
  /* optional exact static normal traction (tension positive) of plane p from all slips */
  void (*static_n_fn)(void *ctx, int p, double **delta, double *out);
  void *static_n_ctx;
};
struct fd3d_multi *fd3d_multi_create(int np, struct fd3d **f, const struct fd3d_mplane *geom);
void fd3d_multi_free(struct fd3d_multi *m);
void fd3d_multi_reset(struct fd3d_multi *m);
void fd3d_multi_push(struct fd3d_multi *m, double **V);
int fd3d_multi_step(struct fd3d_multi *m, double **load);

/* several faults sharing the strike direction with one virtual surface (fd_plan.md G3b) */
struct fd3d_msurf {
  int nf, last_iters;
  struct fd3d *f[FD3D_MULTI_MAX];
  struct fd3d_layer *ly[FD3D_MULTI_MAX];   /* ly[0]: the surface (tables, state, rings); ly[k]: fault k <-> surface */
  double fsg[FD3D_MULTI_MAX];              /* marcher slip sign per fault (as fsign of fd3d_surf_create) */
  struct fd3d_multi *mx;                    /* fault <-> fault dense tables (nf > 1); its static_fn: exact shear statics */
  void (*static_n_fn)(void *ctx, int k, double **delta, double *out);   /* exact static normal traction of fault k */
  void *static_n_ctx;
};
struct fd3d_msurf *fd3d_msurf_create(int nf, struct fd3d **f, const double *ytop, const double *ztop, const double *dip_deg,
                                     const double *fsign, int fcomp, double x0f, int m, int nxs, int nys, double xs0,
                                     const double *yc, const double *wy, int L);
void fd3d_msurf_free(struct fd3d_msurf *s);
int fd3d_msurf_step(struct fd3d_msurf *s, double **load);
/* H6 (fd_plan.md): generic response of a receiver to a source rectangle in global frames, and its frame check */
void fd3d_elem_resp(const struct fd3d_tab *t, const double c[3], double R[3][3], int comp, double a1, double a2,
                    const double X[3], const double n[3], int nr, double dirs[][3], int L, double *K, double *ks);
double fd3d_h6_frame_check(const struct fd3d_tab *t, double dip_deg, int fcomp, double fsign, double strike_deg, double hs);
/* H6 step 2: per-fault strips. Fault k lives in its local frame (x along strike, y horizontal
   towards the up-dip side, z up), mapped to global by X = O[k] + x u + y v + z ez with
   u = (cos th, sin th, 0), v = (-sin th, cos th, 0); its strip is the one-fault surface layer
   ly[k] (fd3d_surf_create_rows) in that frame. A strip cell is active where fault k's trace is
   the nearest (horizontal distance to the trace segments; ties to the lower index). Dense
   tables between different faults and strips (L lags of step increments minus the static
   slope times dt, as the layer tables; the static slope; and the first lag S(dt)):
   fs[q][k]: fault q -> strip k (3 ns_k x N_q), sf[k][q]: strip k -> fault q (2 N_q x 3 ns_k:
   shear along the marcher's slip direction, normal), ss[j][k]: strip j -> strip k
   (3 ns_k x 3 ns_j); components of a strip in its own frame (x, y, opening). */

struct fd3d_strips {
  int nf, L;
  struct fd3d *f[FD3D_MULTI_MAX];
  struct fd3d_layer *ly[FD3D_MULTI_MAX];
  double O[FD3D_MULTI_MAX][3], th[FD3D_MULTI_MAX], fsg[FD3D_MULTI_MAX];
  char *active[FD3D_MULTI_MAX];                 /* per strip cell (p nys + q): 1 active, 0 masked */
  double ta[FD3D_MULTI_MAX][3], tb[FD3D_MULTI_MAX][3];   /* trace end points (global) */
  double *xg[FD3D_MULTI_MAX];                   /* global centres of the strip cells (3 per cell) */
  double *fg[FD3D_MULTI_MAX];                   /* global centres of the fault cells (3 per cell) */
  struct fd3d_dtab fs[FD3D_MULTI_MAX][FD3D_MULTI_MAX], sf[FD3D_MULTI_MAX][FD3D_MULTI_MAX], ss[FD3D_MULTI_MAX][FD3D_MULTI_MAX];
  struct fd3d_multi *mx;                        /* fault <-> fault (dense, whole space; G1), nf > 1 */
  int Lb; long hk;                              /* real-space rings of the pushed slices (the dense couplings' history) */
  double *sring[FD3D_MULTI_MAX], *fring[FD3D_MULTI_MAX];
  double *lu; int *lpiv, *aidx, na;              /* the strips' first-lag operator over active cells, LU (direct solve) */
  /* block-Jacobi preconditioner of the iterative strip solve (fd_plan.md H8): each strip's own
     first-lag operator over its active cells as a band matrix (cells along strike, across,
     components), LU-factorised; bpos: band index -> index in the strip's vector */
  double *bab[FD3D_MULTI_MAX];
  int *bpiv[FD3D_MULTI_MAX], *bpos[FD3D_MULTI_MAX], bn[FD3D_MULTI_MAX], bkl[FD3D_MULTI_MAX], bR[FD3D_MULTI_MAX];
  int solver;                                    /* 0: dense LU, 1: GMRES circulant, 2: GMRES block-Jacobi (band LU) */
  long n_solves, n_gmres;
  /* MPI (fd_plan.md H7): owners of the receiver cells of the dense couplings (fault cells in the
     blocks of fd3d_multi, active strip cells in blocks of equal count; -1: masked); the lists of
     full receiver indices in rank order for gathering the known parts */
  int mpi_rank, mpi_size;
  int *fown[FD3D_MULTI_MAX], *sown[FD3D_MULTI_MAX];
  struct fd3d_dpref pf[FD3D_MULTI_MAX], ps[FD3D_MULTI_MAX];  /* prefix moments of fault and strip histories (gate 2) */
  int *sg_idx[FD3D_MULTI_MAX], *sg_cnt[FD3D_MULTI_MAX], *sg_dsp[FD3D_MULTI_MAX];
#ifdef FD3D_MPI
  MPI_Comm comm;
#endif
  int last_iters, n_steps, n_outer, n_inner;
  void (*static_n_fn)(void *ctx, int k, double **delta, double *out);   /* exact static normal traction of fault k (optional) */
  void *static_n_ctx;
};
int fd3d_strips_step(struct fd3d_strips *s, double **load);
struct fd3d_strips *fd3d_strips_create(int nf, struct fd3d **f, const double *th_deg, const double (*O)[3],
                                       const double *x0f, const double *ytop, const double *ztop, const double *dip_deg,
                                       const double *fsign, int fcomp, int m, const int *nxs, const int *nys,
                                       const double *xs0, const double **yc, const double **wy, int L);
void fd3d_strips_free(struct fd3d_strips *s);
int fd3d_h6_strips_check(int verbose);
double fd3d_h6_step_check(int nsteps, int sw, double th_deg, int verbose);
int fd3d_h6_strike_run(double ang, int m, int nsteps, double *tau, int verbose);
double fd3d_strips_memory(const struct fd3d_strips *s);
double fd3d_multi_memory(const struct fd3d_multi *m, double *win);
/* tests: exact (hexadecimal) dumps for byte comparisons */
void fd3d_dump_state(const char *fn, const char *mode, int nf, struct fd3d **f);
void fd3d_dump_vec(const char *fn, const char *tag, int n, const double *v);
#endif
