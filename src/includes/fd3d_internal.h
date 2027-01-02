/* shared between the fd3d_*.c files only; what other files may use is in fd3d.h */
#ifndef FD3D_INTERNAL_H
#define FD3D_INTERNAL_H
#ifdef FD3D_MPI
#define COMM_PTR(x) ((void *)&(x)->comm)
#else
#define COMM_PTR(x) NULL
#endif
/* fd3d_kernels.c */
double fd3d_H(double x);
double fd3d_sgn(double x);
double fd3d_sq(double a);
void fd3d_L1_all(double x1, double x2, double x3, double t, double cL, double cT, double s[6]);
void fd3d_L3_all(double x1, double x2, double x3, double t, double cL, double cT, double s[6]);
/* fd3d_tables.c */
void fd3d_from_half(const struct fd3d_tab *t, double _Complex *full);
void fd3d_put_offsets(const struct fd3d_tab *t, const double *A, double _Complex *dst);
void fd3d_tab_allgather(const struct fd3d_tab *t, double _Complex *half);
/* fd3d_march.c */
void fd3d_field_hat(const struct fd3d *f, const double *x, double _Complex *out);
double fd3d_now(void);
void fd3d_step_begin(struct fd3d *f, const double *load);
int fd3d_step_solve(struct fd3d *f, const double *Hx);
int fd3d_step_solve_g(struct fd3d *f, const double *Hx, const double *guess, const char *mask);
void fd3d_step_end(struct fd3d *f);
/* fd3d_layer.c */
void fd3d_lx_inv(const struct fd3d_layer *ly, int nrow, const double _Complex *in, int nout, int st, double w, double *out);
void fd3d_fault_rows_hat(const struct fd3d_layer *ly, const double *V, double _Complex *out);
void fd3d_layer_rows_hat(const struct fd3d_layer *ly, const double *V, double _Complex *out);
int fd3d_step_layer_fft(struct fd3d *f, const double *load);
/* fd3d_surf.c */
void fd3d_frame_fault(double dip_deg, double F[3][3]);
void fd3d_to_global(double R[3][3], const double s[6], double G[3][3]);
void fd3d_surf_resp(const struct fd3d_tab *t, double F[3][3], int src_fault, int comp, const double c[3], double a1, double a2, const double X[3], int rcv_fault, const double sdir[3], int L, double *K, double *ks);
void fd3d_surf_free(struct fd3d_layer *ly);
void fd3d_lxp_apply(const struct fd3d_layer *ly, int nr, int nc, const double _Complex *T, const double _Complex *X, double _Complex *Y);
void fd3d_surf_reduce(const struct fd3d_layer *ly, double _Complex *Y, size_t n);
void fd3d_surf_apply_rows(const struct fd3d_layer *ly, int slot_kind, int lag, const double _Complex *X3, double w, double _Complex *Y3);
void fd3d_surf_A(struct fd3d_layer *ly, int nl, double hw, const double Es[3], const double *v, double *out, double _Complex *S3, double _Complex *P3);
void fd3d_surf_precond_setup(struct fd3d_layer *ly, int nl, double hw, const double Es[3]);
void fd3d_surf_precond(struct fd3d_layer *ly, const double *r, double *z, double _Complex *S3);
int fd3d_gmres(int n, void *ctx, void (*op)(void *, const double *, double *), void (*pre)(void *, const double *, double *), void (*mask)(void *, double *), const double *rhs, double *V);
int fd3d_surf_solve(struct fd3d_layer *ly, int nl, double hw, const double Es[3], const double *rhs, double *V3, double _Complex *S3, double _Complex *P3, double *tmps);
int fd3d_step_surf(struct fd3d *f, const double *load);
extern int fd3d_g_surf_skip_T2;
/* fd3d_multi.c */
int fd3d_blk_owner(int n, int i, int P);
void fd3d_dense_allgather(double *a, const int *cnt, const int *dsp, int w, int P, void *comm);
void fd3d_multi_gather(const struct fd3d_multi *m, int p, double *v);
void fd3d_multi_rows(const struct fd3d_multi *m, int p, int *i0, int *i1);
void fd3d_dtab_alloc(struct fd3d_dtab *d, int nr, const int *ridx, int nc, const int *cidx, int L, const int *rown, int rank);
void fd3d_dtab_free(struct fd3d_dtab *d);
double fd3d_dtab_bytes(const struct fd3d_dtab *d);
void fd3d_dtab_fill(struct fd3d_dtab *d, const struct fd3d_tab *t, int col, int row, const double *K, double ks, double sgn);
void fd3d_dtab_mv(const struct fd3d_dtab *d, const double *M, const double *x, double w, int rlo, int rhi, double *y);
void fd3d_dpref_build(struct fd3d_dpref *pr, const double *ring, int Lb, long hk, int n, int L, int lav);
void fd3d_dpref_free(struct fd3d_dpref *pr);
void fd3d_dtab_hist(const struct fd3d_dtab *d, const struct fd3d_dpref *pr, int rlo, int rhi, double *y);
void fd3d_multi_sbuf_out(void *ctx, const double *delta, double *out);
void fd3d_mx_hist(const struct fd3d_multi *m, int p, int q, double sg, double sn, double *Kx, double *Kn);
void fd3d_multi_prefix(struct fd3d_multi *m);
/* fd3d_strips.c */
void fd3d_rot_vec(double R[3][3], const double in[3], double out[3]);
double fd3d_dtab_lagval(const struct fd3d_dtab *d, size_t e, int l);
double fd3d_dtab_value(const struct fd3d_dtab *d, int rfull, int cfull, int l, double dt);
#endif
