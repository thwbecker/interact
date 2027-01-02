/* 3-D fully dynamic extension, free surface as a layer of elements next to a vertical fault; see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- free-surface layer (stage A, dense first version) ---------------- */

/* frames: fault e1 = x, e2 = z (up), e3 = -y; layer e1 = x, e2 = y, e3 = z */
static void lay_resp(const struct fd3d_tab *t, int src_fault, double sx, double sy, double sz, double a1, double a2,
    double rx, double ry, double rz, int rcv_fault, int L, double *K, double *ks)
{
  double s[6], T1, T2, v, vprev = 0.0, late[2];
  double x1, x2, x3;
  int l, q;
  if(src_fault){
    x1 = rx - sx;
    x2 = rz - sz;
    x3 = -(ry - sy);
  } else{
    x1 = rx - sx;
    x2 = ry - sy;
    x3 = rz - sz;
  }
  T1 = 3.0*(sqrt((rx - sx)*(rx - sx) + (ry - sy)*(ry - sy) + (rz - sz)*(rz - sz)) + 4.0*(a1 + a2))/t->cT + 10.0*t->dt;
  T2 = 2.0*T1;
  for(q = 0; q < 2; q++){
    fd3d_rect_ramp_tensor(x1, x2, x3, q ? T2 : T1, a1, a2, t->cL, t->cT, t->rho, src_fault ? 1 : 3, s);
    /* traction: fault receiver -> strike traction e1F.sigma.e3F; layer receiver -> sigma_zz */
    if(src_fault)
      late[q] = rcv_fault ? s[4] : s[1];       /* fault frame: s31 (= e1 . sigma . e3), s22 = sigma_zz */
    else
      late[q] = rcv_fault ? -s[3] : s[2];               /* layer frame: -s12 = e1 . sigma . (0,-1,0), s33 */
  }
  *ks = (late[1] - late[0])/(T2 - T1);
  for(l = 1; l <= L; l++){
    fd3d_rect_ramp_tensor(x1, x2, x3, l*t->dt, a1, a2, t->cL, t->cT, t->rho, src_fault ? 1 : 3, s);
    if(src_fault)
      v = rcv_fault ? s[4] : s[1];
    else
      v = rcv_fault ? -s[3] : s[2];
    K[l - 1] = v - vprev;
    vprev = v;
  }
}

/* dense LU without pivoting problems for the small layer operator: partial pivoting */
static int lu_factor(int n, double *A, int *piv)
{
  int i, j, k, p;
  double m;
  double tmp;
  double fct;
  for(k = 0; k < n; k++){
    m = 0.0;
    p = k;
    for(i = k; i < n; i++)
      if(fabs(A[(size_t)i*n + k]) > m){
        m = fabs(A[(size_t)i*n + k]);
        p = i;
      }
    if(m == 0.0)
      return -1;
    piv[k] = p;
    if(p != k)
      for(j = 0; j < n; j++){
        tmp = A[(size_t)k*n + j];
        A[(size_t)k*n + j] = A[(size_t)p*n + j];
        A[(size_t)p*n + j] = tmp;
      }
    for(i = k + 1; i < n; i++){
      fct = A[(size_t)i*n + k]/A[(size_t)k*n + k];
      A[(size_t)i*n + k] = fct;
      for(j = k + 1; j < n; j++)
        A[(size_t)i*n + j] -= fct*A[(size_t)k*n + j];
    }
  }
  return 0;
}
/* forward and back substitution with an LU factorisation and its pivots (small dense blocks) */
static void lu_solve(int n, const double *A, const int *piv, double *b)
{
  int i, j;
  double tmp;
  for(i = 0; i < n; i++){
    if(piv[i] != i){
      tmp = b[i];
      b[i] = b[piv[i]];
      b[piv[i]] = tmp;
    }
  }
  for(i = 0; i < n; i++)
    for(j = 0; j < i; j++)
      b[i] -= A[(size_t)i*n + j]*b[j];
  for(i = n - 1; i >= 0; i--){
    for(j = i + 1; j < n; j++)
      b[i] -= A[(size_t)i*n + j]*b[j];
    b[i] /= A[(size_t)i*n + i];
  }
}

/* the free-surface layer of a vertical fault (fd3d.h), dense version: nxs x nys surface cells of
   hx x hy from (xs0, ys0), dense fault-surface and surface-surface lag tables (window L) */
struct fd3d_layer *fd3d_layer_create(struct fd3d *f, double x0f, int nxs, int nys, double hx, double hy,
    double xs0, double ys0, int L)
{
  const struct fd3d_tab *t = f->t;
  struct fd3d_layer *ly;
  int N = f->N, ns = nxs*nys, a, b, l, nz = f->nzp;
  double dx = t->dx, *K = (double *)malloc(sizeof(double)*L), ks, *K2 = (double *)malloc(sizeof(double)*L), ks2;
  double sx;
  double sy;
  double rx;
  double ry;
  double rz;
  double sz;
  if(!f->mirror)
    return NULL;                       /* the layer completes the mirror image */
  ly = (struct fd3d_layer *)calloc(1, sizeof(*ly));
  ly->ns = ns;
  ly->nxs = nxs;
  ly->nys = nys;
  ly->L = L;
  ly->hx = hx;
  ly->hy = hy;
  ly->xs0 = xs0;
  ly->ys0 = ys0;
  ly->x0f = x0f;
  ly->eta_p = 0.5*t->rho*t->cL;
  ly->Wss = calloc((size_t)L*ns*ns, sizeof(double));
  ly->Kss = calloc((size_t)ns*ns, sizeof(double));
  ly->Wfs = calloc((size_t)L*ns*N, sizeof(double));
  ly->Kfs = calloc((size_t)ns*N, sizeof(double));
  ly->Wsf = calloc((size_t)L*N*ns, sizeof(double));
  ly->Ksf = calloc((size_t)N*ns, sizeof(double));
  for(a = 0; a < ns; a++){                          /* sources: layer elements */
    sx = xs0 + (a/nys + 0.5)*hx;
    sy = ys0 + (a%nys + 0.5)*hy;
    for(b = 0; b < ns; b++){
      rx = xs0 + (b/nys + 0.5)*hx;
      ry = ys0 + (b%nys + 0.5)*hy;
      lay_resp(t, 0, sx, sy, 0.0, 0.5*hx, 0.5*hy, rx, ry, 0.0, 0, L, K, &ks);
      ly->Kss[(size_t)b*ns + a] = ks;
      for(l = 0; l < L; l++)
        ly->Wss[((size_t)l*ns + b)*ns + a] = K[l] - ks*t->dt;
    }
    for(b = 0; b < N; b++){
      rx = x0f + (b/nz + 0.5)*dx;
      rz = -(b%nz + 0.5)*dx;
      lay_resp(t, 0, sx, sy, 0.0, 0.5*hx, 0.5*hy, rx, 0.0, rz, 1, L, K, &ks);
      ly->Ksf[(size_t)b*ns + a] = ks;
      for(l = 0; l < L; l++)
        ly->Wsf[((size_t)l*N + b)*ns + a] = K[l] - ks*t->dt;
    }
  }
  for(a = 0; a < N; a++){                           /* sources: fault elements plus their images */
    sx = x0f + (a/nz + 0.5)*dx;
    sz = -(a%nz + 0.5)*dx;
    for(b = 0; b < ns; b++){
      rx = xs0 + (b/nys + 0.5)*hx;
      ry = ys0 + (b%nys + 0.5)*hy;
      lay_resp(t, 1, sx, 0.0, sz, 0.5*dx, 0.5*dx, rx, ry, 0.0, 0, L, K, &ks);
      lay_resp(t, 1, sx, 0.0, -sz, 0.5*dx, 0.5*dx, rx, ry, 0.0, 0, L, K2, &ks2);
      ly->Kfs[(size_t)b*N + a] = ks + ks2;
      for(l = 0; l < L; l++)
        ly->Wfs[((size_t)l*ns + b)*N + a] = K[l] + K2[l] - (ks + ks2)*t->dt;
    }
  }
  free(K);
  free(K2);
  ly->K1ss = malloc(sizeof(double)*(size_t)ns*ns);
  ly->K1fs = malloc(sizeof(double)*(size_t)ns*N);
  ly->K1sf = malloc(sizeof(double)*(size_t)N*ns);
  for(a = 0; a < ns*ns; a++)
    ly->K1ss[a] = ly->Wss[a] + ly->Kss[a]*t->dt;
  for(a = 0; a < ns*N; a++){
    ly->K1fs[a] = ly->Wfs[a] + ly->Kfs[a]*t->dt;
    ly->K1sf[a] = ly->Wsf[a] + ly->Ksf[a]*t->dt;
  }
  /* the layer's self operator for the current step: first order K1ss, NL (K1ss + E)/2 - E */
  ly->Bss_lu = malloc(sizeof(double)*(size_t)ns*ns);
  ly->piv = malloc(sizeof(int)*ns);
  for(a = 0; a < ns*ns; a++)
    ly->Bss_lu[a] = f->nl ? 0.5*ly->K1ss[a] : ly->K1ss[a];
  if(f->nl)
    for(a = 0; a < ns; a++)
      ly->Bss_lu[(size_t)a*ns + a] -= 0.5*ly->eta_p;
  if(lu_factor(ns, ly->Bss_lu, ly->piv) != 0){
    fd3d_layer_free(ly);
    return NULL;
  }
  ly->V = calloc(ns, sizeof(double));
  ly->Vold = calloc(ns, sizeof(double));
  ly->delta = calloc(ns, sizeof(double));
  ly->H = calloc(ns, sizeof(double));
  ly->tau = calloc(ns, sizeof(double));
  ly->hs = calloc((size_t)L*ns, sizeof(double));
  ly->hf = calloc((size_t)L*N, sizeof(double));
  return ly;
}

/* free a surface layer (either kind) */
void fd3d_layer_free(struct fd3d_layer *ly)
{
  if(!ly)
    return;
  if(ly->surf){
    fd3d_surf_free(ly);
    return;
  }
  if(ly->fft){
    free(ly->Wss2);
    free(ly->Kss2);
    free(ly->K1ss2);
    free(ly->Wfs_h);
    free(ly->Kfs_h);
    free(ly->K1fs_h);
    free(ly->Wsf_h);
    free(ly->Ksf_h);
    free(ly->K1sf_h);
    free(ly->hs2);
    free(ly->hsx);
    free(ly->hfx);
    fd_fft_plan_destroy(ly->pf);
    fd_fft_plan_destroy(ly->pb);
    fd_fft_plan_destroy(ly->pf2x);
    fd_fft_plan_destroy(ly->pb2x);
    fd_fft_plan_destroy(ly->pf2y);
    fd_fft_plan_destroy(ly->pb2y);
  }
  free(ly->Wss);
  free(ly->Kss);
  free(ly->Wfs);
  free(ly->Kfs);
  free(ly->Wsf);
  free(ly->Ksf);
  free(ly->K1ss);
  free(ly->K1fs);
  free(ly->K1sf);
  free(ly->Bss_lu);
  free(ly->piv);
  free(ly->V);
  free(ly->Vold);
  free(ly->delta);
  free(ly->H);
  free(ly->tau);
  free(ly->hs);
  free(ly->hf);
  free(ly);
}

/* dense matrix-vector product y += w A x */
static void mv(int nr, int nc, const double *A, const double *x, double w, double *y)   /* y += w A x */
{
  int i, j;
  double s;
  for(i = 0; i < nr; i++){
    s = 0.0;
    for(j = 0; j < nc; j++)
      s += A[(size_t)i*nc + j]*x[j];
    y[i] += w*s;
  }
}

/* one fine step of a fault with the dense surface layer: the fault and the surface solves
   alternate until the surface stays traction free and the fault satisfies friction */
int fd3d_step_layer(struct fd3d *f, const double *load)
{
  struct fd3d_layer *ly = f->layer;
  const struct fd3d_tab *t = f->t;
  int N = f->N, ns = ly->ns, i, l, it, itot = 0, lmax = ly->L < ly->nhist + 1 ? ly->L : ly->nhist + 1;
  double dt = t->dt, hw = f->nl ? 0.5 : 1.0;
  double *Hx = calloc(N, sizeof(double)), *Hs = malloc(sizeof(double)*ns), *Vs = malloc(sizeof(double)*ns), *Vp = malloc(sizeof(double)*N);
  double *thbuf = (f->law == 1) ? malloc(sizeof(double)*N) : NULL;
  int slot;
  double ch;
  double vm;
  double *Hf;
  double vm_;
  fd3d_step_begin(f, load);
  memcpy(ly->Vold, ly->V, sizeof(double)*ns);
  /* known parts: histories (lags >= 2), statics, the V_old half of the current step (NL) */
  for(i = 0; i < ns; i++)
    ly->H[i] = 0.0;
  mv(ns, ns, ly->Kss, ly->delta, 1.0, ly->H);
  mv(ns, N, ly->Kfs, f->delta, 1.0, ly->H);
  if(!f->static_fn)
    mv(N, ns, ly->Ksf, ly->delta, 1.0, Hx);   /* with the exact Is the layer's static part is in Is already */
  for(l = 2; l <= lmax; l++){
    slot = (ly->hk - (l - 1) + 2*ly->L) % ly->L;
    mv(ns, ns, ly->Wss + (size_t)(l - 1)*ns*ns, ly->hs + (size_t)slot*ns, 1.0, ly->H);
    mv(ns, N, ly->Wfs + (size_t)(l - 1)*ns*N, ly->hf + (size_t)slot*N, 1.0, ly->H);
    mv(N, ns, ly->Wsf + (size_t)(l - 1)*N*ns, ly->hs + (size_t)slot*ns, 1.0, Hx);
  }
  if(f->nl){
    mv(ns, ns, ly->K1ss, ly->Vold, 0.5, ly->H);
    for(i = 0; i < ns; i++)
      ly->H[i] += 0.5*ly->eta_p*ly->Vold[i];
    mv(ns, N, ly->K1fs, f->Vold, 0.5, ly->H);
    mv(N, ns, ly->K1sf, ly->Vold, 0.5, Hx);
  }
  /* iterate fault and layer: the fault sees the layer through the first lag, and vice versa */
  memcpy(Vs, ly->Vold, sizeof(double)*ns);
  f->thnew = thbuf;
  for(it = 0; it < 200; it++){
    ch = 0.0;
    vm = 1e-30;
    Hf = malloc(sizeof(double)*N);
    memcpy(Hf, Hx, sizeof(double)*N);
    mv(N, ns, ly->K1sf, Vs, hw, Hf);
    memcpy(Vp, f->V, sizeof(double)*N);
    itot += fd3d_step_solve(f, Hf);
    free(Hf);
    for(i = 0; i < ns; i++)
      Hs[i] = -ly->H[i];
    mv(ns, N, ly->K1fs, f->V, -hw, Hs);
    lu_solve(ns, ly->Bss_lu, ly->piv, Hs);
    for(i = 0; i < ns; i++){
      if(fabs(Hs[i] - Vs[i]) > ch)
        ch = fabs(Hs[i] - Vs[i]);
      if(fabs(Hs[i]) > vm)
        vm = fabs(Hs[i]);
    }
    for(i = 0; i < N; i++){
      if(fabs(f->V[i] - Vp[i]) > ch)
        ch = fabs(f->V[i] - Vp[i]);
      if(fabs(f->V[i]) > vm)
        vm = fabs(f->V[i]);
    }
    memcpy(Vs, Hs, sizeof(double)*ns);
    if(it > 0 && ch <= 1e-12*vm)
      break;
  }
  f->thnew = NULL;
  if(thbuf){
    memcpy(f->theta, thbuf, sizeof(double)*N);
    free(thbuf);
  }
  /* finish: the fault with the layer's contribution in its known part, then the layer */
  memcpy(ly->V, Vs, sizeof(double)*ns);
  mv(N, ns, ly->K1sf, ly->V, hw, Hx);
  for(i = 0; i < N; i++)
    f->H[i] += Hx[i];
  {
    slot = ly->hk % ly->L;
    for(i = 0; i < ns; i++){
      vm_ = f->nl ? 0.5*(ly->Vold[i] + ly->V[i]) : ly->V[i];
      ly->hs[(size_t)slot*ns + i] = vm_;
      ly->delta[i] += vm_*dt;
    }
    for(i = 0; i < N; i++)
      ly->hf[(size_t)slot*N + i] = f->nl ? 0.5*(f->Vold[i] + f->V[i]) : f->V[i];
    ly->hk = (ly->hk + 1) % ly->L;
    if(ly->nhist < ly->L)
      ly->nhist++;
  }
  fd3d_step_end(f);
  /* layer normal traction at the end of the step (should be zero) */
  for(i = 0; i < ns; i++)
    ly->tau[i] = 0.0;
  free(Hx);
  free(Hs);
  free(Vs);
  free(Vp);
  return itot;
}


/* ---------------- free-surface layer, FFT-structured ---------------- */
#include <time.h>
/* monotonic wall clock (profiling of the layer steps, fd3d_layer_prof) */
double fd3d_layer_prof[4];                         /* known part, fault solves, layer solves, finish */

/* row FFTs along strike: in[row][x] (real, nrow rows of nin values placed at stride st from 0) ->
   out[k][row] (k < Mh) */
static void lx_fwd(const struct fd3d_layer *ly, int nrow, int nin, int st, const double *in, int in_rowmajor_x_fast,
    double _Complex *out)
{
  double _Complex *a = malloc(sizeof(double _Complex)*ly->Mx), *b = malloc(sizeof(double _Complex)*ly->Mx);
  int r, x, k;
  for(r = 0; r < nrow; r++){
    memset(a, 0, sizeof(double _Complex)*ly->Mx);
    for(x = 0; x < nin; x++)
      a[x*st] = in_rowmajor_x_fast ? in[(size_t)r*nin + x] : in[(size_t)x*nrow + r];
    fd_fft_exec(ly->pf, a, b);
    for(k = 0; k < ly->Mh; k++)
      out[(size_t)k*nrow + r] = b[k];
  }
  free(a);
  free(b);
}
/* inverse: in[k][row] (half spectrum) -> out real values at x = st*i, i < nout, stored [i][row] (element order) */
void fd3d_lx_inv(const struct fd3d_layer *ly, int nrow, const double _Complex *in, int nout, int st, double w, double *out)
{
  double _Complex *a = malloc(sizeof(double _Complex)*ly->Mx), *b = malloc(sizeof(double _Complex)*ly->Mx);
  int r, i, k, M = ly->Mx;
  for(r = 0; r < nrow; r++){
    for(k = 0; k < ly->Mh; k++)
      a[k] = in[(size_t)k*nrow + r];
    for(k = ly->Mh; k < M; k++)
      a[k] = conj(a[M - k]);
    fd_fft_exec(ly->pb, a, b);
    for(i = 0; i < nout; i++)
      out[(size_t)i*nrow + r] += w*creal(b[(size_t)i*st])/M;
  }
  free(a);
  free(b);
}
/* Y[k][nr] += T[k][nr][nc] X[k][nc] */
static void lx_apply(const struct fd3d_layer *ly, int nr, int nc, const double _Complex *T, const double _Complex *X, double _Complex *Y)
{
  int k, r, c;
  const _Complex double *Tk;
  const _Complex double *Xk;
  _Complex double *Yk;
  _Complex double s;
  for(k = 0; k < ly->Mh; k++){
    Tk = T + (size_t)k*nr*nc;
    Xk = X + (size_t)k*nc;
    Yk = Y + (size_t)k*nr;
    for(r = 0; r < nr; r++){
      s = 0.0;
      for(c = 0; c < nc; c++)
        s += Tk[(size_t)r*nc + c]*Xk[c];
      Yk[r] += s;
    }
  }
}
/* 2-D layer FFT: x[p][q] (element order) -> half spectrum (Mx2 x Mh2) */
static void l2_fwd(const struct fd3d_layer *ly, const double *x, double _Complex *out)
{
  int Mx = ly->Mx2, My = ly->My2, i, j;
  double _Complex *a = calloc((size_t)Mx*My, sizeof(double _Complex)), *col = malloc(sizeof(double _Complex)*(Mx > My ? Mx : My)),
                  *o = malloc(sizeof(double _Complex)*(Mx > My ? Mx : My));
  for(i = 0; i < ly->nxs; i++)
    for(j = 0; j < ly->nys; j++)
      a[(size_t)i*My + j] = x[(size_t)i*ly->nys + j];
  for(i = 0; i < Mx; i++){
    fd_fft_exec(ly->pf2y, a + (size_t)i*My, o);
    memcpy(a + (size_t)i*My, o, sizeof(double _Complex)*My);
  }
  for(j = 0; j < ly->Mh2; j++){
    for(i = 0; i < Mx; i++)
      col[i] = a[(size_t)i*My + j];
    fd_fft_exec(ly->pf2x, col, o);
    for(i = 0; i < Mx; i++)
      out[(size_t)i*ly->Mh2 + j] = o[i];
  }
  free(a);
  free(col);
  free(o);
}
/* inverse of a half spectrum product into element order (adds w times) */
static void l2_inv(const struct fd3d_layer *ly, const double _Complex *in, double w, double *x)
{
  int Mx = ly->Mx2, My = ly->My2, i, j;
  double _Complex *a = calloc((size_t)Mx*My, sizeof(double _Complex)), *col = malloc(sizeof(double _Complex)*(Mx > My ? Mx : My)),
                  *o = malloc(sizeof(double _Complex)*(Mx > My ? Mx : My));
  for(i = 0; i < Mx; i++)
    for(j = 0; j < ly->Mh2; j++)
      a[(size_t)i*My + j] = in[(size_t)i*ly->Mh2 + j];
  for(i = 0; i < Mx; i++)
    for(j = ly->Mh2; j < My; j++)
      a[(size_t)i*My + j] = conj(a[(size_t)((Mx - i) % Mx)*My + (My - j)]);
  for(j = 0; j < My; j++){
    for(i = 0; i < Mx; i++)
      col[i] = a[(size_t)i*My + j];
    fd_fft_exec(ly->pb2x, col, o);
    for(i = 0; i < Mx; i++)
      a[(size_t)i*My + j] = o[i];
  }
  for(i = 0; i < ly->nxs; i++){
    fd_fft_exec(ly->pb2y, a + (size_t)i*My, o);
    for(j = 0; j < ly->nys; j++)
      x[(size_t)i*ly->nys + j] += w*creal(o[j])/((double)Mx*My);
  }
  free(a);
  free(col);
  free(o);
}

/* the FFT-structured surface layer of a vertical fault (fd3d.h): rows of surface cells hx = dx/m,
   tables Toeplitz along strike, so products are FFTs along x and dense across rows */
struct fd3d_layer *fd3d_layer_create_fft(struct fd3d *f, double x0f, int m, int nxs, int nys, double xs0, int L)
{
  const struct fd3d_tab *t = f->t;
  struct fd3d_layer *ly;
  int nx = t->nx, nz = f->nzp, d, dmin, dmax, q, j, l, dp, dq, k;
  double dx = t->dx, hx = dx/m, *K = malloc(sizeof(double)*L), *K2 = malloc(sizeof(double)*L), ks, ks2;
  double _Complex *buf;
  size_t Mh, s1;
  size_t M2;
  size_t H2;
  double *A;
  double *tmp;
  size_t pos;
  _Complex double *a;
  _Complex double *col;
  _Complex double *o;
  _Complex double *dst;
  int i2;
  int j2;
  size_t nfs;
  double *Afs;
  double *Asf;
  double yq;
  double zj;
  _Complex double *dfs;
  _Complex double *dsf;
  _Complex double *row;
  int x;
  if(!f->mirror || m < 1)
    return NULL;
  ly = calloc(1, sizeof(*ly));
  ly->fft = 1;
  ly->m = m;
  ly->nxs = nxs;
  ly->nys = nys;
  ly->ns = nxs*nys;
  ly->L = L;
  ly->hx = hx;
  ly->hy = hx;
  ly->xs0 = xs0;
  ly->ys0 = -0.5*nys*hx;
  ly->x0f = x0f;
  ly->nx = nx;
  ly->nz = nz;
  ly->eta_p = 0.5*t->rho*t->cL;
  ly->c0 = xs0 + 0.5*hx - x0f - 0.5*dx;
  ly->Mx = fd_fft_size_for(nxs + m*(nx - 1) + 1);
  ly->Mh = ly->Mx/2 + 1;
  Mh = ly->Mh;
  ly->Mx2 = fd_fft_size_for(2*nxs - 1);
  ly->My2 = fd_fft_size_for(2*nys - 1);
  ly->Mh2 = ly->My2/2 + 1;
  ly->pf = fd_fft_plan_create(ly->Mx, FD_FFT_FORWARD);
  ly->pb = fd_fft_plan_create(ly->Mx, FD_FFT_BACKWARD);
  ly->pf2x = fd_fft_plan_create(ly->Mx2, FD_FFT_FORWARD);
  ly->pb2x = fd_fft_plan_create(ly->Mx2, FD_FFT_BACKWARD);
  ly->pf2y = fd_fft_plan_create(ly->My2, FD_FFT_FORWARD);
  ly->pb2y = fd_fft_plan_create(ly->My2, FD_FFT_BACKWARD);
  /* layer-layer: offsets (dp, dq), kernel arrays in FFT order, then 2-D half spectra */
  {
    M2 = (size_t)ly->Mx2*ly->My2;
    H2 = (size_t)ly->Mx2*ly->Mh2;
    A = calloc((size_t)(L + 2)*M2, sizeof(double));       /* [l][M2]: K lags 1..L, then Ks, then K1 */
    tmp = malloc(sizeof(double)*ly->ns);
    ly->Wss2 = malloc(sizeof(double _Complex)*(size_t)L*H2);
    ly->Kss2 = malloc(sizeof(double _Complex)*H2);
    ly->K1ss2 = malloc(sizeof(double _Complex)*H2);
    for(dp = -(nxs - 1); dp <= nxs - 1; dp++)
      for(dq = -(nys - 1); dq <= nys - 1; dq++){
        pos = (size_t)((dp + ly->Mx2) % ly->Mx2)*ly->My2 + (dq + ly->My2) % ly->My2;
        lay_resp(t, 0, 0.0, 0.0, 0.0, 0.5*hx, 0.5*hx, dp*hx, dq*hx, 0.0, 0, L, K, &ks);
        for(l = 0; l < L; l++)
          A[(size_t)l*M2 + pos] = K[l] - ks*t->dt;
        A[(size_t)L*M2 + pos] = ks;
        A[(size_t)(L + 1)*M2 + pos] = K[0];
        if(dp == 0 && dq == 0)
          ly->self_ss = K[0];
      }
    /* transform each [M2] array: reuse l2 machinery by building element-order arrays is awkward for
       offsets, so transform directly */
    for(l = 0; l < L + 2; l++){
      a = malloc(sizeof(double _Complex)*M2);
      col = malloc(sizeof(double _Complex)*(ly->Mx2 > ly->My2 ? ly->Mx2 : ly->My2));
      o = malloc(sizeof(double _Complex)*(ly->Mx2 > ly->My2 ? ly->Mx2 : ly->My2));
      dst = (l < L) ? ly->Wss2 + (size_t)l*H2 : (l == L ? ly->Kss2 : ly->K1ss2);

      for(s1 = 0; s1 < M2; s1++)
        a[s1] = A[(size_t)l*M2 + s1];
      for(i2 = 0; i2 < ly->Mx2; i2++){
        fd_fft_exec(ly->pf2y, a + (size_t)i2*ly->My2, o);
        memcpy(a + (size_t)i2*ly->My2, o, sizeof(double _Complex)*ly->My2);
      }
      for(j2 = 0; j2 < ly->Mh2; j2++){
        for(i2 = 0; i2 < ly->Mx2; i2++)
          col[i2] = a[(size_t)i2*ly->My2 + j2];
        fd_fft_exec(ly->pf2x, col, o);
        for(i2 = 0; i2 < ly->Mx2; i2++)
          dst[(size_t)i2*ly->Mh2 + j2] = o[i2];
      }
      free(a);
      free(col);
      free(o);
    }
    free(A);
    free(tmp);
  }
  /* fault <-> layer: Toeplitz along strike, offsets d on the lattice */
  dmin = -(nxs - 1) < -m*(nx - 1) ? -(nxs - 1) : -m*(nx - 1);
  dmax = (nxs - 1) > m*(nx - 1) ? (nxs - 1) : m*(nx - 1);
  {
    nfs = (size_t)nys*nz;
    Afs = calloc((size_t)(L + 2)*ly->Mx*nfs, sizeof(double));   /* [l][x][q][j] */
    Asf = calloc((size_t)(L + 2)*ly->Mx*nfs, sizeof(double));   /* [l][x][j][q] */
    buf = malloc(sizeof(double _Complex)*ly->Mx);
    for(d = dmin; d <= dmax; d++){
      pos = (size_t)((d + ly->Mx) % ly->Mx);
      for(q = 0; q < nys; q++){
        yq = ly->ys0 + (q + 0.5)*hx;
        for(j = 0; j < nz; j++){
          zj = -(j + 0.5)*dx;
          /* fault (and image) -> layer: receiver at x offset d hx + c0, d = p - m i in [-m(nx-1), nxs-1];
             layer -> fault: d = m i - p in [-(nxs-1), m(nx-1)]; each range fits the FFT length,
             the union may not (filling both from one loop would alias) */
          if(d >= -m*(nx - 1) && d <= nxs - 1){
            lay_resp(t, 1, 0.0, 0.0, zj, 0.5*dx, 0.5*dx, d*hx + ly->c0, yq, 0.0, 0, L, K, &ks);
            lay_resp(t, 1, 0.0, 0.0, -zj, 0.5*dx, 0.5*dx, d*hx + ly->c0, yq, 0.0, 0, L, K2, &ks2);
            for(l = 0; l < L; l++)
              Afs[(((size_t)l*ly->Mx + pos)*nys + q)*nz + j] = K[l] + K2[l] - (ks + ks2)*t->dt;
            Afs[(((size_t)L*ly->Mx + pos)*nys + q)*nz + j] = ks + ks2;
            Afs[(((size_t)(L + 1)*ly->Mx + pos)*nys + q)*nz + j] = K[0] + K2[0];
          }
          if(d >= -(nxs - 1) && d <= m*(nx - 1)){
            /* layer -> fault: receiver at x offset d hx - c0 */
            lay_resp(t, 0, 0.0, yq, 0.0, 0.5*hx, 0.5*hx, d*hx - ly->c0, 0.0, zj, 1, L, K, &ks);
            for(l = 0; l < L; l++)
              Asf[(((size_t)l*ly->Mx + pos)*nz + j)*nys + q] = K[l] - ks*t->dt;
            Asf[(((size_t)L*ly->Mx + pos)*nz + j)*nys + q] = ks;
            Asf[(((size_t)(L + 1)*ly->Mx + pos)*nz + j)*nys + q] = K[0];
          }
        }
      }
    }
    ly->Wfs_h = malloc(sizeof(double _Complex)*(size_t)L*Mh*nfs);
    ly->Kfs_h = malloc(sizeof(double _Complex)*Mh*nfs);
    ly->K1fs_h = malloc(sizeof(double _Complex)*Mh*nfs);
    ly->Wsf_h = malloc(sizeof(double _Complex)*(size_t)L*Mh*nfs);
    ly->Ksf_h = malloc(sizeof(double _Complex)*Mh*nfs);
    ly->K1sf_h = malloc(sizeof(double _Complex)*Mh*nfs);
    for(l = 0; l < L + 2; l++)
      for(s1 = 0; s1 < nfs; s1++){
        dfs = (l < L) ? ly->Wfs_h + (size_t)l*Mh*nfs : (l == L ? ly->Kfs_h : ly->K1fs_h);
        dsf = (l < L) ? ly->Wsf_h + (size_t)l*Mh*nfs : (l == L ? ly->Ksf_h : ly->K1sf_h);
        row = calloc(ly->Mx, sizeof(double _Complex));

        for(x = 0; x < ly->Mx; x++)
          row[x] = Afs[((size_t)l*ly->Mx + x)*nfs + s1];
        fd_fft_exec(ly->pf, row, buf);
        for(k = 0; k < (int)Mh; k++)
          dfs[(size_t)k*nfs + s1] = buf[k];
        for(x = 0; x < ly->Mx; x++)
          row[x] = Asf[((size_t)l*ly->Mx + x)*nfs + s1];
        fd_fft_exec(ly->pf, row, buf);
        for(k = 0; k < (int)Mh; k++)
          dsf[(size_t)k*nfs + s1] = buf[k];
        free(row);
      }
    free(Afs);
    free(Asf);
    free(buf);
  }
  free(K);
  free(K2);
  ly->V = calloc(ly->ns, sizeof(double));
  ly->Vold = calloc(ly->ns, sizeof(double));
  ly->delta = calloc(ly->ns, sizeof(double));
  ly->H = calloc(ly->ns, sizeof(double));
  ly->tau = calloc(ly->ns, sizeof(double));
  ly->hs2 = calloc((size_t)L*ly->Mx2*ly->Mh2, sizeof(double _Complex));
  ly->hsx = calloc((size_t)L*Mh*nys, sizeof(double _Complex));
  ly->hfx = calloc((size_t)L*Mh*nz, sizeof(double _Complex));
  return ly;
}

/* element-order fault field (i*nz + j) -> rows [j][x] at stride m */
void fd3d_fault_rows_hat(const struct fd3d_layer *ly, const double *V, double _Complex *out)
{
  double *r = malloc(sizeof(double)*(size_t)ly->nz*ly->nx);
  int i, j;
  for(i = 0; i < ly->nx; i++)
    for(j = 0; j < ly->nz; j++)
      r[(size_t)j*ly->nx + i] = V[(size_t)i*ly->nz + j];
  lx_fwd(ly, ly->nz, ly->nx, ly->m, r, 1, out);
  free(r);
}
/* along-strike spectra of the surface rows of a field V */
void fd3d_layer_rows_hat(const struct fd3d_layer *ly, const double *V, double _Complex *out)
{
  lx_fwd(ly, ly->nys, ly->nxs, 1, V, 0, out);              /* V in element order p*nys + q: column-major for rows */
}

/* one fine step of a fault with the FFT surface layer (as fd3d_step_layer) */
int fd3d_step_layer_fft(struct fd3d *f, const double *load)
{
  double *Hf_prev;
  char *mask;
  struct fd3d_layer *ly = f->layer;
  const struct fd3d_tab *t = f->t;
  int N = f->N, ns = ly->ns, nz = ly->nz, nys = ly->nys, i, l, it, inner, itot = 0, lmax = ly->L < ly->nhist + 1 ? ly->L : ly->nhist + 1;
  size_t Mh = ly->Mh, H2 = (size_t)ly->Mx2*ly->Mh2, m;
  double dt = t->dt, hw = f->nl ? 0.5 : 1.0;
  double *Hx = calloc(N, sizeof(double)), *Vs = malloc(sizeof(double)*ns), *Vp = malloc(sizeof(double)*N), *rhs = malloc(sizeof(double)*ns);
  double *tmpf = malloc(sizeof(double)*N), *tmps = malloc(sizeof(double)*ns);
  double _Complex *Xs = malloc(sizeof(double _Complex)*Mh*nys), *Xf = malloc(sizeof(double _Complex)*Mh*nz);
  double _Complex *Ys = calloc(Mh*nys, sizeof(double _Complex)), *Yf = calloc(Mh*nz, sizeof(double _Complex));
  double _Complex *S2 = malloc(sizeof(double _Complex)*H2), *P2 = calloc(H2, sizeof(double _Complex));
  double *thbuf = (f->law == 1) ? malloc(sizeof(double)*N) : NULL;
  double diag = hw*ly->self_ss - (f->nl ? 0.5*ly->eta_p : 0.0);
  double tp0 = fd3d_now(), tp1;
  int slot;
  const _Complex double *W2;
  const _Complex double *h2;
  _Complex double *Yt;
  double *Hrow;
  double ch;
  double vm;
  double *Hf;
  double chi;
  double vmi;
  double dv;
  double dmax;
  double smax;
  double *vms;
  double *vmf;
  fd3d_step_begin(f, load);
  memcpy(ly->Vold, ly->V, sizeof(double)*ns);
  /* known parts in the spectral domain */
  memset(ly->H, 0, sizeof(double)*ns);
  l2_fwd(ly, ly->delta, S2);
  for(m = 0; m < H2; m++)
    P2[m] = ly->Kss2[m]*S2[m];
  fd3d_fault_rows_hat(ly, f->delta, Xf);
  lx_apply(ly, nys, nz, ly->Kfs_h, Xf, Ys);
  if(!f->static_fn){
    fd3d_layer_rows_hat(ly, ly->delta, Xs);
    lx_apply(ly, nz, nys, ly->Ksf_h, Xs, Yf);
  }
  for(l = 2; l <= lmax; l++){
    slot = (ly->hk - (l - 1) + 2*ly->L) % ly->L;
    W2 = ly->Wss2 + (size_t)(l - 1)*H2;
    h2 = ly->hs2 + (size_t)slot*H2;
    for(m = 0; m < H2; m++)
      P2[m] += W2[m]*h2[m];
    lx_apply(ly, nys, nz, ly->Wfs_h + (size_t)(l - 1)*Mh*nys*nz, ly->hfx + (size_t)slot*Mh*nz, Ys);
    lx_apply(ly, nz, nys, ly->Wsf_h + (size_t)(l - 1)*Mh*nys*nz, ly->hsx + (size_t)slot*Mh*nys, Yf);
  }
  if(f->nl){
    l2_fwd(ly, ly->Vold, S2);
    for(m = 0; m < H2; m++)
      P2[m] += 0.5*ly->K1ss2[m]*S2[m];
    for(i = 0; i < ns; i++)
      ly->H[i] += 0.5*ly->eta_p*ly->Vold[i];
    fd3d_fault_rows_hat(ly, f->Vold, Xf);
    {
      Yt = calloc(Mh*nys, sizeof(double _Complex));
      lx_apply(ly, nys, nz, ly->K1fs_h, Xf, Yt);
      for(m = 0; m < Mh*nys; m++)
        Ys[m] += 0.5*Yt[m];
      free(Yt);
    }
    fd3d_layer_rows_hat(ly, ly->Vold, Xs);
    {
      Yt = calloc(Mh*nz, sizeof(double _Complex));
      lx_apply(ly, nz, nys, ly->K1sf_h, Xs, Yt);
      for(m = 0; m < Mh*nz; m++)
        Yf[m] += 0.5*Yt[m];
      free(Yt);
    }
  }
  l2_inv(ly, P2, 1.0, ly->H);
  {
    Hrow = calloc((size_t)ns, sizeof(double));
    fd3d_lx_inv(ly, nys, Ys, ly->nxs, 1, 1.0, Hrow);            /* [p][q] = element order */
    for(i = 0; i < ns; i++)
      ly->H[i] += Hrow[i];
    free(Hrow);
  }
  {
    Hrow = calloc((size_t)N, sizeof(double));       /* [i][j] = element order i*nz + j */
    fd3d_lx_inv(ly, nz, Yf, ly->nx, ly->m, 1.0, Hrow);
    for(i = 0; i < N; i++)
      Hx[i] += Hrow[i];
    free(Hrow);
  }
  tp1 = fd3d_now();
  fd3d_layer_prof[0] += tp1 - tp0;
  tp0 = tp1;
  /* iterate fault and layer */
  memcpy(Vs, ly->Vold, sizeof(double)*ns);
  f->thnew = thbuf;
  Hf_prev = malloc(sizeof(double)*N);
  mask = malloc(N);
  for(it = 0; it < 200; it++){
    ch = 0.0;
    vm = 1e-30;
    Hf = malloc(sizeof(double)*N);
    /* fault sees the layer's current step through the first lag */
    memset(Yf, 0, sizeof(double _Complex)*Mh*nz);
    fd3d_layer_rows_hat(ly, Vs, Xs);
    lx_apply(ly, nz, nys, ly->K1sf_h, Xs, Yf);
    memcpy(Hf, Hx, sizeof(double)*N);
    memset(tmpf, 0, sizeof(double)*N);
    fd3d_lx_inv(ly, nz, Yf, ly->nx, ly->m, hw, tmpf);
    for(i = 0; i < N; i++)
      Hf[i] += tmpf[i];
    memcpy(Vp, f->V, sizeof(double)*N);
    tp1 = fd3d_now();
    fd3d_layer_prof[2] += tp1 - tp0;
    tp0 = tp1;
    itot += fd3d_step_solve_g(f, Hf, it > 0 ? Vp : NULL, NULL);   /* warm start from the previous outer iterate */
    memcpy(Hf_prev, Hf, sizeof(double)*N);
    tp1 = fd3d_now();
    fd3d_layer_prof[1] += tp1 - tp0;
    tp0 = tp1;
    free(Hf);
    /* layer: (hw K1ss - nl eta/2) Vs = -(fd3d_H + hw K1fs Vf), Jacobi with the self coefficient */
    memset(Ys, 0, sizeof(double _Complex)*Mh*nys);
    fd3d_fault_rows_hat(ly, f->V, Xf);
    lx_apply(ly, nys, nz, ly->K1fs_h, Xf, Ys);
    for(i = 0; i < ns; i++)
      rhs[i] = -ly->H[i];
    fd3d_lx_inv(ly, nys, Ys, ly->nxs, 1, -hw, rhs);
    for(inner = 0; inner < 500; inner++){
      chi = 0.0;
      vmi = 1e-30;
      l2_fwd(ly, Vs, S2);
      for(m = 0; m < H2; m++)
        P2[m] = ly->K1ss2[m]*S2[m];
      memset(tmps, 0, sizeof(double)*ns);
      l2_inv(ly, P2, hw, tmps);
      if(f->nl)
        for(i = 0; i < ns; i++)
          tmps[i] -= 0.5*ly->eta_p*Vs[i];
      for(i = 0; i < ns; i++){
        dv = (rhs[i] - tmps[i])/diag;
        Vs[i] += dv;
        if(fabs(dv) > chi)
          chi = fabs(dv);
        if(fabs(Vs[i]) > vmi)
          vmi = fabs(Vs[i]);
      }
      if(chi <= 1e-13*vmi)
        break;
    }
    ly->n_inner += inner + 1;
    for(i = 0; i < ns; i++){
      if(fabs(Vs[i] - ly->V[i]) > ch)
        ch = fabs(Vs[i] - ly->V[i]);
      if(fabs(Vs[i]) > vm)
        vm = fabs(Vs[i]);
    }
    {
      /* would the fault see a different known part with the new layer rates? */
      dmax = 0.0;
      smax = 1.0;
      memset(Yf, 0, sizeof(double _Complex)*Mh*nz);
      for(i = 0; i < ns; i++)
        tmps[i] = Vs[i] - ly->V[i];
      fd3d_layer_rows_hat(ly, tmps, Xs);
      lx_apply(ly, nz, nys, ly->K1sf_h, Xs, Yf);
      memset(tmpf, 0, sizeof(double)*N);
      fd3d_lx_inv(ly, nz, Yf, ly->nx, ly->m, hw, tmpf);
      for(i = 0; i < N; i++){
        if(fabs(tmpf[i]) > dmax)
          dmax = fabs(tmpf[i]);
        if(fabs(f->sigma[i]) > smax)
          smax = fabs(f->sigma[i]);
      }
      memcpy(ly->V, Vs, sizeof(double)*ns);
      if(dmax <= 1e-12*smax){
        it++;
        break;
      }      /* converged: the fault solve already used these rates */
    }
    for(i = 0; i < N; i++){
      if(fabs(f->V[i] - Vp[i]) > ch)
        ch = fabs(f->V[i] - Vp[i]);
      if(fabs(f->V[i]) > vm)
        vm = fabs(f->V[i]);
    }
    if(it > 0 && ch <= 1e-12*vm)
      break;
  }
  ly->n_outer += it + 1;
  ly->n_steps++;
  free(Hf_prev);
  free(mask);
  tp1 = fd3d_now();
  fd3d_layer_prof[2] += tp1 - tp0;
  tp0 = tp1;
  f->thnew = NULL;
  if(thbuf){
    memcpy(f->theta, thbuf, sizeof(double)*N);
    free(thbuf);
  }
  /* finish: fault known part with the layer's current step, histories, slips */
  memset(Yf, 0, sizeof(double _Complex)*Mh*nz);
  fd3d_layer_rows_hat(ly, ly->V, Xs);
  lx_apply(ly, nz, nys, ly->K1sf_h, Xs, Yf);
  memset(tmpf, 0, sizeof(double)*N);
  fd3d_lx_inv(ly, nz, Yf, ly->nx, ly->m, hw, tmpf);
  for(i = 0; i < N; i++)
    f->H[i] += Hx[i] + tmpf[i];
  {
    slot = ly->hk % ly->L;
    vms = malloc(sizeof(double)*ns);
    vmf = malloc(sizeof(double)*N);
    for(i = 0; i < ns; i++){
      vms[i] = f->nl ? 0.5*(ly->Vold[i] + ly->V[i]) : ly->V[i];
      ly->delta[i] += vms[i]*dt;
    }
    for(i = 0; i < N; i++)
      vmf[i] = f->nl ? 0.5*(f->Vold[i] + f->V[i]) : f->V[i];
    l2_fwd(ly, vms, ly->hs2 + (size_t)slot*H2);
    fd3d_layer_rows_hat(ly, vms, ly->hsx + (size_t)slot*Mh*nys);
    fd3d_fault_rows_hat(ly, vmf, ly->hfx + (size_t)slot*Mh*nz);
    ly->hk = (ly->hk + 1) % ly->L;
    if(ly->nhist < ly->L)
      ly->nhist++;
    free(vms);
    free(vmf);
  }
  fd3d_step_end(f);
  tp1 = fd3d_now();
  fd3d_layer_prof[3] += tp1 - tp0;
  free(Hx);
  free(Vs);
  free(Vp);
  free(rhs);
  free(tmpf);
  free(tmps);
  free(Xs);
  free(Xf);
  free(Ys);
  free(Yf);
  free(S2);
  free(P2);
  return itot;
}
