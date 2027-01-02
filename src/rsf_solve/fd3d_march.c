/* 3-D fully dynamic extension, time steps of one plane, also several substeps at a time; see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- marcher ---------------- */
struct fd3d *fd3d_create(struct fd3d_tab *t)
{
  return fd3d_create2(t, t->nz, 0);
}

struct fd3d *fd3d_create3(struct fd3d_tab *t, int nzp, int mirror, int next);
/* a marcher on nzp rows of the table's lattice (mirror: image of a vertical fault at the surface) */
struct fd3d *fd3d_create2(struct fd3d_tab *t, int nzp, int mirror)
{
  return fd3d_create3(t, nzp, mirror, 0);
}
/* next > 0: the fault plane continues above its top row by next rows whose slip rate copies row 0
   (a surface-breaking fault without an edge in the surface; the table must have nzp + next rows) */
struct fd3d *fd3d_create3(struct fd3d_tab *t, int nzp, int mirror, int next)
{
  size_t M;
  struct fd3d *f = (struct fd3d *)calloc(1, sizeof(*f));
  int N = t->nx*nzp;
  int r;
  int size;
  int a;
  int b;
  if(mirror && t->nz != 2*nzp){
    free(f);
    return NULL;
  }
  if(next && (mirror || t->nz != nzp + next)){
    free(f);
    return NULL;
  }
  f->nzp = nzp;
  f->mirror = mirror;
  f->next = next;
  f->nk = fd_opt.fd3d_nk;                            /* tests; rsf_solve sets it from -fd_nk */
  {                                                /* column blocks for the local solves (MPI) */
    size = t->mpi_size;
    f->ccounts = (int *)malloc(sizeof(int)*size);
    f->cdispls = (int *)malloc(sizeof(int)*size);
    for(r = 0; r < size; r++){
      a = (int)(((long)t->nx*r)/size);
      b = (int)(((long)t->nx*(r + 1))/size);
      f->ccounts[r] = (b - a)*nzp;
      f->cdispls[r] = a*nzp;
      if(r == t->mpi_rank){
        f->c0 = a;
        f->nc = b - a;
      }
    }
  }
  f->kdamp = fd_opt.fd3d_kdamp;
  M = (size_t)t->Mx*t->Mz;
  f->t = t;
  f->N = N;
  f->delta = calloc(N, sizeof(double));
  f->V = calloc(N, sizeof(double));
  f->tau = calloc(N, sizeof(double));
  f->tau0 = calloc(N, sizeof(double));
  f->sigma = calloc(N, sizeof(double));
  f->H = calloc(N, sizeof(double));
  f->work = calloc(N, sizeof(double));
  f->hist = (fd3d_cplx *)calloc((size_t)t->L*t->nxr*t->Mh, sizeof(fd3d_cplx));
  f->acc = (double _Complex *)malloc(sizeof(double _Complex)*M);
  return f;
}

/* free a marcher and its operators */
void fd3d_free(struct fd3d *f)
{
  int q;
  if(!f)
    return;
  free(f->delta);
  free(f->V);
  free(f->tau);
  free(f->tau0);
  free(f->sigma);
  free(f->H);
  free(f->work);
  {
    for(q = 0; q < 8; q++){
      free(f->kop_B[q]);
      free(f->kop_C[q]);
    }
  }
  free(f->Vold);
  free(f->dpath);
  free(f->coh);
  free(f->ccounts);
  free(f->cdispls);
  if(f->layer)
    fd3d_layer_free(f->layer);
  free(f->hist);
  free(f->acc);
  free(f);
}

/* spectrum of a field on the lattice (zero padded to Mx x Mz; with the mirror, the image rows) */
void fd3d_field_hat(const struct fd3d *f, const double *x, double _Complex *out)
{
  const struct fd3d_tab *t = f->t;
  int i, j;
  int nzp = f->nzp;
  int r;
  memset(out, 0, sizeof(double _Complex)*(size_t)t->Mx*t->Mz);
  for(i = 0; i < t->nx; i++)
    for(j = 0; j < nzp; j++){
      if(f->mirror){
        out[(size_t)i*t->Mz + nzp + j] = x[i*nzp + j];
        out[(size_t)i*t->Mz + nzp - 1 - j] = x[i*nzp + j];      /* image */
      }else if(f->next){
        out[(size_t)i*t->Mz + f->next + j] = x[i*nzp + j];
        if(j == 0){
          for(r = 0; r < f->next; r++)
            out[(size_t)i*t->Mz + r] = x[i*nzp];
        }   /* extension rows copy row 0 */
      }else
        out[(size_t)i*t->Mz + j] = x[i*nzp + j];
    }
  fd3d_fft2_part(t, out, -1, t->nx, 0, t->Mz);    /* rows nx .. Mx - 1 are zero */
}

/* tau0 + Ks delta + history (lags >= 2) */
static void known_k(struct fd3d *f, int k);
/* the same for one fine step */
static void known(struct fd3d *f)
{
  known_k(f, 1);
}

/* tau0 + Ks delta + history for a step of k substeps: the most recent stored
   slice is k + 1 lags old at the end of the step */
static void known_k(struct fd3d *f, int k)
{
  const struct fd3d_tab *t = f->t;
  size_t M = (size_t)t->Mx*t->Mz, m;
  int l, i, j, lmax = t->L < f->nhist + k ? t->L : f->nhist + k;
  int row0 = f->mirror ? f->nzp : f->next, nzp = f->nzp;
  size_t Mhh;
  size_t Mho;
  int ii;
  int jj;
  _Complex double *ah;
  _Complex double *ao;
  const fd3d_cplx *W;
  const fd3d_cplx *Vh;
  if(f->static_fn)
    memset(f->acc, 0, sizeof(double _Complex)*M);
  else{
    fd3d_field_hat(f, f->delta, t->work);
    for(m = 0; m < M; m++)
      f->acc[m] = t->Ks_hat[m]*t->work[m];
  }
  {
    /* own kx rows: history sum over the lags; then the row blocks of all ranks */
    Mhh = (size_t)t->Mx*t->Mh;
    Mho = (size_t)t->nxr*t->Mh;
    ah = (double _Complex *)calloc(Mhh, sizeof(double _Complex));
    ao = ah + (size_t)t->xr0*t->Mh;
    for(l = k + 1; l <= lmax; l++){
      W = t->W_hat + (size_t)(l - 1)*Mho;
      Vh = f->hist + (size_t)((f->hk - (l - k) + 2*t->L) % t->L)*Mho;
      for(m = 0; m < Mho; m++)
        ao[m] += (double _Complex)(W[m]*Vh[m]);
    }
    fd3d_tab_allgather(t, ah);
    for(ii = 0; ii < t->Mx; ii++)
      for(jj = 0; jj < t->Mh; jj++)
        f->acc[(size_t)ii*t->Mz + jj] += ah[(size_t)ii*t->Mh + jj];
    free(ah);
  }
  fd3d_from_half(t, f->acc);
  fd3d_fft2_part(t, f->acc, +1, t->Mx, row0, nzp);   /* only the columns read below */
  for(i = 0; i < t->nx; i++)
    for(j = 0; j < nzp; j++)
      f->H[i*nzp + j] = f->tau0[i*nzp + j] + creal(f->acc[(size_t)i*t->Mz + row0 + j])/M;
  if(f->static_fn){
    f->static_fn(f->static_ctx, f->delta, f->work);
    for(i = 0; i < f->N; i++)
      f->H[i] += f->work[i];
  }
}

/* first-lag self coefficient of row j (with the mirror, the top row also feels its own image) */
static double kdiag(const struct fd3d *f, int j)
{
  /* the top row also sees its own image (mirror) or its own copy in the extension row above */
  return f->t->k1[1][1] + (((f->mirror || f->next) && j == 0) ? f->t->k1[1][2] : 0.0);
}

/* first-lag traction from neighbours (excluding self) */
static void apply_k1_mask(const struct fd3d *f, const double *V, double *out, const char *only);
/* all cells */
static void apply_k1(const struct fd3d *f, const double *V, double *out)
{
  apply_k1_mask(f, V, out, NULL);
}
/* apply_k1 for the cells with only[i] set (all if only is NULL; the others keep their value):
   the later Jacobi sweeps need it for the active cells only */
static void apply_k1_mask(const struct fd3d *f, const double *V, double *out, const char *only)
{
  const struct fd3d_tab *t = f->t;
  int i, j, di, dj, nx = t->nx, nz = f->nzp;
  double s;
  int si;
  int sj;
  for(i = 0; i < nx; i++)
    for(j = 0; j < nz; j++){
      if(only && !only[i*nz + j])
        continue;
      s = 0.0;
      for(di = -1; di <= 1; di++)
        for(dj = -1; dj <= 1; dj++){
          si = i - di;
          sj = j - dj;               /* receiver - source = (di, dj) */
          if((di == 0 && dj == 0) || si < 0 || si >= nx || sj >= nz)
            continue;
          if(sj < 0){
            if(!f->mirror && !f->next)
              continue;
            if(di == 0)
              continue;                     /* own image or copy: in kdiag */
            sj = f->mirror ? -1 - sj : 0;             /* image of row -1 - sj, or the extension's copy of row 0 */
          }
          s += t->k1[di + 1][dj + 1]*V[si*nz + sj];
        }
      out[i*nz + j] = s;
    }
}

/* regularized rate-and-state strength a sigma asinh(v/(2 V0) E) with E = exp((f0 + b ln(V0 theta/Lc))/a)
   and its derivative in v (aging law, state theta in seconds). E depends on the state only, so the
   Newton iteration of local_rs computes it once (rs_E) rather than in every strength evaluation
   (the exp and log were most of the 3-D rate-and-state solve); same expressions, so bit-identical */
static double rs_E(const struct fd3d *f, int i, double theta)
{
  return exp((f->f0 + f->b[i]*log(f->V0*theta/f->Lc[i]))/f->a[i]);
}
/* strength for a given E = rs_E(theta) (kept over the iterations of a solve) */
static double rs_strength_E(const struct fd3d *f, int i, double v, double E)
{
  return f->a[i]*f->sigma[i]*asinh(v/(2.0*f->V0)*E);
}
/* its derivative with respect to v */
static double rs_dstrength_E(const struct fd3d *f, int i, double v, double E)
{
  double e = E/(2.0*f->V0), z = v*e;
  return f->a[i]*f->sigma[i]*e/sqrt(1.0 + z*z);
}
/* strength from the state theta */
static double rs_strength(const struct fd3d *f, int i, double v, double theta)
{
  return rs_strength_E(f, i, v, rs_E(f, i, theta));
}
/* and its derivative with respect to v */
static double rs_dstrength(const struct fd3d *f, int i, double v, double theta)
{
  return rs_dstrength_E(f, i, v, rs_E(f, i, theta));
}
/* aging-law state advanced over dt at the mean slip rate of the step, exactly for a constant rate:
   theta' = theta exp(-x) + dt (1 - exp(-x))/x, x = v dt / Lc. Written this way rather than as
   Lc/v + (theta - Lc/v) exp(-x), which cancels catastrophically for a nearly locked element (v
   floored at 1e-30 made Lc/v 1e28 times theta; the 2-D marcher had the same form and lost the state
   of locked elements, fd_plan.md 2026-11-16); the two agree to rounding elsewhere */
static double theta_adv(const struct fd3d *f, int i, double th, double va, double vb, double dt)
{
  double v, x, e, g;
  v = 0.5*(fabs(va) + fabs(vb));
  x = v*dt/f->Lc[i];
  e = exp(-x);
  if(x > 1e-8)
    g = (1.0 - e)/x;
  else
    g = 1.0 - 0.5*x;
  return th*e + dt*g;
}

/* local solve at element i: Hp + k V = strength(V) sign(V), scalar */
long fd3d_cnt[3];                                  /* profiling: Jacobi sweeps, local RS solves, Newton iterations */
static double local_sw(const struct fd3d *f, int i, double Hp, double k, double str0, double slope)
{
  double A = -k - slope;
  if(f->locked && f->locked[i])
    return 0.0;
  if(fabs(Hp) <= str0)
    return 0.0;
  return fd3d_sgn(Hp)*(fabs(Hp) - str0)/A;
}
/* the element's slip rate from fd3d_H + k V = strength(V): bracketed Newton in ln |V|, the sign from fd3d_H
   (k < 0: the instantaneous response); E = rs_E(theta), the state factor, fixed during the solve */
static double local_rs_E(const struct fd3d *f, int i, double Hp, double k, double E, double vguess)
{
  double h = fabs(Hp), A = -k, lo = -80.0, hi, u, un, v, F, g, dg;
  int it;
  if(f->locked && f->locked[i])
    return 0.0;
  if(h <= 0.0)
    return 0.0;
  hi = log(h/A) + 1.0;
  u = log(fabs(vguess) > 1e-30 ? fabs(vguess) : 1e-30);
  if(u > hi - 0.5)
    u = hi - 0.5;
  if(u < lo + 1.0)
    u = lo + 1.0;
  for(it = 0; it < 100; it++){
    v = exp(u);
    F = rs_strength_E(f, i, v, E);
    g = h - F - A*v;                                   /* decreasing in v */
    dg = -(rs_dstrength_E(f, i, v, E) + A)*v;
    if(g > 0)
      lo = u;
    else
      hi = u;
    un = (dg != 0.0) ? u - g/dg : 0.5*(lo + hi);
    if(!isfinite(un) || un <= lo || un >= hi)
      un = 0.5*(lo + hi);
    if(fabs(un - u) < 1e-13){
      u = un;
      break;
    }
    u = un;
  }
  fd3d_cnt[1]++;
  fd3d_cnt[2] += it + 1;
  return fd3d_sgn(Hp)*exp(u);
}
/* local_rs with the state given as theta (the state factor E computed here) */
static double local_rs(const struct fd3d *f, int i, double Hp, double k, double theta, double vguess)
{
  return local_rs_E(f, i, Hp, k, rs_E(f, i, theta), vguess);
}

/* push one fine-step slice of slip rate into the history ring */
void fd3d_push(struct fd3d *f, const double *V)
{
  struct fd3d_tab *t = f->t;
  int ii;
  int jj;
  fd3d_cplx *dst;
  fd3d_field_hat(f, V, t->work);
  {                                                /* own kx rows */
    dst = f->hist + (size_t)(f->hk % t->L)*t->nxr*t->Mh;
    for(ii = 0; ii < t->nxr; ii++)
      for(jj = 0; jj < t->Mh; jj++)
        dst[(size_t)ii*t->Mh + jj] = (fd3d_cplx)t->work[(size_t)(t->xr0 + ii)*t->Mz + jj];
  }
  f->hk = (f->hk + 1) % t->L;
  if(f->nhist < t->L)
    f->nhist++;
}

/* empty history, zero slip and time (start of a dynamic phase) */
void fd3d_reset(struct fd3d *f)
{
  struct fd3d_tab *t = f->t;
  struct fd3d_layer *ly = f->layer;
  if(ly && ly->surf){                             /* the surface starts from rest at each phase */
    memset(ly->V3, 0, sizeof(double)*3*ly->ns);
    memset(ly->Vold3, 0, sizeof(double)*3*ly->ns);
    memset(ly->delta3, 0, sizeof(double)*3*ly->ns);
    memset(ly->hsx3, 0, sizeof(double _Complex)*3*(size_t)ly->L*ly->Mh*ly->nys);
    memset(ly->hfx, 0, sizeof(double _Complex)*(size_t)ly->L*ly->Mh*ly->nz);
    memset(ly->tn, 0, sizeof(double)*f->N);
    ly->hk = 0;
    ly->nhist = 0;
  }else if(ly){                                    /* the layer starts from rest at each phase */
    memset(ly->V, 0, sizeof(double)*ly->ns);
    memset(ly->Vold, 0, sizeof(double)*ly->ns);
    memset(ly->delta, 0, sizeof(double)*ly->ns);
    if(ly->fft){
      memset(ly->hs2, 0, sizeof(double _Complex)*(size_t)ly->L*ly->Mx2*ly->Mh2);
      memset(ly->hsx, 0, sizeof(double _Complex)*(size_t)ly->L*ly->Mh*ly->nys);
      memset(ly->hfx, 0, sizeof(double _Complex)*(size_t)ly->L*ly->Mh*ly->nz);
    }else{
      memset(ly->hs, 0, sizeof(double)*(size_t)ly->L*ly->ns);
      memset(ly->hf, 0, sizeof(double)*(size_t)ly->L*f->N);
    }
    ly->hk = 0;
    ly->nhist = 0;
  }
  memset(f->hist, 0, sizeof(fd3d_cplx)*(size_t)t->L*t->nxr*t->Mh);
  f->hk = 0;
  f->nhist = 0;
  f->time = 0.0;
  memset(f->delta, 0, sizeof(double)*f->N);
}

/* one fine step, split in three parts so that the free-surface layer can iterate the
   fault solve with an extra known traction (fd3d_step_solve's Hx) before finishing */
#include <time.h>
/* wall clock in seconds */
double fd3d_now(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}
double fd3d_prof3[4];                              /* known part (history), solve, finish (incl. push), steps */
void fd3d_step_begin(struct fd3d *f, const double *load)
{
  struct fd3d_tab *t = f->t;
  int N = f->N, i;
  double eta = 0.5*t->rho*t->cT;
  known(f);
  if(load)
    for(i = 0; i < N; i++)
      f->H[i] += load[i];
  if(!f->Vold)
    f->Vold = (double *)malloc(sizeof(double)*N);
  memcpy(f->Vold, f->V, sizeof(double)*N);
  /* NL: neighbour and self terms are halved (the step's midpoint rate is (V_old + V)/2),
     the V_old half goes into fd3d_H, the self term becomes kdiag/2 - eta/2 */
  if(f->nl){
    apply_k1(f, f->Vold, f->work);
    for(i = 0; i < N; i++)
      f->H[i] += 0.5*(f->work[i] + (kdiag(f, i % f->nzp) + eta)*f->Vold[i]);
  }
}

/* the coupled solve of one fine step from the known part Hx (fd3d_step_solve_g without a guess) */
int fd3d_step_solve(struct fd3d *f, const double *Hx)
{
  return fd3d_step_solve_g(f, Hx, NULL, NULL);
}
/* guess: starting iterate for the Jacobi sweeps (NULL: V_old); the fixed point does not depend on it.
   mask: if given, only these cells are updated (the others keep the guess, as in a converged
   solve whose known part did not change there) */
int fd3d_step_solve_g(struct fd3d *f, const double *Hx, const double *guess, const char *mask)
{
  struct fd3d_tab *t = f->t;
  int N = f->N, i, it, pass, itot = 0;
  double dt = t->dt, *Vn = (double *)malloc(sizeof(double)*N), *Vold = f->Vold;
  double *th_p = NULL, *Ep = NULL, *Vs = NULL, eta = 0.5*t->rho*t->cT, hw = f->nl ? 0.5 : 1.0;
  double *fd3d_H = (double *)malloc(sizeof(double)*N);
  double *V;
  char *chg;
  char *act;
  int use_act;
  int nzp;
  int nxx;
  int i_lo;
  int i_hi;
  double ch;
  double vm;
  int ii;
  int jj;
  int di;
  int dj;
  double Hp;
  double kd;
  double dm;
  double sg;
  double coh;
  double mu;
  double slope;
  double vc;
  double sd;
  double vs;
  for(i = 0; i < N; i++)
    fd3d_H[i] = f->H[i] + (Hx ? Hx[i] : 0.0);
  if(f->vpres){                                   /* prescribed slip rates (tests) */
    memcpy(f->V, f->vpres, sizeof(double)*N);
    free(Vn);
    free(fd3d_H);
    return 0;
  }
  if(f->law == 1){
    th_p = (double *)malloc(sizeof(double)*N);
    Ep = (double *)malloc(sizeof(double)*N);
    Vs = (double *)malloc(sizeof(double)*N);
  }
  for(pass = 0; pass < (f->law == 1 ? 2 : 1); pass++){
    V = (double *)malloc(sizeof(double)*N);
    memcpy(V, pass == 0 ? (guess ? guess : Vold) : Vs, sizeof(double)*N);
    if(f->law == 1)
      for(i = 0; i < N; i++){
        th_p[i] = theta_adv(f, i, f->theta[i], Vold[i], pass == 0 ? Vold[i] : Vs[i], dt);
        Ep[i] = rs_E(f, i, th_p[i]);              /* fixed during the sweeps of this pass */
      }
    /* active set: after the first sweep, a cell is recomputed only if its own rate or a stencil
       neighbour's changed in the previous sweep (otherwise its known part is unchanged and so is
       its solution); this removes most of the cost of the later sweeps */
    chg = (char *)malloc(N);
    act = (char *)malloc(N);
    use_act = fd_opt.fd3d_active;
    nzp = f->nzp;
    nxx = t->nx;
    i_lo = f->c0*nzp;
    i_hi = (f->c0 + f->nc)*nzp;      /* own columns (all without MPI) */
    memset(chg, 1, N);
    for(it = 0; it < 400; it++){
      ch = 0.0;
      vm = 0.0;
      fd3d_cnt[0]++;
      if(use_act && it > 0){
        memset(act, 0, N);
        for(i = 0; i < N; i++)
          if(chg[i]){
            ii = i/nzp;
            jj = i%nzp;
            for(di = -1; di <= 1; di++)
              for(dj = -1; dj <= 1; dj++)
                if(ii + di >= 0 && ii + di < nxx && jj + dj >= 0 && jj + dj < nzp)
                  act[(ii + di)*nzp + jj + dj] = 1;
          }
      }else
        memset(act, 1, N);
      /* the stencil product for the active cells only (the others are not recomputed) */
      apply_k1_mask(f, V, f->work, (use_act && it > 0) ? act : NULL);
      for(i = 0; i < N; i++){
        if((mask && !mask[i]) || !act[i] || i < i_lo || i >= i_hi){
          Vn[i] = V[i];
          continue;
        }
        Hp = fd3d_H[i] + hw*f->work[i];
        kd = f->nl ? 0.5*kdiag(f, i % f->nzp) - 0.5*eta : kdiag(f, i % f->nzp);
        if(f->law == 0){
          /* slip at the collocation time: delta + dt V (first order) or delta + dt (V_old + V)/2 */
          /* slip distance: net slip, or (path = 1) the accumulated slip path (TPV10: backward motion
             adds to it); strength c + mu max(sigma, 0) (TPV10: tension acts as zero normal stress) */
          dm = f->path ? f->dpath[i] + (f->nl ? 0.5*dt*fabs(Vold[i]) : 0.0) : fabs(f->delta[i] + (f->nl ? 0.5*dt*Vold[i] : 0.0));
          sg = f->sigma[i] > 0.0 ? f->sigma[i] : 0.0;
          coh = f->coh ? f->coh[i] : 0.0;
          mu = dm < f->d0 ? f->mu_s - (f->mu_s - f->mu_d)*dm/f->d0 : f->mu_d;
          slope = dm < f->d0 ? sg*(f->mu_s - f->mu_d)*hw*dt/f->d0 : 0.0;
          Vn[i] = local_sw(f, i, Hp, kd, coh + sg*mu, slope);
          if(slope > 0.0){
            /* the strength falls linearly with |V| only until the slip distance reaches d0 (at
               |V| = vc); beyond, it stays at the dynamic level. If the step weakens faster than
               the radiation term can balance (-kd <= slope; the linearised solve is then ill posed),
               or (sw_saturate = 1) the solution passes vc, take the saturated branch (exact for the
               piecewise-linear strength; the prototype and the earlier tests use the linearised
               solve, so the second case is optional) */
            vc = (f->d0 - dm)/(hw*dt);
            sd = coh + sg*f->mu_d;
            if(-kd - slope <= 0.0 || (f->sw_saturate && fabs(Vn[i]) > vc)){
              vs = (fabs(Hp) > sd) ? (fabs(Hp) - sd)/(-kd) : 0.0;
              if(fabs(Hp) > coh + sg*mu)
                Vn[i] = fd3d_sgn(Hp)*(vs > vc ? vs : vc);
            }
          }
        }else
          Vn[i] = local_rs_E(f, i, Hp, kd, Ep[i], V[i]);
        if(fabs(Vn[i] - V[i]) > ch)
          ch = fabs(Vn[i] - V[i]);
      }
#ifdef FD3D_MPI
      if(t->mpi_size > 1){                         /* every rank needs all rates for the next sweep */
        MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, Vn, f->ccounts, f->cdispls, MPI_DOUBLE, t->comm);
        MPI_Allreduce(MPI_IN_PLACE, &ch, 1, MPI_DOUBLE, MPI_MAX, t->comm);
      }
#endif
      /* changed: by more than 1e-3 of the convergence tolerance (Newton from a nearby guess changes
         the last bits even for unchanged input, which must not keep a cell active) */
      for(i = 0; i < N; i++){
        chg[i] = fabs(Vn[i] - V[i]) > 1e-16*(fabs(V[i]) > 1.0 ? fabs(V[i]) : 1.0);
        if(fabs(Vn[i]) > vm)
          vm = fabs(Vn[i]);
      }
      memcpy(V, Vn, sizeof(double)*N);
      if(ch <= 1e-13*(vm > 1.0 ? vm : 1.0))
        break;     /* Jacobi converged (same rule as the prototype) */
    }
    itot += it + 1;
    if(f->law == 1 && pass == 0)
      memcpy(Vs, V, sizeof(double)*N);
    else{
      memcpy(f->V, V, sizeof(double)*N);
      if(f->law == 1)
        memcpy(f->thnew ? f->thnew : f->theta, th_p, sizeof(double)*N);
    }
    free(V);
    free(chg);
    free(act);
  }
  free(Vn);
  free(th_p);
  free(Ep);
  free(Vs);
  free(fd3d_H);
  return itot;
}

/* end of a fine step: tractions, slip by the trapezoid rule, state advanced, slip rates pushed */
void fd3d_step_end(struct fd3d *f)
{
  struct fd3d_tab *t = f->t;
  int N = f->N, i;
  double dt = t->dt, eta = 0.5*t->rho*t->cT, *Vold = f->Vold;
  double *Vm;
  apply_k1(f, f->V, f->work);
  if(f->nl){
    Vm = (double *)calloc((size_t)N, sizeof(double));   /* calloc: silences -Wmaybe-uninitialized */
    for(i = 0; i < N; i++){
      f->tau[i] = f->H[i] + 0.5*f->work[i] + (0.5*kdiag(f, i % f->nzp) - 0.5*eta)*f->V[i];
      Vm[i] = 0.5*(Vold[i] + f->V[i]);                    /* midpoint rate of the step */
    }
    fd3d_push(f, Vm);
    for(i = 0; i < N; i++)
      f->delta[i] += Vm[i]*dt;
    if(f->path)
      for(i = 0; i < N; i++)
        f->dpath[i] += 0.5*(fabs(Vold[i]) + fabs(f->V[i]))*dt;
    free(Vm);
  }else{
    for(i = 0; i < N; i++)
      f->tau[i] = f->H[i] + f->work[i] + kdiag(f, i % f->nzp)*f->V[i];
    fd3d_push(f, f->V);
    for(i = 0; i < N; i++)
      f->delta[i] += f->V[i]*dt;
    if(f->path)
      for(i = 0; i < N; i++)
        f->dpath[i] += fabs(f->V[i])*dt;
  }
  f->time += dt;
}

/* one fine step (fd3d.h): dispatches to the surface paths, else known part and coupled solve */
int fd3d_step(struct fd3d *f, const double *load)
{
  int it;
  double t0, t1;
  if(f->layer && f->layer->surf)
    return fd3d_step_surf(f, load);
  if(f->layer && f->layer->fft)
    return fd3d_step_layer_fft(f, load);
  if(f->layer)
    return fd3d_step_layer(f, load);
  t0 = fd3d_now();
  fd3d_step_begin(f, load);
  t1 = fd3d_now();
  fd3d_prof3[0] += t1 - t0;
  t0 = t1;
  it = fd3d_step_solve(f, NULL);
  t1 = fd3d_now();
  fd3d_prof3[1] += t1 - t0;
  t0 = t1;
  fd3d_step_end(f);
  t1 = fd3d_now();
  fd3d_prof3[2] += t1 - t0;
  fd3d_prof3[3] += 1.0;
  return it;
}

/* ---------------- variable substeps (k = 2, 4, ..., 64) ----------------
   A step of k fine substeps: the current step's own contribution is the operator
   K_k = sum_{l<=k} K[l] (first order, constant rate) or, for second-order marching,
   B_k V + C_k V_old with the rate linear across the step (weights w(l) = (k-l+1/2)/k,
   eta on the diagonal as in 2-D). These operators reach well beyond the 3 x 3
   stencil, so the implicit solve iterates: each sweep applies the full operator by
   FFT and solves locally with its self coefficient. Meant for slow phases (rate
   and state), where the rate dependence of friction dominates the self term. */

static int ilog2i(int k)
{
  int i = 0;
  while((1 << i) < k)
    i++;
  return i;
}

/* the operators of a step of k = 2^ik substeps (first-lag sums K_k), built on first use */
static void fd3d_kops(struct fd3d *f, int k)
{
  struct fd3d_tab *t = f->t;
  int ik = ilog2i(k), l, ii, jj, mirror = f->mirror;
  size_t Mhh = (size_t)t->Mx*t->Mh, M = (size_t)t->Mx*t->Mz, m;
  double eta = 0.5*t->rho*t->cT, w1 = (k - 0.5)/k;
  const fd3d_cplx *W;
  double w;
  _Complex double ks;
  size_t q;
  if(f->kop_B[ik])
    return;
  f->kop_B[ik] = (double _Complex *)calloc(Mhh, sizeof(double _Complex));
  f->kop_C[ik] = (double _Complex *)calloc(Mhh, sizeof(double _Complex));
  for(l = 1; l <= k && l <= t->L; l++){
    W = t->W_hat + (size_t)(l - 1)*Mhh;
    w = f->nl ? (k - l + 0.5)/k : 1.0;
    for(m = 0; m < Mhh; m++){
      f->kop_B[ik][m] += w*W[m];
      f->kop_C[ik][m] += (1.0 - w)*W[m];
    }
  }
  for(ii = 0; ii < t->Mx; ii++)
    for(jj = 0; jj < t->Mh; jj++){
      ks = t->Ks_hat[(size_t)ii*t->Mz + jj]*t->dt;
      q = (size_t)ii*t->Mh + jj;
      if(f->nl){
        f->kop_B[ik][q] += 0.5*k*ks + (w1 - 1.0)*eta;
        f->kop_C[ik][q] += 0.5*k*ks + (1.0 - w1)*eta;
      } else
        f->kop_B[ik][q] += k*ks;
    }
  /* self coefficients (offset 0; with the mirror the top row also sees its image at +1 row) */
  memset(t->work, 0, sizeof(double _Complex)*M);
  for(ii = 0; ii < t->Mx; ii++)
    for(jj = 0; jj < t->Mh; jj++)
      t->work[(size_t)ii*t->Mz + jj] = f->kop_B[ik][(size_t)ii*t->Mh + jj];
  fd3d_from_half(t, t->work);
  fd3d_fft2(t, t->work, +1);
  f->kop_self[ik] = creal(t->work[0])/M;
  f->kop_self_top[ik] = f->kop_self[ik] + (mirror ? creal(t->work[1])/M : 0.0);
}

/* operator (half spectrum) applied to a field: out = op * x (element order) */
static void kop_apply(struct fd3d *f, const double _Complex *opq, const double *x, double *out)
{
  struct fd3d_tab *t = f->t;
  size_t M = (size_t)t->Mx*t->Mz;
  int ii, jj, i, j, row0 = f->mirror ? f->nzp : f->next;
  fd3d_field_hat(f, x, t->work);
  for(ii = 0; ii < t->Mx; ii++)
    for(jj = 0; jj < t->Mh; jj++)
      t->work[(size_t)ii*t->Mz + jj] *= opq[(size_t)ii*t->Mh + jj];
  fd3d_from_half(t, t->work);
  fd3d_fft2(t, t->work, +1);
  for(i = 0; i < t->nx; i++)
    for(j = 0; j < f->nzp; j++)
      out[i*f->nzp + j] = creal(t->work[(size_t)i*t->Mz + row0 + j])/M;
}

/* push k fine slices: constant V (first order) or linear from Vold to V (second order) */
static void push_k_lin(struct fd3d *f, const double *Vold, const double *V, int k)
{
  struct fd3d_tab *t = f->t;
  size_t Mhh = (size_t)t->Mx*t->Mh, m;
  int q;
  double _Complex *a = (double _Complex *)malloc(sizeof(double _Complex)*(size_t)t->Mx*t->Mz);
  double w;
  fd3d_cplx *slot;
  int ii;
  int jj;
  size_t fq;
  fd3d_field_hat(f, Vold, a);
  fd3d_field_hat(f, V, t->work);
  for(q = 1; q <= k; q++){
    w = f->nl ? (q - 0.5)/k : 1.0;
    slot = f->hist + (size_t)(f->hk % t->L)*Mhh;

    for(ii = 0; ii < t->Mx; ii++)
      for(jj = 0; jj < t->Mh; jj++){
        fq = (size_t)ii*t->Mz + jj;
        slot[(size_t)ii*t->Mh + jj] = (fd3d_cplx)((1.0 - w)*a[fq] + w*t->work[fq]);
      }
    f->hk = (f->hk + 1) % t->L;
    if(f->nhist < t->L)
      f->nhist++;
  }
  (void)m;
  free(a);
}


/* ---------------- Newton-Krylov solve of a long step (rate and state), fd_plan.md L1 ----------------
   F(V) = Hc + B_k V - S(V; theta_p) = 0 for all cells, S the rate-and-state strength (odd in V),
   B_k the long-step operator (FFT convolution, self term included). Newton with backtracking on
   |F|_2; each Newton system J d = -F, J = B_k - diag(S'), by restarted GMRES, right-preconditioned
   with P = diag(kd - S') (the local Jacobian). Locked cells stay at zero. Returns the number of
   Newton iterations, or -1 if not converged. */
static void nk_resid(struct fd3d *f, int ik, const double *Hc, const double *th, const double *V, double *F, double *conv)
{
  int i, N = f->N;
  kop_apply(f, f->kop_B[ik], V, conv);
  for(i = 0; i < N; i++){
    if(f->locked && f->locked[i]){
      F[i] = 0.0;
      continue;
    }
    F[i] = Hc[i] + conv[i] - fd3d_sgn(V[i])*rs_strength(f, i, fabs(V[i]), th[i]);
  }
}
/* Euclidean norm */
static double nk_norm2(int n, const double *x)
{
  double s = 0.0;
  int i;
  for(i = 0; i < n; i++)
    s += x[i]*x[i];
  return sqrt(s);
}
/* Newton-Krylov (GMRES with up to 40 Krylov vectors and 4 restarts, diagonal preconditioner) for the
   coupled rate-and-state solve of a step of k substeps, instead of the damped Jacobi iteration
   (f->nk, fd_plan.md L1) */
static int nk_solve(struct fd3d *f, int ik, const double *Hc, const double *th, double *V)
{
  int N = f->N, i, j, it, newton, m = 40, restarts = 4;
  double *F = malloc(sizeof(double)*N), *conv = malloc(sizeof(double)*N), *Dp = malloc(sizeof(double)*N), *Pinv = malloc(sizeof(double)*N);
  double *d = malloc(sizeof(double)*N), *Vt = malloc(sizeof(double)*N), *Ft = malloc(sizeof(double)*N), *w = malloc(sizeof(double)*N);
  double *Vk = malloc(sizeof(double)*(size_t)(m + 1)*N), *Hh = calloc((size_t)(m + 1)*m, sizeof(double)), *cs = malloc(sizeof(double)*m), *sn = malloc(sizeof(double)*m), *g = malloc(sizeof(double)*(m + 1)), *y = malloc(sizeof(double)*m);
  double hmax = 0.0, fn, vm;
  int ok = -1;
  double finf;
  double lam;
  double fn_new;
  double dinf;
  int row;
  double kd;
  int r;
  double b0;
  double tol;
  double beta;
  double *vj;
  double *vn;
  double hn;
  int k2;
  double h;
  double *vk2;
  double a1;
  double a2;
  double rr;
  int jj;
  int nj;
  double s;
  for(i = 0; i < N; i++)
    if(fabs(Hc[i]) > hmax)
      hmax = fabs(Hc[i]);
  nk_resid(f, ik, Hc, th, V, F, conv);
  fn = nk_norm2(N, F);
  for(newton = 0; newton < 40; newton++){
    finf = 0.0;
    dinf = 0.0;
    for(i = 0; i < N; i++)
      if(fabs(F[i]) > finf)
        finf = fabs(F[i]);
    vm = 1e-9;
    for(i = 0; i < N; i++)
      if(fabs(V[i]) > vm)
        vm = fabs(V[i]);
    if(finf <= 1e-11*(hmax > 1.0 ? hmax : 1.0)){
      ok = newton;
      break;
    }
    /* Jacobian diagonal parts */
    for(i = 0; i < N; i++){
      row = i % f->nzp;
      kd = (f->mirror && row == 0) ? f->kop_self_top[ik] : f->kop_self[ik];
      if(f->locked && f->locked[i]){
        Dp[i] = 0.0;
        Pinv[i] = 0.0;
        continue;
      }
      Dp[i] = rs_dstrength(f, i, fabs(V[i]), th[i]);
      Pinv[i] = 1.0/(kd - Dp[i]);
    }
    /* GMRES for J d = -F, right preconditioned, x = P^{-1} z */
    memset(d, 0, sizeof(double)*N);
    {
      b0 = fn;
      tol = 1e-6*b0;
      for(r = 0; r < restarts; r++){
        /* residual r0 = -F - J d */
        kop_apply(f, f->kop_B[ik], d, conv);
        for(i = 0; i < N; i++)
          w[i] = (f->locked && f->locked[i]) ? 0.0 : -F[i] - (conv[i] - Dp[i]*d[i]);
        beta = nk_norm2(N, w);
        if(beta <= tol)
          break;
        for(i = 0; i < N; i++)
          Vk[i] = w[i]/beta;
        memset(g, 0, sizeof(double)*(m + 1));
        g[0] = beta;
        for(j = 0; j < m; j++){
          vj = Vk + (size_t)j*N;
          vn = Vk + (size_t)(j + 1)*N;

          for(i = 0; i < N; i++)
            Ft[i] = Pinv[i]*vj[i];
          kop_apply(f, f->kop_B[ik], Ft, conv);
          for(i = 0; i < N; i++)
            vn[i] = (f->locked && f->locked[i]) ? 0.0 : conv[i] - Dp[i]*Ft[i];
          for(k2 = 0; k2 <= j; k2++){                 /* modified Gram-Schmidt */
            h = 0.0;
            vk2 = Vk + (size_t)k2*N;
            for(i = 0; i < N; i++)
              h += vn[i]*vk2[i];
            Hh[(size_t)k2*m + j] = h;
            for(i = 0; i < N; i++)
              vn[i] -= h*vk2[i];
          }
          hn = nk_norm2(N, vn);
          Hh[(size_t)(j + 1)*m + j] = hn;
          if(hn > 0.0)
            for(i = 0; i < N; i++)
              vn[i] /= hn;
          for(k2 = 0; k2 < j; k2++){                  /* apply the previous rotations */
            a1 = Hh[(size_t)k2*m + j];
            a2 = Hh[(size_t)(k2 + 1)*m + j];
            Hh[(size_t)k2*m + j] = cs[k2]*a1 + sn[k2]*a2;
            Hh[(size_t)(k2 + 1)*m + j] = -sn[k2]*a1 + cs[k2]*a2;
          }
          {
            a1 = Hh[(size_t)j*m + j];
            a2 = Hh[(size_t)(j + 1)*m + j];
            rr = sqrt(a1*a1 + a2*a2);
            cs[j] = rr > 0 ? a1/rr : 1.0;
            sn[j] = rr > 0 ? a2/rr : 0.0;
            Hh[(size_t)j*m + j] = rr;
            Hh[(size_t)(j + 1)*m + j] = 0.0;
            g[j + 1] = -sn[j]*g[j];
            g[j] = cs[j]*g[j];
          }
          if(fabs(g[j + 1]) <= tol){
            j++;
            break;
          }
        }
        if(j > m)
          j = m;
        {                                              /* back substitution, d += P^{-1} V y */
          nj = j;
          for(jj = nj - 1; jj >= 0; jj--){
            s = g[jj];
            for(k2 = jj + 1; k2 < nj; k2++)
              s -= Hh[(size_t)jj*m + k2]*y[k2];
            y[jj] = s/Hh[(size_t)jj*m + jj];
          }
          for(i = 0; i < N; i++){
            s = 0.0;
            for(k2 = 0; k2 < nj; k2++)
              s += Vk[(size_t)k2*N + i]*y[k2];
            d[i] += Pinv[i]*s;
          }
        }
      }
    }
    /* backtracking line search on |F|_2 */
    lam = 1.0;
    for(it = 0; it < 12; it++){
      for(i = 0; i < N; i++)
        Vt[i] = V[i] + lam*d[i];
      nk_resid(f, ik, Hc, th, Vt, Ft, conv);
      fn_new = nk_norm2(N, Ft);
      if(isfinite(fn_new) && fn_new <= (1.0 - 1e-4*lam)*fn)
        break;
      lam *= 0.5;
    }
    if(it >= 12)
      break;                                /* no decrease: give up */
    for(i = 0; i < N; i++){
      if(fabs(lam*d[i]) > dinf)
        dinf = fabs(lam*d[i]);
      V[i] = Vt[i];
    }
    memcpy(F, Ft, sizeof(double)*N);
    fn = fn_new;
    if(dinf <= 1e-12*vm){
      ok = newton + 1;
      break;
    }
  }
  free(F);
  free(conv);
  free(Dp);
  free(Pinv);
  free(d);
  free(Vt);
  free(Ft);
  free(w);
  free(Vk);
  free(Hh);
  free(cs);
  free(sn);
  free(g);
  free(y);
  return ok;
}

/* one step of k fine steps (fd3d.h) with the load at its end; returns the number of sweeps, -1 if k is not possible,
   -2 if the fault solve did not converge (halve k and repeat) */
int fd3d_step_k(struct fd3d *f, const double *load, int k)
{
  struct fd3d_tab *t = f->t;
  int N = f->N, i, it, pass, itot = 0, ik;
  double dt = t->dt*k, *Vold, *Hc, *Vit, *Vn, *conv, *th_p = NULL, *Vs = NULL;
  int nit;
  double ch;
  double vm;
  int row;
  double kd;
  double Hp;
  double d0s;
  double dm;
  double mu;
  double slope;
  double vo;
  double vn;
  double vomax;
  double vnmax;
  int io;
  int in_;
  if(k <= 1 && !f->generic)
    return fd3d_step(f, load);
  if(k > 64 || (k & (k - 1)))
    return -1;
  if(t->mpi_size > 1)
    return -1;                  /* long steps: one rank only (to be rewritten, fd_plan.md) */
  ik = ilog2i(k);
  fd3d_kops(f, k);
  Vold = (double *)malloc(sizeof(double)*N);
  Hc = (double *)malloc(sizeof(double)*N);
  Vit = (double *)malloc(sizeof(double)*N);
  Vn = (double *)malloc(sizeof(double)*N);
  conv = (double *)malloc(sizeof(double)*N);
  memcpy(Vold, f->V, sizeof(double)*N);
  known_k(f, k);
  if(load)
    for(i = 0; i < N; i++)
      f->H[i] += load[i];
  memcpy(Hc, f->H, sizeof(double)*N);
  if(f->nl){
    kop_apply(f, f->kop_C[ik], Vold, conv);
    for(i = 0; i < N; i++)
      Hc[i] += conv[i];
  }
  if(f->law == 1){
    th_p = (double *)malloc(sizeof(double)*N);
    Vs = (double *)malloc(sizeof(double)*N);
  }
  for(pass = 0; pass < (f->law == 1 ? 2 : 1); pass++){
    memcpy(Vit, pass == 0 ? Vold : Vs, sizeof(double)*N);
    if(f->law == 1)
      for(i = 0; i < N; i++)
        th_p[i] = theta_adv(f, i, f->theta[i], Vold[i], pass == 0 ? Vold[i] : Vs[i], dt);
    if(f->law == 1 && f->nk){
      /* Newton-Krylov instead of the damped Jacobi iteration (fd_plan.md L1) */
      nit = nk_solve(f, ik, Hc, th_p, Vit);
      it = (nit >= 0) ? nit : 500;
    }else
      for(it = 0; it < 500; it++){
        ch = 0.0;
        vm = 0.0;
        kop_apply(f, f->kop_B[ik], Vit, conv);
        for(i = 0; i < N; i++){
          row = i % f->nzp;
          kd = (f->mirror && row == 0) ? f->kop_self_top[ik] : f->kop_self[ik];
          Hp = Hc[i] + conv[i] - kd*Vit[i];
          if(f->law == 0){
            d0s = f->delta[i] + (f->nl ? 0.5*dt*Vold[i] : 0.0);
            dm = fabs(d0s);
            mu = dm < f->d0 ? f->mu_s - (f->mu_s - f->mu_d)*dm/f->d0 : f->mu_d;
            slope = dm < f->d0 ? f->sigma[i]*(f->mu_s - f->mu_d)*(f->nl ? 0.5 : 1.0)*dt/f->d0 : 0.0;
            Vn[i] = local_sw(f, i, Hp, kd, f->sigma[i]*mu, slope);
          }else
            Vn[i] = local_rs(f, i, Hp, kd, th_p[i], Vit[i]);
          if(fabs(Vn[i] - Vit[i]) > ch)
            ch = fabs(Vn[i] - Vit[i]);
          if(fabs(Vn[i]) > vm)
            vm = fabs(Vn[i]);
        }
        /* damped Jacobi: the long-step operator is not diagonally dominant */
        for(i = 0; i < N; i++)
          Vit[i] += f->kdamp*(Vn[i] - Vit[i]);
        if(!isfinite(ch))
          break;
        if(ch <= 1e-12*(vm > 1e-9 ? vm : 1e-9))
          break;
      }
    itot += it + 1;
    {
      /* a long step must not change the peak slip rate much (the step selector aims at
         10 percent); a jump by more than a factor of two means the step was too long or
         the iteration settled on a spurious solution */
      vo = 0.0;
      vn = 0.0;
      for(i = 0; i < N; i++){
        if(fabs(Vold[i]) > vo)
          vo = fabs(Vold[i]);
        if(fabs(Vit[i]) > vn)
          vn = fabs(Vit[i]);
      }
      if(vn > 2.0*vo + 1e-12)
        it = 500;
    }
    if(fd_opt.fd3d_debug && (it >= 500 || !isfinite(Vit[0]))){
      vomax = 0.0;
      vnmax = 0.0;
      io = 0;
      in_ = 0;
      for(i = 0; i < N; i++){
        if(fabs(Vold[i]) > vomax){
          vomax = fabs(Vold[i]);
          io = i;
        }
        if(fabs(Vit[i]) > vnmax){
          vnmax = fabs(Vit[i]);
          in_ = i;
        }
      }
      fprintf(stderr, "fd3d_step_k: k %d pass %d rejected after %d its: vmax old %.3e (cell %d) new %.3e (cell %d)\n", k, pass, it, vomax, io, vnmax, in_);
    }
    if(it >= 500 || !isfinite(Vit[0])){
      /* not converged: leave the state untouched, the caller retries with fewer substeps */
      free(Vold);
      free(Hc);
      free(Vit);
      free(Vn);
      free(conv);
      free(th_p);
      free(Vs);
      return -2;
    }
    if(f->law == 1 && pass == 0)
      memcpy(Vs, Vit, sizeof(double)*N);
  }
  memcpy(f->V, Vit, sizeof(double)*N);
  if(f->law == 1)
    memcpy(f->theta, th_p, sizeof(double)*N);
  kop_apply(f, f->kop_B[ik], f->V, conv);
  for(i = 0; i < N; i++)
    f->tau[i] = Hc[i] + conv[i];
  push_k_lin(f, Vold, f->V, k);
  for(i = 0; i < N; i++)
    f->delta[i] += (f->nl ? 0.5*(Vold[i] + f->V[i]) : f->V[i])*dt;
  f->time += dt;
  free(Vold);
  free(Hc);
  free(Vit);
  free(Vn);
  free(conv);
  free(th_p);
  free(Vs);
  return itot;
}
