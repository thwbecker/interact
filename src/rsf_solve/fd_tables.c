/*
  windowed dynamic-correction tables, see fd_tables.h. Port of
  shells.PairTable / inplane.W_table / antiplane.W_table_ap of the
  prototype; the test program test_fd_tables compares the result with
  tables dumped by the prototype.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include "fd_kernels.h"
#include "fd_tables.h"
#include "fd_hpdwn.h"
#include "fd_hpcdh.h"
#include "fd_opts.h"

static int g_cexp;
static int g_hp = 0;                             /* in-plane half plane by exact (DWN) kernels, fd_plan.md M10 */
/* receiver rows built by the dense builder (MPI, fd_plan.md M8): row i of the receiver segment is
   this rank's if (g_off + i) mod g_nrank = g_rank, the rows dealt out in turn so that rows of
   different cost (deep receivers see later arrivals) spread evenly over the ranks; g_nrank 0: all */
static int g_off = 0, g_rank = 0, g_nrank = 0;
#define FD_MINE(i) (g_nrank <= 0 || ((g_off + (i)) % g_nrank) == g_rank)
struct fd_ctab;
static void ct_init(struct fd_ctab *c, size_t ne);
static void ct_entry(struct fd_ctab *c, size_t e, const double *w, int L, double tol, double base);
static void ct_compress_pair(struct fd_pair *p, const double *xr, const double *yr, double mu, double nu);
static void ct_free(struct fd_ctab *c);
static void ct_append(struct fd_ctab *c, const struct fd_ctab *t, size_t e0);

/* two straight segments of equal element size and the same orientation: their pair is a Toeplitz
   table (a function of the element offset only) */
int fd_segments_parallel(const struct fd_segment *a, const struct fd_segment *b)
{
  double tol = 1e-12;
  return fabs(a->dx - b->dx) < tol * a->dx && (a->s[0] * b->s[0] + a->s[1] * b->s[1]) > 1.0 - tol;
}

/* receiver centre at Toeplitz offset m, in the source frame */
static void offset_point(const struct fd_segment *src, const struct fd_segment *rcv, int m, double *xr, double *yr, double Xg[2])
{
  double d0[2] = {rcv->X0[0] - src->X0[0], rcv->X0[1] - src->X0[1]};
  double base = d0[0] * src->s[0] + d0[1] * src->s[1];
  double perp[2] = {d0[0] - base * src->s[0], d0[1] - base * src->s[1]};
  double ns[2] = {-src->s[1], src->s[0]};
  Xg[0] = src->X0[0] + (base + m * src->dx) * src->s[0] + perp[0];
  Xg[1] = src->X0[1] + (base + m * src->dx) * src->s[1] + perp[1];
  *xr = (Xg[0] - src->X0[0]) * src->s[0] + (Xg[1] - src->X0[1]) * src->s[1];
  *yr = (Xg[0] - src->X0[0]) * ns[0] + (Xg[1] - src->X0[1]) * ns[1];
}

/* the Toeplitz pair of two parallel straight segments (fd_tables.h): per element offset m the static
   value and the lag increments W_l = K_l - K dt, by the closed form up to the switch lag and the
   large-time series beyond, the window ending where the increments stay below tol of the static
   envelope; spectra along the offsets for the history products of fd_march.c */
struct fd_pair *fd_pair_build(const struct fd_segment *src, const struct fd_segment *rcv, int mode,
    double dt, double et, double alpha, double beta, double rho,
    double tol, int lmax, int cap_ok, int M, char *errmsg)
{
  struct fd_pair *p;
  int ns = src->n, nr = rcv->n, nm = ns + nr - 1, i, l, lsw, lc, L, idx;
  double mu = rho * beta * beta, nu = (alpha * alpha - 2.0 * beta * beta) / (2.0 * (alpha * alpha - beta * beta));
  double xr, yr, Xg[2], rr, env, dmax = 0.0, rfar, gamma_switch = 10.0;
  double *Ws, *Wn, s0[3], s1[3], d[3], ts, tn, st[3], a2[2], b2[2], ns_src[2], nr_g[2];
  double _Complex *col;
  const double *ss = src->s, *sr = rcv->s;
  if(errmsg)
    errmsg[0] = 0;
  /* dense pairs: entry by entry and compressed at once when compression is on (polylines always;
     the full-window builder below holds np x lmax values and is kept for FD_CT_OFF and the tests) */
  if(src->pc || rcv->pc || (g_hp && mode == FD_MODE_INPLANE))      /* polylines; the half plane (no Toeplitz pairs) */
    return fd_pair_build_poly(src, rcv, mode, dt, et, alpha, beta, rho, tol, lmax, M, errmsg);
  if((!fd_segments_parallel(src, rcv) || src->kind != FD_SEG_FAULT || rcv->kind != FD_SEG_FAULT || fd_opt.force_dense)
     && fd_opt.ctol > 0.0)
    return fd_pair_build_poly(src, rcv, mode, dt, et, alpha, beta, rho, tol, lmax, M, errmsg);
  if(!fd_segments_parallel(src, rcv) || src->kind != FD_SEG_FAULT || rcv->kind != FD_SEG_FAULT || fd_opt.force_dense)
    return fd_pair_build_dense(src, rcv, mode, dt, et, alpha, beta, rho, tol, lmax, cap_ok, M, errmsg);
  if(lmax <= 0){
    /* generous bound: S arrival at the farthest pair times (1 + 2/sqrt(tol)) */
    for(i = -(ns - 1); i <= nr - 1; i++){
      offset_point(src, rcv, i, &xr, &yr, Xg);
      if(hypot(xr, yr) > dmax)
        dmax = hypot(xr, yr);
    }
    lmax = (int)ceil((dmax + src->dx) / beta / dt * (1.0 + 2.0 / sqrt(tol))) + 2;
  }
  p = (struct fd_pair *)calloc(1, sizeof(*p));
  p->src = src;
  p->rcv = rcv;
  p->mode = mode;
  p->dt = dt;
  p->et = et;
  p->nm = nm;
  p->has_normal = (mode == FD_MODE_INPLANE);
  p->m = (int *)malloc(sizeof(int) * nm);
  p->ks_row = (double *)malloc(sizeof(double) * nm);
  p->kn_row = (double *)malloc(sizeof(double) * nm);
  Ws = (double *)malloc(sizeof(double) * (size_t)nm * lmax);
  Wn = (double *)calloc((size_t)nm * lmax, sizeof(double));
  /* receiver normal in the source frame (antiplane traction projection) */
  nr_g[0] = -sr[1];
  nr_g[1] = sr[0];
  ns_src[0] = nr_g[0] * ss[0] + nr_g[1] * ss[1];
  ns_src[1] = nr_g[0] * (-ss[1]) + nr_g[1] * ss[0];
  for(i = 0; i < nm; i++){
    p->m[i] = i - (ns - 1);
    offset_point(src, rcv, p->m[i], &xr, &yr, Xg);
    if(mode == FD_MODE_INPLANE){
      fd_static_inplane(xr, yr, src->a, mu, nu, st);
      fd_project(st[0], st[1], st[2], ss, sr, &p->ks_row[i], &p->kn_row[i]);
      rfar = fmax(hypot(xr + src->a, yr), hypot(xr - src->a, yr));
      lsw = (int)ceil(gamma_switch * rfar / beta / dt - et) + 2;      /* first column using the series */
      if(lsw > lmax)
        lsw = lmax;
      lc = lsw;
      /* closed form for columns 0..lc-1: levels 0, et dt, (et+1) dt, ... */
      fd_seg_ramp_inplane(xr, yr, 0.0, src->a, alpha, beta, rho, s0);
      for(l = 0; l < lc; l++){
        fd_seg_ramp_inplane(xr, yr, (et + l) * dt, src->a, alpha, beta, rho, s1);
        d[0] = s1[0] - s0[0];
        d[1] = s1[1] - s0[1];
        d[2] = s1[2] - s0[2];
        fd_project(d[0], d[1], d[2], ss, sr, &ts, &tn);
        Ws[(size_t)i * lmax + l] = ts - p->ks_row[i] * dt;
        Wn[(size_t)i * lmax + l] = tn - p->kn_row[i] * dt;
        memcpy(s0, s1, sizeof(s0));
      }
      /* series beyond: column l-1 (1-based lag l >= lsw) covers [(et+l-2) dt, (et+l-1) dt] */
      for(l = lsw; l <= lmax; l++){
        fd_series_inplane(xr, yr, (l - 2 + et) * dt, dt, src->a, alpha, beta, rho, d);
        fd_project(d[0], d[1], d[2], ss, sr, &ts, &tn);
        Ws[(size_t)i * lmax + (l - 1)] = ts;
        Wn[(size_t)i * lmax + (l - 1)] = tn;
      }
    }else{
      fd_static_antiplane(xr, yr, src->a, mu, a2);
      p->ks_row[i] = ns_src[0] * a2[0] + ns_src[1] * a2[1];
      p->kn_row[i] = 0.0;
      fd_seg_ramp_antiplane(xr, yr, 0.0, src->a, beta, rho, a2);
      for(l = 0; l < lmax; l++){
        fd_seg_ramp_antiplane(xr, yr, (et + l) * dt, src->a, beta, rho, b2);
        Ws[(size_t)i * lmax + l] = ns_src[0] * (b2[0] - a2[0]) + ns_src[1] * (b2[1] - a2[1]) - p->ks_row[i] * dt;
        a2[0] = b2[0];
        a2[1] = b2[1];
      }
    }
  }
  /* window: last column where |W| exceeds tol times the static interaction envelope */
  L = 0;
  for(i = 0; i < nm; i++){
    offset_point(src, rcv, p->m[i], &xr, &yr, Xg);
    rr = fmax(hypot(xr, yr), src->a);
    env = mu * src->dx * src->dx / (2.0 * M_PI * (mode == FD_MODE_INPLANE ? (1.0 - nu) : 1.0) * rr * rr) * dt;
    for(l = lmax - 1; l >= 0; l--)
      if(fabs(Ws[(size_t)i * lmax + l]) > tol * env || fabs(Wn[(size_t)i * lmax + l]) > tol * env)
        break;
    if(l + 1 > L)
      L = l + 1;
  }
  if(L < 1)
    L = 1;
  if(L >= lmax){
    if(!cap_ok){
      if(errmsg)
        sprintf(errmsg, "window reached lmax = %d; increase lmax", lmax);
      free(Ws);
      free(Wn);
      fd_pair_free(p);
      return NULL;
    }
    L = lmax - 1;
  }
  p->L = L;
  p->M = M > 0 ? M : fd_fft_size_for(nm);
  p->pf = fd_fft_plan_create(p->M, FD_FFT_FORWARD);
  p->pb = fd_fft_plan_create(p->M, FD_FFT_BACKWARD);
  p->Ws_hat = (double _Complex *)malloc(sizeof(double _Complex) * (size_t)L * p->M);
  p->Wn_hat = p->has_normal ? (double _Complex *)malloc(sizeof(double _Complex) * (size_t)L * p->M) : NULL;
  col = (double _Complex *)malloc(sizeof(double _Complex) * p->M);
  for(l = 0; l < L; l++){
    memset(col, 0, sizeof(double _Complex) * p->M);
    for(i = 0; i < nm; i++){
      idx = p->m[i] >= 0 ? p->m[i] : p->M + p->m[i];
      col[idx] = Ws[(size_t)i * lmax + l];
    }
    fd_fft_exec(p->pf, col, p->Ws_hat + (size_t)l * p->M);
    if(p->has_normal){
      memset(col, 0, sizeof(double _Complex) * p->M);
      for(i = 0; i < nm; i++){
        idx = p->m[i] >= 0 ? p->m[i] : p->M + p->m[i];
        col[idx] = Wn[(size_t)i * lmax + l];
      }
      fd_fft_exec(p->pf, col, p->Wn_hat + (size_t)l * p->M);
    }
  }
  free(col);
  free(Ws);
  free(Wn);
  return p;
}


/* the window of an entry ends once the criterion has held for FD_QUIET lags after the S arrival
   from the far end of the source */
#define FD_QUIET 32


/* ---------------- polyline segments (curved faults, fd_plan.md M7) ----------------
   Entries are built one at a time with each element's own centre, tangent and half-length, the
   window ended once the criterion has held for FD_QUIET lags after the far S arrival, and
   compressed at once (D2), so no full window of the pair is ever held. */
/* The lags are computed at least up to lmin (in-plane: the end of the entry's reflected window, so
   that the direct part is present wherever the window is kept). With tail (in-plane), the lags are
   also computed at least up to the switch to the large-time series, and
   tail_out gets the sum of the increments of all lags from the first one not computed onwards: the
   series' increments telescope, so this sum is the series with dt -> infinity at that lag */
static void poly_entry(const struct fd_segment *src, const struct fd_segment *rcv, int i, int j, int mode,
    double dt, double et, double alpha, double beta, double rho, double mu, double nu, double tol, int lmax, int full,
    int tail, int lmin, double *W, double *Wn, double *Kp, double *Kn, double *env_out, double *tail_out)
{
  double Xr[2], tr[2], ar, Xs[2], ts_[2], as, dd[2], x, y, st[3], s0[3], s1[3], d[3], ts, tn, rfar, rr, env, a2[2], b2[2], nrg[2], nss[2];
  int l, lsw, lS, quiet, k;
  fd_seg_element(rcv, i, Xr, tr, &ar);
  fd_seg_element(src, j, Xs, ts_, &as);
  dd[0] = Xr[0] - Xs[0];
  dd[1] = Xr[1] - Xs[1];
  x = dd[0]*ts_[0] + dd[1]*ts_[1];
  y = -dd[0]*ts_[1] + dd[1]*ts_[0];
  rr = fmax(hypot(x, y), as);
  env = mu*(2.0*as)*(2.0*as)/(2.0*M_PI*(mode == FD_MODE_INPLANE ? (1.0 - nu) : 1.0)*rr*rr)*dt;
  *env_out = env;
  tail_out[0] = 0.0;
  tail_out[1] = 0.0;
  for(l = 0; l < lmax; l++){
    W[l] = 0.0;
    Wn[l] = 0.0;
  }
  if(mode == FD_MODE_INPLANE){
    fd_static_inplane(x, y, as, mu, nu, st);
    fd_project(st[0], st[1], st[2], ts_, tr, Kp, Kn);
    rfar = fmax(hypot(x + as, y), hypot(x - as, y));
    lsw = (int)ceil(10.0*rfar/beta/dt - et) + 2;
    lS = (int)ceil(rfar/beta/dt) + 2;
    quiet = 0;
    fd_seg_ramp_inplane(x, y, 0.0, as, alpha, beta, rho, s0);
    for(l = 0; l < lmax; l++){
      if(l < lsw){
        fd_seg_ramp_inplane(x, y, (et + l)*dt, as, alpha, beta, rho, s1);
        for(k = 0; k < 3; k++)
          d[k] = s1[k] - s0[k];
        memcpy(s0, s1, sizeof(s0));
        fd_project(d[0], d[1], d[2], ts_, tr, &ts, &tn);
        W[l] = ts - (*Kp)*dt;
        Wn[l] = tn - (*Kn)*dt;
      }else{
        fd_series_inplane(x, y, (l - 1 + et)*dt, dt, as, alpha, beta, rho, d);
        fd_project(d[0], d[1], d[2], ts_, tr, &ts, &tn);
        W[l] = ts;
        Wn[l] = tn;
      }
      if(l > lS && fabs(W[l]) <= tol*env && fabs(Wn[l]) <= tol*env)
        quiet++;
      else
        quiet = 0;
      if(quiet >= FD_QUIET && !full && (!tail || l + 1 >= lsw) && l + 1 >= lmin)
        break;
    }
    if(tail){
      /* lags l + 1 onwards (l the last computed); W[l'] uses t = (l' - 1 + et) dt in the series */
      if(l > lmax - 1)
        l = lmax - 1;
      fd_series_inplane(x, y, (l + et)*dt, 1e100, as, alpha, beta, rho, d);
      fd_project(d[0], d[1], d[2], ts_, tr, &tail_out[0], &tail_out[1]);
    }
    return;
  }
  /* antiplane */
  nrg[0] = -tr[1];
  nrg[1] = tr[0];
  nss[0] = nrg[0]*ts_[0] + nrg[1]*ts_[1];
  nss[1] = nrg[0]*(-ts_[1]) + nrg[1]*ts_[0];
  fd_static_antiplane(x, y, as, mu, a2);
  *Kp = nss[0]*a2[0] + nss[1]*a2[1];
  *Kn = 0.0;
  rfar = fmax(hypot(x + as, y), hypot(x - as, y));
  lS = (int)ceil(rfar/beta/dt) + 2;
  quiet = 0;
  fd_seg_ramp_antiplane(x, y, 0.0, as, beta, rho, a2);
  for(l = 0; l < lmax; l++){
    fd_seg_ramp_antiplane(x, y, (et + l)*dt, as, beta, rho, b2);
    W[l] = nss[0]*(b2[0] - a2[0]) + nss[1]*(b2[1] - a2[1]) - (*Kp)*dt;
    a2[0] = b2[0];
    a2[1] = b2[1];
    if(l > lS && fabs(W[l]) <= tol*env)
      quiet++;
    else
      quiet = 0;
    if(quiet >= FD_QUIET)
      break;
  }
}

/* append a chunk's compressed entries (rows in order) to the pair's table */
static void ct_append(struct fd_ctab *c, const struct fd_ctab *t, size_t e0)
{
  size_t e, k;
  for(e = 0; e < t->ne; e++){
    c->hi[e0 + e] = t->hi[e];
    c->nm[e0 + e] = t->nm[e];
    c->woff[e0 + e] = c->nw + t->woff[e];
    c->moff[e0 + e] = c->nrun + t->moff[e];
    c->kb[e0 + e] = t->kb[e];
  }
  if(c->nw + t->nw > c->nwcap){
    c->nwcap = c->nw + t->nw + 16;
    c->W = (fd_ctab_real *)realloc(c->W, sizeof(fd_ctab_real)*c->nwcap);
  }
  memcpy(c->W + c->nw, t->W, sizeof(fd_ctab_real)*t->nw);
  c->nw += t->nw;
  if(c->nrun + t->nrun > c->nruncap){
    c->nruncap = c->nrun + t->nrun + 16;
    c->run = (struct fd_crun *)realloc(c->run, sizeof(struct fd_crun)*c->nruncap);
  }
  for(k = 0; k < t->nrun; k++)
    c->run[c->nrun + k] = t->run[k];
  c->nrun += t->nrun;
  c->nlag_win += t->nlag_win;
}

/* the reflected part of the half-plane tables of a pair (fd_plan.md M10): receiver rows r0 .. r1 - 1,
   lags 0 .. nt - 1 (ramp responses os, on; static ks, kn), in fd_project's convention */
static int hp_reflected(const struct fd_segment *src, const struct fd_segment *rcv, const int *rows, int nr,
                        double alpha, double beta, double rho, double dt, int nt, double *os, double *on, double *ks, double *kn)
{
  int cdh;
  int ns, i, j, rc;
  double X[2], t[2], a;
  double *sx, *sz, *stx, *stz, *sa, *rx, *rz, *rtx, *rtz, *px, *pz;
  ns = src->n;
  px = (double *)malloc(sizeof(double)*2*rcv->n);
  pz = px + rcv->n;
  for(i = 0; i < rcv->n; i++){                   /* all receivers: the discretisation independent of the rows */
    fd_seg_element(rcv, i, X, t, &a);
    px[i] = X[0];
    pz[i] = -X[1];
  }
  sx = (double *)malloc(sizeof(double)*5*ns);
  sz = sx + ns;
  stx = sz + ns;
  stz = stx + ns;
  sa = stz + ns;
  rx = (double *)malloc(sizeof(double)*4*(nr > 0 ? nr : 1));
  rz = rx + nr;
  rtx = rz + nr;
  rtz = rtx + nr;
  for(j = 0; j < ns; j++){                       /* (x, z) frame, z = -y */
    fd_seg_element(src, j, X, t, &a);
    sx[j] = X[0];
    sz[j] = -X[1];
    stx[j] = t[0];
    stz[j] = -t[1];
    sa[j] = a;
  }
  for(i = 0; i < nr; i++){
    fd_seg_element(rcv, rows[i], X, t, &a);
    rx[i] = X[0];
    rz[i] = -X[1];
    rtx[i] = t[0];
    rtz[i] = -t[1];
  }
  rc = 0;
  /* FD_HP_METHOD: cdh (Cagniard-de Hoop, fd_hpcdh.c, fd_plan.md M11; the default since 2026-11-22:
     exact samples of the response, set-up cost entries times lags) or dwn (the discrete wavenumber
     tables of fd_hpdwn.c, band-limited, the earlier default; kept as the reference) */
  cdh = (fd_opt.hp_method == FD_HP_CDH);
  if((nr > 0) && cdh)
    rc = fd_hpcdh_batch(ns, sx, sz, stx, stz, sa, nr, rx, rz, rtx, rtz, rcv->n, px, pz, alpha, beta, rho, dt, nt, os, on, ks, kn);
  else if(nr > 0)
    rc = fd_hpdwn_batch_ext(ns, sx, sz, stx, stz, sa, nr, rx, rz, rtx, rtz, rcv->n, px, pz, alpha, beta, rho, dt, nt, os, on, ks, kn);
  free(sx);
  free(rx);
  free(px);
  return rc;
}

/* the reflected part of one entry added to its full-plane window: static K += k, increments
   W[l] (lag l + 1) += s(l + 1) - s(l) - k dt for the lags of the reflected window */
static void hp_add(const double *os, const double *on, const double *ks, const double *kn, size_t eo, int nt, int lmax,
                   double dt, double *W, double *Wn, double *Ks, double *Kn)
{
  int l, lm;
  const double *a;
  const double *b;
  a = os + eo*nt;
  b = on + eo*nt;
  *Ks += ks[eo];
  *Kn += kn[eo];
  lm = (nt - 1 < lmax) ? nt - 1 : lmax;
  for(l = 0; l < lm; l++){
    W[l] += a[l + 1] - a[l] - ks[eo]*dt;
    Wn[l] += b[l + 1] - b[l] - kn[eo]*dt;
  }
}

/* -fd_tail: the increments of lags hiL + 1 .. lmax - 1 (W holds the computed direct lags and the
   reflected ones, zero elsewhere) and the large-time series of the direct part beyond the computed
   lags (tl, poly_entry) added to lag hiL, so that the truncated window still gives the response to a
   slip rate that has been constant for longer than the window. Without it, the dropped tail acts as
   a damping during slow slip that reduced the slip of in-plane half-plane events by 10 to 20 percent
   at -fd_tol 1e-2 (fd_plan.md, 2026-12-20); the reflected part beyond its window is not included */
static void tail_lump(double *W, double *Wn, int hiL, int lmax, const double *tl)
{
  int l;
  double ss;
  double sn;
  ss = tl[0];
  sn = tl[1];
  for(l = hiL + 1; l < lmax; l++){
    ss += W[l];
    sn += Wn[l];
  }
  W[hiL] += ss;
  Wn[hiL] += sn;
}

/* the envelope of the reflected part of entry (receiver i, source j) of an in-plane pair: the
   window criterion's static envelope with the distance along the image path (source mirrored at
   the free surface y = 0) in place of the direct distance */
static double hp_env(const struct fd_segment *src, const struct fd_segment *rcv, int i, int j, double mu, double nu,
                     double dt)
{
  double Xr[2], tr[2], ar, Xs[2], ts_[2], as, ri;
  fd_seg_element(rcv, i, Xr, tr, &ar);
  fd_seg_element(src, j, Xs, ts_, &as);
  ri = fmax(hypot(Xr[0] - Xs[0], Xr[1] + Xs[1]), as);
  return mu*(2.0*as)*(2.0*as)/(2.0*M_PI*(1.0 - nu)*ri*ri)*dt;
}

/* the last lag index l (W[l], lag l + 1) at which the reflected increments of entry eo exceed thr,
   -1 if none. Judged against the full-plane envelope alone, the reflected part of a pair whose
   image path is much longer than its direct distance (deep elements of a fault normal to the
   surface: increments -k dt before the reflected arrival, the arrival itself) falls below the
   window criterion and was cut, which changed half-plane ruptures completely at -fd_tol 1e-2
   (fd_plan.md, 2026-12-20) */
static int hp_last(const double *os, const double *on, const double *ks, const double *kn, size_t eo, int nt, int lmax,
                   double dt, double thr)
{
  int l, lm;
  const double *a;
  const double *b;
  a = os + eo*nt;
  b = on + eo*nt;
  lm = (nt - 1 < lmax) ? nt - 1 : lmax;
  for(l = lm - 1; l >= 0; l--)
    if(fabs(a[l + 1] - a[l] - ks[eo]*dt) > thr || fabs(b[l + 1] - b[l] - kn[eo]*dt) > thr)
      return l;
  return -1;
}

/* the dense pair of two segments of any geometry (fd_tables.h), built entry by entry (poly_entry:
   rotated closed-form kernels), with the half-plane reflected part added (hp_reflected) and the lag
   increments compressed (ct_compress_pair); only the rows r0 .. r1 of this MPI rank are filled */
/* bytes for the reflected series of one block of receiver rows: a quarter of the physical memory
   (at least 1e9), FD_HP_MEM to override */
static double hp_block_bytes(void)
{
  double m;
  long pages, psize;
  if(fd_opt.hp_mem > 0.0)
    return fd_opt.hp_mem;
  pages = sysconf(_SC_PHYS_PAGES);
  psize = sysconf(_SC_PAGESIZE);
  m = (pages > 0 && psize > 0) ? 0.25*(double)pages*(double)psize : 2e9;
  if(m < 1e9)
    m = 1e9;
  return m;
}

struct fd_pair *fd_pair_build_poly(const struct fd_segment *src, const struct fd_segment *rcv, int mode,
    double dt, double et, double alpha, double beta, double rho, double tol, int lmax, int M, char *errmsg)
{
  int hb, nbl, bl, b0, b1, ncb, nmine, nown, k0, k1;
  int *own, *pos;
  int *ch0;
  struct fd_pair *p;
  int ns, nr, i, j, L, full, nch, ch;
  size_t np;
  double mu, nu, dmax, Xr[2], tr[2], ar, Xs[2], ts_[2], as, ctol;
  struct fd_ctab *tcs, *tcn;
  int *Lch;
  int i0c;
  int i1c;
  int ic;
  int jc;
  int hiL;
  int hiR;
  size_t e;
  size_t el;
  double env;
  double envr;
  double cenv;
  double tl[2];
  double *W;
  double *Wn;
  int hp;
  int ntr;
  int hr0;
  int hr1;
  double dimg;
  double *hos;
  double *hon;
  double *hks;
  double *hkn;
  ns = src->n;
  nr = rcv->n;
  np = (size_t)ns*nr;
  mu = rho*beta*beta;
  nu = (alpha*alpha - 2.0*beta*beta)/(2.0*(alpha*alpha - beta*beta));
  if(errmsg)
    errmsg[0] = 0;
  dmax = 0.0;
  for(i = 0; i < nr; i++)
    for(j = 0; j < ns; j++){
      fd_seg_element(rcv, i, Xr, tr, &ar);
      fd_seg_element(src, j, Xs, ts_, &as);
      if(hypot(Xr[0] - Xs[0], Xr[1] - Xs[1]) + as > dmax)
        dmax = hypot(Xr[0] - Xs[0], Xr[1] - Xs[1]) + as;
    }
  if(lmax <= 0)
    lmax = (int)ceil(dmax/beta/dt*(1.0 + 2.0/sqrt(tol))) + 2;
  hp = g_hp && mode == FD_MODE_INPLANE && src->kind == FD_SEG_FAULT && rcv->kind == FD_SEG_FAULT;
  ntr = 0;
  hos = NULL;
  hon = NULL;
  hks = NULL;
  hkn = NULL;
  /* this rank's rows (all without MPI); pos[i]: row i's place among them */
  own = (int *)malloc(sizeof(int)*(nr > 0 ? nr : 1));
  pos = (int *)malloc(sizeof(int)*(nr > 0 ? nr : 1));
  nown = 0;
  for(i = 0; i < nr; i++){
    pos[i] = nown;
    if(FD_MINE(i))
      own[nown++] = i;
  }
  hr0 = 0;
  hr1 = nown;
  if(hp){
    /* the reflected waves (fd_plan.md M10): window of three S times along the image paths */
    dimg = 0.0;
    for(i = 0; i < nr; i++)                     /* all rows: the window independent of the MPI split */
      for(j = 0; j < ns; j++){
        fd_seg_element(rcv, i, Xr, tr, &ar);
        fd_seg_element(src, j, Xs, ts_, &as);
        if(hypot(Xr[0] - Xs[0], Xr[1] + Xs[1]) + as > dimg)
          dimg = hypot(Xr[0] - Xs[0], Xr[1] + Xs[1]) + as;
      }
    /* FD_HPDWN_WIN times the S time along the longest image path (default 1.5, formerly 3); the
       cost of the reflected tables grows with the square of this window (frequencies times
       wavenumbers). 1.5 changed the half-plane ruptures of run_tests.sh by at most 6 mm and PD13
       at 2 km not at all (fd_plan.md M10, 2026-11-17) */
    ntr = (int)ceil(fd_opt.hpdwn_win*dimg/beta/dt) + 64;
    if(ntr > lmax)
      lmax = ntr;
    /* the reflected series of a block of receiver rows at a time (below), the block sized so that
       its two series take at most hp_block_bytes (a quarter of the physical memory, FD_HP_MEM
       bytes to override): all rows at once took rows x sources x window x 16 bytes, 5 GB for a
       518-element section at 500 m and tens of GB at 250 m. Each entry's series does not depend
       on the block, so the tables do not either */
    hb = (int)(hp_block_bytes()/(16.0*(double)ns*ntr));
    if(hb < 1)
      hb = 1;
    if(hb > hr1 - hr0)
      hb = hr1 - hr0 > 0 ? hr1 - hr0 : 1;
    hos = (double *)malloc(sizeof(double)*(size_t)hb*ns*ntr);
    hon = (double *)malloc(sizeof(double)*(size_t)hb*ns*ntr);
    hks = (double *)malloc(sizeof(double)*(size_t)hb*ns);
    hkn = (double *)malloc(sizeof(double)*(size_t)hb*ns);
    if(!hos || !hon || !hks || !hkn){
      if(errmsg)
        sprintf(errmsg, "half-plane reflected tables failed (memory?)");
      free(hos);
      free(hon);
      free(hks);
      free(hkn);
      return NULL;
    }
  }
  ctol = (fd_opt.ctol > 0.0) ? fd_opt.ctol : 1e-14;
  full = fd_opt.poly_full;
  p = (struct fd_pair *)calloc(1, sizeof(*p));
  p->src = src;
  p->rcv = rcv;
  p->mode = mode;
  p->dt = dt;
  p->et = et;
  p->dense = 1;
  p->compressed = 1;
  p->has_normal = (mode == FD_MODE_INPLANE);
  p->M = M;
  p->Kd_s = (double *)malloc(sizeof(double)*(np > 0 ? np : 1));
  p->Kd_n = (double *)calloc(np > 0 ? np : 1, sizeof(double));
  /* receiver rows in blocks (the reflected series of a block at a time, above), each block in
     chunks, each chunk compressed into its own table (OpenMP threads when the file is compiled with
     them), then appended in row order: the result depends neither on the threads nor on the
     blocks. Without reflected waves one block holds all rows */
  /* block bl holds this rank's rows own[bl hb .. (bl + 1) hb - 1] and, to cover every row, the
     other ranks' rows up to the next block */
  if(!hp)
    hb = nown > 0 ? nown : 1;
  nbl = (nown + hb - 1)/hb;
  if(nbl < 1)
    nbl = 1;
  nch = 0;
  tcs = (struct fd_ctab *)calloc((size_t)nbl*64, sizeof(struct fd_ctab));
  tcn = (struct fd_ctab *)calloc((size_t)nbl*64, sizeof(struct fd_ctab));
  Lch = (int *)calloc((size_t)nbl*64, sizeof(int));
  ch0 = (int *)calloc((size_t)nbl*64 + 1, sizeof(int));
  for(bl = 0; bl < nbl; bl++){
    k0 = bl*hb;
    k1 = (bl + 1)*hb < nown ? (bl + 1)*hb : nown;
    b0 = (bl == 0 || k0 >= nown) ? (bl == 0 ? 0 : nr) : own[k0];
    b1 = (k1 < nown) ? own[k1] : nr;
    /* this rank's rows of the block get their reflected series */
    nmine = k1 > k0 ? k1 - k0 : 0;
    if(hp && nmine > 0 && hp_reflected(src, rcv, own + k0, nmine, alpha, beta, rho, dt, ntr, hos, hon, hks, hkn)){
      if(errmsg)
        sprintf(errmsg, "half-plane reflected tables failed");
      for(ch = 0; ch < nch; ch++){
        ct_free(&tcs[ch]);
        ct_free(&tcn[ch]);
      }
      free(tcs);
      free(tcn);
      free(Lch);
      free(ch0);
      free(own);
      free(pos);
      free(hos);
      free(hon);
      free(hks);
      free(hkn);
      fd_pair_free(p);
      return NULL;
    }
    ncb = (b1 - b0) < 64 ? (b1 - b0) : 64;
    if(ncb < 1)
      ncb = 1;
#pragma omp parallel for schedule(dynamic, 1) private(i0c, i1c, ic, jc, hiL, hiR, e, el, env, envr, cenv, tl, W, Wn)
    for(ch = nch; ch < nch + ncb; ch++){
      i0c = b0 + (int)(((long)(b1 - b0)*(ch - nch))/ncb);
      i1c = b0 + (int)(((long)(b1 - b0)*(ch - nch + 1))/ncb);
      ch0[ch] = i0c;
      ct_init(&tcs[ch], (size_t)(i1c - i0c)*ns);
      ct_init(&tcn[ch], (size_t)(i1c - i0c)*ns);
      W = (double *)malloc(sizeof(double)*(lmax + 1));
      Wn = (double *)malloc(sizeof(double)*(lmax + 1));
      Lch[ch] = 1;
      for(ic = i0c; ic < i1c; ic++)
        for(jc = 0; jc < ns; jc++){
          e = (size_t)ic*ns + jc;
          el = (size_t)(ic - i0c)*ns + jc;
          if(!FD_MINE(ic)){
            /* another rank's receiver row (MPI): empty here, the static values are gathered */
            p->Kd_s[e] = 0.0;
            p->Kd_n[e] = 0.0;
            ct_entry(&tcs[ch], el, W, 0, 0.0, 0.0);
            ct_entry(&tcn[ch], el, Wn, 0, 0.0, 0.0);
            continue;
          }
          /* the reflected part judged against its own envelope (hp_last), the direct part computed
             at least as far, and the entry compressed to the smaller of the two envelopes */
          hiR = -1;
          envr = 0.0;
          if(hp){
            envr = hp_env(src, rcv, ic, jc, mu, nu, dt);
            hiR = hp_last(hos, hon, hks, hkn, (size_t)(pos[ic] - k0)*ns + jc, ntr, lmax, dt, tol*envr);
            /* -fd_hp_keep: every lag of the reflected window, whatever the tolerance. A window cut
               earlier has its tail added to one lag while the fault still slips (tail_lump), which made
               ruptures of dipping faults up to 7 percent too large at -fd_tol 1e-3 (fd_plan.md, 2026-12-21) */
            if(fd_opt.hp_keep)
              hiR = (ntr - 1 < lmax) ? ntr - 2 : lmax - 1;
          }
          poly_entry(src, rcv, ic, jc, mode, dt, et, alpha, beta, rho, mu, nu, tol, lmax, full, fd_opt.tail, hiR + 1, W, Wn, &p->Kd_s[e], &p->Kd_n[e], &env, tl);
          cenv = env;
          if(hp){
            hp_add(hos, hon, hks, hkn, (size_t)(pos[ic] - k0)*ns + jc, ntr, lmax, dt, W, Wn, &p->Kd_s[e], &p->Kd_n[e]);
            if(envr < cenv)
              cenv = envr;
          }
          /* the window criterion of the pair builders, per entry */
          for(hiL = lmax - 1; hiL >= 0; hiL--)
            if(fabs(W[hiL]) > tol*env || fabs(Wn[hiL]) > tol*env)
              break;
          if(hiR > hiL)
            hiL = hiR;
          if(hiL < 0)
            hiL = 0;                               /* lag 1 always (as the pair windows of at least one lag) */
          if(hiL > lmax - 2)
            hiL = lmax - 2;                        /* the window is capped at lmax - 1 lags (as the full-window builder) */
          if(hiL + 1 > Lch[ch])
            Lch[ch] = hiL + 1;
          if(fd_opt.tail)
            tail_lump(W, Wn, hiL, lmax, tl);
          ct_entry(&tcs[ch], el, W, hiL + 1, ctol*cenv, p->Kd_s[e]*dt);
          ct_entry(&tcn[ch], el, Wn, hiL + 1, ctol*cenv, p->Kd_n[e]*dt);
        }
      free(W);
      free(Wn);
    }
    nch += ncb;
  }
  ct_init(&p->cs, np);
  ct_init(&p->cn, np);
  L = 1;
  for(ch = 0; ch < nch; ch++){
    ct_append(&p->cs, &tcs[ch], (size_t)ch0[ch]*ns);
    ct_append(&p->cn, &tcn[ch], (size_t)ch0[ch]*ns);
    ct_free(&tcs[ch]);
    ct_free(&tcn[ch]);
    if(Lch[ch] > L)
      L = Lch[ch];
  }
  free(tcs);
  free(tcn);
  free(Lch);
  free(ch0);
  free(own);
  free(pos);
  free(hos);
  free(hon);
  free(hks);
  free(hkn);
  fd_ctab_rows(&p->cs, nr, ns);
  fd_ctab_rows(&p->cn, nr, ns);
  p->L = L;
  return p;
}

/* dense pair (fd_plan.md N1): the same columns as fd_pair_build for every (receiver, source)
   element pair, receiver centre in the source element's frame */
struct fd_pair *fd_pair_build_dense(const struct fd_segment *src, const struct fd_segment *rcv, int mode,
    double dt, double et, double alpha, double beta, double rho,
    double tol, int lmax, int cap_ok, int M, char *errmsg)
{
  struct fd_pair *p;
  int ns = src->n, nr = rcv->n, i, j, l, lsw, L;
  size_t np = (size_t)ns*nr, e;
  double mu = rho*beta*beta, nu = (alpha*alpha - 2.0*beta*beta)/(2.0*(alpha*alpha - beta*beta));
  double rfar, gamma_switch = 10.0, s0[3], s1[3], d[3], st[3], ts, tn, a2[2], b2[2], ns_src[2], nr_g[2], dmax = 0.0;
  double *Ws, *Wn, *xr, *yr;
  const double *ss = src->s, *sr = rcv->s;
  double Xr[2];
  double Xs[2];
  double dd[2];
  double x;
  double y;
  double rr;
  double env;
  if(errmsg)
    errmsg[0] = 0;
  xr = (double *)malloc(sizeof(double)*np);
  yr = (double *)malloc(sizeof(double)*np);
  for(i = 0; i < nr; i++)
    for(j = 0; j < ns; j++){
      Xr[0] = rcv->X0[0] + i*rcv->dx*sr[0];
      Xr[1] = rcv->X0[1] + i*rcv->dx*sr[1];
      Xs[0] = src->X0[0] + j*src->dx*ss[0];
      Xs[1] = src->X0[1] + j*src->dx*ss[1];
      dd[0] = Xr[0] - Xs[0];
      dd[1] = Xr[1] - Xs[1];
      e = (size_t)i*ns + j;
      xr[e] = dd[0]*ss[0] + dd[1]*ss[1];
      yr[e] = -dd[0]*ss[1] + dd[1]*ss[0];
      if(hypot(xr[e], yr[e]) > dmax)
        dmax = hypot(xr[e], yr[e]);
    }
  if(lmax <= 0)
    lmax = (int)ceil((dmax + src->dx)/beta/dt*(1.0 + 2.0/sqrt(tol))) + 2;
  p = (struct fd_pair *)calloc(1, sizeof(*p));
  p->src = src;
  p->rcv = rcv;
  p->mode = mode;
  p->dt = dt;
  p->et = et;
  p->dense = 1;
  p->has_normal = (mode == FD_MODE_INPLANE);     /* (surface receivers do not need it; kept for uniformity) */
  p->Kd_s = (double *)malloc(sizeof(double)*np);
  p->Kd_n = (double *)calloc(np, sizeof(double));
  Ws = (double *)calloc(np*lmax, sizeof(double));
  Wn = (double *)calloc(np*lmax, sizeof(double));
  nr_g[0] = -sr[1];
  nr_g[1] = sr[0];
  ns_src[0] = nr_g[0]*ss[0] + nr_g[1]*ss[1];
  ns_src[1] = nr_g[0]*(-ss[1]) + nr_g[1]*ss[0];
  for(e = 0; e < np; e++){
    x = xr[e];
    y = yr[e];
    if(mode == FD_MODE_INPLANE){
      fd_static_inplane(x, y, src->a, mu, nu, st);
      fd_project(st[0], st[1], st[2], ss, sr, &p->Kd_s[e], &p->Kd_n[e]);
      rfar = fmax(hypot(x + src->a, y), hypot(x - src->a, y));
      lsw = (int)ceil(gamma_switch*rfar/beta/dt - et) + 2;
      if(lsw > lmax)
        lsw = lmax;
      fd_seg_ramp_inplane(x, y, 0.0, src->a, alpha, beta, rho, s0);
      for(l = 0; l < lsw; l++){
        fd_seg_ramp_inplane(x, y, (et + l)*dt, src->a, alpha, beta, rho, s1);
        d[0] = s1[0] - s0[0];
        d[1] = s1[1] - s0[1];
        d[2] = s1[2] - s0[2];
        fd_project(d[0], d[1], d[2], ss, sr, &ts, &tn);
        Ws[e*lmax + l] = ts - p->Kd_s[e]*dt;
        Wn[e*lmax + l] = tn - p->Kd_n[e]*dt;
        memcpy(s0, s1, sizeof(s0));
      }
      for(l = lsw; l <= lmax; l++){
        fd_series_inplane(x, y, (l - 2 + et)*dt, dt, src->a, alpha, beta, rho, d);
        fd_project(d[0], d[1], d[2], ss, sr, &ts, &tn);
        Ws[e*lmax + (l - 1)] = ts;
        Wn[e*lmax + (l - 1)] = tn;
      }
    }else{
      fd_static_antiplane(x, y, src->a, mu, a2);
      p->Kd_s[e] = ns_src[0]*a2[0] + ns_src[1]*a2[1];
      fd_seg_ramp_antiplane(x, y, 0.0, src->a, beta, rho, a2);
      for(l = 0; l < lmax; l++){
        fd_seg_ramp_antiplane(x, y, (et + l)*dt, src->a, beta, rho, b2);
        Ws[e*lmax + l] = ns_src[0]*(b2[0] - a2[0]) + ns_src[1]*(b2[1] - a2[1]) - p->Kd_s[e]*dt;
        a2[0] = b2[0];
        a2[1] = b2[1];
      }
    }
  }
  L = 0;
  for(e = 0; e < np; e++){
    rr = fmax(hypot(xr[e], yr[e]), src->a);
    env = mu*src->dx*src->dx/(2.0*M_PI*(mode == FD_MODE_INPLANE ? (1.0 - nu) : 1.0)*rr*rr)*dt;
    for(l = lmax - 1; l >= 0; l--)
      if(fabs(Ws[e*lmax + l]) > tol*env || fabs(Wn[e*lmax + l]) > tol*env)
        break;
    if(l + 1 > L)
      L = l + 1;
  }
  if(L < 1)
    L = 1;
  if(L >= lmax){
    if(!cap_ok){
      if(errmsg)
        sprintf(errmsg, "window reached lmax = %d; increase lmax", lmax);
      free(Ws);
      free(Wn);
      free(xr);
      free(yr);
      fd_pair_free(p);
      return NULL;
    }
    L = lmax - 1;
  }
  p->L = L;
  p->M = M;
  p->Wd_s = (double *)malloc(sizeof(double)*(size_t)L*np);
  p->Wd_n = p->has_normal ? (double *)malloc(sizeof(double)*(size_t)L*np) : NULL;
  for(l = 0; l < L; l++)
    for(e = 0; e < np; e++){
      p->Wd_s[(size_t)l*np + e] = Ws[e*lmax + l];
      if(p->Wd_n)
        p->Wd_n[(size_t)l*np + e] = Wn[e*lmax + l];
    }
  free(Ws);
  free(Wn);
  if(fd_opt.ctol > 0.0)
    ct_compress_pair(p, xr, yr, mu, nu);
  free(xr);
  free(yr);
  return p;
}

/* free a pair and its tables (Toeplitz, dense and compressed) */
void fd_pair_free(struct fd_pair *p)
{
  if(!p)
    return;
  free(p->m);
  free(p->ks_row);
  free(p->kn_row);
  free(p->Ws_hat);
  free(p->Wn_hat);
  free(p->Wd_s);
  free(p->Wd_n);
  free(p->Kd_s);
  free(p->Kd_n);
  if(p->compressed){
    ct_free(&p->cs);
    ct_free(&p->cn);
  }
  if(!p->dense){
    fd_fft_plan_destroy(p->pf);
    fd_fft_plan_destroy(p->pb);
  }
  free(p);
}

/* the Toeplitz offset of receiver i and source j */
static int row_index(const struct fd_pair *p, int i, int j)
{
  return (i - j) + (p->src->n - 1);
}

/* the static operator of a pair as a dense nr x ns matrix (shear, and normal if Kn) */
void fd_pair_static_dense(const struct fd_pair *p, double *Ks, double *Kn)
{
  int i, j, ns = p->src->n, nr = p->rcv->n;
  if(p->dense){
    memcpy(Ks, p->Kd_s, sizeof(double)*(size_t)ns*nr);
    if(Kn)
      memcpy(Kn, p->Kd_n, sizeof(double)*(size_t)ns*nr);
    return;
  }
  for(i = 0; i < nr; i++)
    for(j = 0; j < ns; j++){
      Ks[i * ns + j] = p->ks_row[row_index(p, i, j)];
      if(Kn)
        Kn[i * ns + j] = p->kn_row[row_index(p, i, j)];
    }
}

/* the lag-l1 increments W_l1 of a pair as dense nr x ns matrices (used for the first-lag and
   NL operators of fd_march.c) */
void fd_pair_W_dense(const struct fd_pair *p, int l1, double *Ws, double *Wn)
{
  int i, j, k, ns = p->src->n, nr = p->rcv->n, m, idx;
  size_t np;
  size_t e;
  if(p->dense && p->compressed){
    np = (size_t)ns*nr;
    for(e = 0; e < np; e++){
      Ws[e] = fd_ctab_value(&p->cs, e, l1);
      if(Wn)
        Wn[e] = p->has_normal ? fd_ctab_value(&p->cn, e, l1) : 0.0;
    }
    return;
  }
  if(p->dense){
    np = (size_t)ns*nr;
    memcpy(Ws, p->Wd_s + (size_t)(l1 - 1)*np, sizeof(double)*np);
    if(Wn){
      if(p->Wd_n)
        memcpy(Wn, p->Wd_n + (size_t)(l1 - 1)*np, sizeof(double)*np);
      else
        memset(Wn, 0, sizeof(double)*np);
    }
    return;
  }
  double _Complex *c = (double _Complex *)malloc(sizeof(double _Complex) * p->M);
  double _Complex *cn = p->has_normal ? (double _Complex *)malloc(sizeof(double _Complex) * p->M) : NULL;
  fd_fft_exec(p->pb, p->Ws_hat + (size_t)(l1 - 1) * p->M, c);
  if(cn)
    fd_fft_exec(p->pb, p->Wn_hat + (size_t)(l1 - 1) * p->M, cn);
  for(k = 0; k < p->M; k++){
    c[k] /= p->M;
    if(cn)
      cn[k] /= p->M;
  }
  for(i = 0; i < nr; i++)
    for(j = 0; j < ns; j++){
      m = i - j;
      idx = m >= 0 ? m : p->M + m;
      Ws[i * ns + j] = creal(c[idx]);
      if(Wn)
        Wn[i * ns + j] = cn ? creal(cn[idx]) : 0.0;
    }
  free(c);
  free(cn);
}

/* ---------------- compressed dense tables (fd_plan.md D2) ----------------
   The dense lag tables of non-parallel pairs hold, per (receiver, source) element pair, the
   increments W of all lags of the window. Between and after the wavefront arrivals they are
   smooth in the lag (a constant before the P arrival, smooth between P and S, the slowly
   decaying 2-D tail after S), so runs of lags are replaced by least-squares quadratics, each
   verified at every lag against the full increments to ctol times the entry's envelope (the
   normalisation of the window criterion), and the history of a run uses prefix moments of the
   source's history ring, so its cost does not depend on the run's length. */

void fd_tables_set_halfplane(int on)
{
  g_hp = on;
}

/* the receiver rows this MPI rank builds in the next dense pairs (fd_tables.h; nrank 0: all) */
void fd_tables_set_rows(int off, int rank, int nrank)
{
  g_off = off;
  g_rank = rank;
  g_nrank = nrank;
}


static int g_cexp = 1;                          /* lags 1..g_cexp stay explicit (FD_CT_EXPLICIT) */

/* compression tolerance of the dense lag tables (relative to the static envelope; 0: none) */
void fd_tables_set_compress(double ctol)
{
  fd_opt.ctol = ctol;
  if(fd_opt.ct_explicit >= 0)
    g_cexp = fd_opt.ct_explicit;
}

/* lags 1..nexp of every entry stay explicit (FD_CT_EXPLICIT overrides) */
void fd_tables_set_compress_explicit(int nexp)
{
  g_cexp = (fd_opt.ct_explicit >= 0) ? fd_opt.ct_explicit : nexp;
}

/* the current compression tolerance */
double fd_tables_get_compress(void)
{
  return fd_opt.ctol;
}

/* least-squares quadratic through w[a..b] (index l is lag l + 1) in a local basis, converted to
   1, y, y^2 with y = (l + 1)/FD_CT_LNORM; 0 if a point misses by more than tol */
static int ct_fit(const double *w, int a, int b, double tol, double *cf)
{
  double lm, h, t, A[3][4], f, piv, al, be, y, r;
  double e[3];
  int l, i, j, k, ip;
  lm = 0.5*(a + b);
  h = 0.5*(b - a);
  for(i = 0; i < 3; i++)
    for(j = 0; j < 4; j++)
      A[i][j] = 0.0;
  for(l = a; l <= b; l++){
    t = (l - lm)/h;
    A[0][0] += 1.0;
    A[0][1] += t;
    A[0][2] += t*t;
    A[1][2] += t*t*t;
    A[2][2] += t*t*t*t;
    A[0][3] += w[l];
    A[1][3] += t*w[l];
    A[2][3] += t*t*w[l];
  }
  A[1][0] = A[0][1];
  A[1][1] = A[0][2];
  A[2][0] = A[0][2];
  A[2][1] = A[1][2];
  for(k = 0; k < 3; k++){
    ip = k;
    for(i = k + 1; i < 3; i++)
      if(fabs(A[i][k]) > fabs(A[ip][k]))
        ip = i;
    for(j = 0; j < 4; j++){
      f = A[k][j];
      A[k][j] = A[ip][j];
      A[ip][j] = f;
    }
    piv = A[k][k];
    if(piv == 0.0)
      return 0;
    for(i = k + 1; i < 3; i++){
      f = A[i][k]/piv;
      for(j = k; j < 4; j++)
        A[i][j] -= f*A[k][j];
    }
  }
  for(k = 2; k >= 0; k--){
    f = A[k][3];
    for(j = k + 1; j < 3; j++)
      f -= A[k][j]*e[j];
    e[k] = f/A[k][k];
  }
  al = FD_CT_LNORM/h;
  be = -(lm + 1.0)/h;
  cf[0] = e[0] + e[1]*be + e[2]*be*be;
  cf[1] = e[1]*al + 2.0*e[2]*al*be;
  cf[2] = e[2]*al*al;
  for(l = a; l <= b; l++){
    y = (l + 1)/FD_CT_LNORM;
    r = cf[0] + cf[1]*y + cf[2]*y*y - w[l];
    if(fabs(r) > tol)
      return 0;
  }
  return 1;
}

#define FD_CT_MINRUN 6
/* an empty compressed table of ne entries (explicit values W and quadratic runs grow by doubling) */
static void ct_init(struct fd_ctab *c, size_t ne)
{
  memset(c, 0, sizeof(*c));
  c->ne = ne;
  c->hi = (int *)calloc(ne + 1, sizeof(int));
  c->nm = (unsigned short *)calloc(ne + 1, sizeof(unsigned short));
  c->woff = (size_t *)calloc(ne + 1, sizeof(size_t));
  c->moff = (size_t *)calloc(ne + 1, sizeof(size_t));
  c->kb = (double *)calloc(ne + 1, sizeof(double));
  c->nwcap = 16*ne + 16;
  c->W = (fd_ctab_real *)malloc(sizeof(fd_ctab_real)*c->nwcap);
  c->nruncap = 2*ne + 16;
  c->run = (struct fd_crun *)malloc(sizeof(struct fd_crun)*c->nruncap);
}
/* free a compressed table */
static void ct_free(struct fd_ctab *c)
{
  free(c->hi);
  free(c->nm);
  free(c->woff);
  free(c->moff);
  free(c->kb);
  free(c->rowon);
  free(c->W);
  free(c->run);
  memset(c, 0, sizeof(*c));
}
/* append one explicit lag value */
static void ct_push_w(struct fd_ctab *c, double v)
{
  if(c->nw >= c->nwcap){
    c->nwcap *= 2;
    c->W = (fd_ctab_real *)realloc(c->W, sizeof(fd_ctab_real)*c->nwcap);
  }
  c->W[c->nw] = (fd_ctab_real)v;
  c->nw++;
}
/* append one quadratic run over the lags a..b with coefficients cf (1, y, y^2) */
static void ct_push_run(struct fd_ctab *c, int a, int b, const double *cf)
{
  if(c->nrun >= c->nruncap){
    c->nruncap *= 2;
    c->run = (struct fd_crun *)realloc(c->run, sizeof(struct fd_crun)*c->nruncap);
  }
  c->run[c->nrun].a = a;
  c->run[c->nrun].b = b;
  c->run[c->nrun].c[0] = cf[0];
  c->run[c->nrun].c[1] = cf[1];
  c->run[c->nrun].c[2] = cf[2];
  c->nrun++;
}
/* the longest run from index a (at most to hi) on one quadratic: doubling, then bisection;
   returns its last index, or a - 1 if not even FD_CT_MINRUN lags fit */
static int ct_longest(const double *w, int a, int hi, double tol, double *cf)
{
  int ok, bad, mid, len;
  double ct[3];
  if(a + FD_CT_MINRUN - 1 > hi || !ct_fit(w, a, a + FD_CT_MINRUN - 1, tol, cf))
    return a - 1;
  ok = a + FD_CT_MINRUN - 1;
  len = FD_CT_MINRUN;
  bad = -1;
  while(bad < 0){
    len *= 2;
    mid = a + len - 1;
    if(mid > hi)
      mid = hi;
    if(mid == ok)
      break;
    if(ct_fit(w, a, mid, tol, ct)){
      ok = mid;
      memcpy(cf, ct, sizeof(ct));
      if(mid == hi)
        break;
    }else
      bad = mid;
  }
  while(bad > ok + 1){
    mid = (ok + bad)/2;
    if(ct_fit(w, a, mid, tol, ct)){
      ok = mid;
      memcpy(cf, ct, sizeof(ct));
    }else
      bad = mid;
  }
  return ok;
}
/* entry e from the full window w[0..L-1] (index l is lag l + 1); tol: absolute tolerance */
/* compress entry e (lags 1..L in w[0..L-1]): explicit values (stored as w + base, base = K dt) and
   quadratic runs where they fit within tol */
static void ct_entry(struct fd_ctab *c, size_t e, const double *w, int L, double tol, double base)
{
  int hi, pos, b, n;
  double cf[3];
  hi = L - 1;
  while(hi >= 0 && fabs(w[hi]) <= tol)
    hi--;
  c->hi[e] = hi + 1;
  c->kb[e] = base;
  c->woff[e] = c->nw;
  c->moff[e] = c->nrun;
  c->nm[e] = 0;
  if(hi < 0)
    return;
  c->nlag_win += (size_t)(hi + 1);
  for(pos = 0; pos < g_cexp && pos <= hi; pos++)  /* the first lags stay explicit */
    ct_push_w(c, w[pos] + base);
  if(pos < 1)
    pos = 1;
  n = 0;
  while(pos <= hi){
    b = (n < 65535) ? ct_longest(w, pos, hi, tol, cf) : pos - 1;
    if(b >= pos){
      ct_push_run(c, pos + 1, b + 1, cf);
      n++;
      pos = b + 1;
    }else{
      ct_push_w(c, w[pos] + base);
      pos++;
    }
  }
  c->nm[e] = (unsigned short)n;
}

/* the increment of entry e at lag l (fd_tables.h): explicit value or the run's quadratic */
double fd_ctab_value(const struct fd_ctab *c, size_t e, int l)
{
  int k, pos, u;
  const struct fd_crun *r;
  double y;
  if(l < 1 || l > c->hi[e])
    return 0.0;
  r = c->run + c->moff[e];
  u = 0;
  pos = 1;
  for(k = 0; k < c->nm[e]; k++){
    if(l < r[k].a)
      return (double)c->W[c->woff[e] + u + (l - pos)] - c->kb[e];
    u += r[k].a - pos;
    if(l <= r[k].b){
      y = l/FD_CT_LNORM;
      return r[k].c[0] + r[k].c[1]*y + r[k].c[2]*y*y;
    }
    pos = r[k].b + 1;
  }
  return (double)c->W[c->woff[e] + u + (l - pos)] - c->kb[e];
}

/* compress a dense pair built with full windows (Wd_s, Wd_n: L x np, lag-major) */
static void ct_compress_pair(struct fd_pair *p, const double *xr, const double *yr, double mu, double nu)
{
  size_t np, e;
  int l, c, L;
  double *w, rr, env;
  const double *Wsrc;
  struct fd_ctab *ct;
  np = (size_t)p->src->n*p->rcv->n;
  L = p->L;
  w = (double *)malloc(sizeof(double)*(L + 1));
  for(c = 0; c < (p->Wd_n ? 2 : 1); c++){
    ct = c ? &p->cn : &p->cs;
    Wsrc = c ? p->Wd_n : p->Wd_s;
    ct_init(ct, np);
    for(e = 0; e < np; e++){
      rr = fmax(hypot(xr[e], yr[e]), p->src->a);
      env = mu*p->src->dx*p->src->dx/(2.0*M_PI*(p->mode == FD_MODE_INPLANE ? (1.0 - nu) : 1.0)*rr*rr)*p->dt;
      for(l = 0; l < L; l++)
        w[l] = Wsrc[(size_t)l*np + e];
      ct_entry(ct, e, w, L, fd_opt.ctol*env, (c ? p->Kd_n[e] : p->Kd_s[e])*p->dt);
    }
  }
  free(w);
  free(p->Wd_s);
  free(p->Wd_n);
  p->Wd_s = NULL;
  p->Wd_n = NULL;
  p->compressed = 1;
  fd_ctab_rows(&p->cs, p->rcv->n, p->src->n);
  fd_ctab_rows(&p->cn, p->rcv->n, p->src->n);
}

/* bytes of a dense pair's lag data, and in win those of the uncompressed windows (setup report) */
double fd_pair_dense_bytes(const struct fd_pair *p, double *win)
{
  double b;
  size_t np;
  int c;
  const struct fd_ctab *ct;
  np = (size_t)p->src->n*p->rcv->n;
  if(win)
    *win = 8.0*(double)p->L*np*(p->has_normal ? 2 : 1);
  if(!p->compressed)
    return 8.0*(double)p->L*np*(p->has_normal ? 2 : 1);
  b = 0.0;
  for(c = 0; c < (p->has_normal ? 2 : 1); c++){
    ct = c ? &p->cn : &p->cs;
    b += (double)sizeof(fd_ctab_real)*ct->nw + (double)sizeof(struct fd_crun)*ct->nrun + (double)ct->ne*(sizeof(int) + sizeof(unsigned short) + 2.0*sizeof(size_t) + sizeof(double));
  }
  return b;
}

/* prefix moments of a source's slip-rate history (fd_tables.h): a quadratic run of a compressed
   entry contributes c0 S0 + c1 S1 + c2 S2 over its lags, the S_k being differences of these
   prefix sums, so a run costs three products however long it is */
void fd_ctab_prefix(const double *ring, int Lbuf, long pos0, int lag0, int lav, int L, int n, double *P, const double **vl)
{
  int l, j, j0, j1, nb, ib;
  double y, y2;
  double *P0, *P1, *P2;
  const double *v;
  if(lav > L)
    lav = L;
  for(l = 0; l <= L; l++)
    vl[l] = (l >= lag0 && l <= lav) ? ring + (size_t)((pos0 - l) % Lbuf)*n : NULL;
  P0 = P;
  P1 = P + (size_t)(L + 1)*n;
  P2 = P + (size_t)2*(L + 1)*n;
  /* the three moments in one pass over the lags, the lags outermost so that the history slice of a
     lag and the moments' rows are read and written contiguously (2026-12-07: the moments were
     summed source by source along the lags, one ring slice per lag and per moment; 351 of 1419 s
     of history per rank for PD13 at 250 m on 16 MPI ranks; one core, 900 sources x 1500 lags:
     0.0417 -> 0.0033 s). Each source's sums still add the lags in the same order, so the values
     are the same. Sources in blocks of 256 over the OpenMP threads */
  nb = (n + 255)/256;
#pragma omp parallel for private(l, j, j0, j1, y, y2, v) schedule(static) if((size_t)n*L > 20000)
  for(ib = 0; ib < nb; ib++){
    j0 = ib*256;
    j1 = j0 + 256 < n ? j0 + 256 : n;
    for(j = j0; j < j1; j++){
      P0[j] = 0.0;
      P1[j] = 0.0;
      P2[j] = 0.0;
    }
    for(l = 1; l <= L; l++){
      v = vl[l];
      if(v){
        y = l/FD_CT_LNORM;
        y2 = y*y;
        for(j = j0; j < j1; j++){
          P0[(size_t)l*n + j] = P0[(size_t)(l - 1)*n + j] + 1.0*v[j];
          P1[(size_t)l*n + j] = P1[(size_t)(l - 1)*n + j] + y*v[j];
          P2[(size_t)l*n + j] = P2[(size_t)(l - 1)*n + j] + y2*v[j];
        }
      }else{
        for(j = j0; j < j1; j++){
          P0[(size_t)l*n + j] = P0[(size_t)(l - 1)*n + j];
          P1[(size_t)l*n + j] = P1[(size_t)(l - 1)*n + j];
          P2[(size_t)l*n + j] = P2[(size_t)(l - 1)*n + j];
        }
      }
    }
  }
}

/* the history of one entry e (receiver row i, source j) of a compressed table, explicit lags and
   runs within lag0 .. lav, added term by term to *acc (the row's running sum, so that the sums are
   those of a row-by-row loop) */
static void ctab_entry(const struct fd_ctab *c, size_t e, int j, int ns, const double *P0, const double *P1,
    const double *P2, const double *const *vl, int lag0, int lav, double *acc)
{
  int k, l, pos, hi, u, ma, mb, l0, l1;
  double a, b, bs;
  const fd_ctab_real *w;
  const struct fd_crun *r;
  a = *acc;
  hi = c->hi[e];
  if(hi < 1)
    return;
  w = c->W + c->woff[e];
  bs = c->kb[e];                                 /* the stored values are W + bs */
  r = c->run + c->moff[e];
  u = 0;                                         /* w[u] is the explicit value of lag pos */
  pos = 1;
  for(k = 0; k < c->nm[e]; k++){
    ma = r[k].a;
    mb = r[k].b;
    /* explicit lags pos .. ma - 1, those within lag0 .. lav (no test in the loop) */
    l0 = pos > lag0 ? pos : lag0;
    l1 = ma - 1 < lav ? ma - 1 : lav;
    for(l = l0; l <= l1; l++)
      a += ((double)w[u + l - pos] - bs)*vl[l][j];
    u += ma - pos;
    if(ma <= lav && mb >= lag0){
      b = r[k].c[0]*(P0[(size_t)mb*ns + j] - P0[(size_t)(ma - 1)*ns + j]);
      b += r[k].c[1]*(P1[(size_t)mb*ns + j] - P1[(size_t)(ma - 1)*ns + j]);
      b += r[k].c[2]*(P2[(size_t)mb*ns + j] - P2[(size_t)(ma - 1)*ns + j]);
      a += b;
    }
    pos = mb + 1;
  }
  l0 = pos > lag0 ? pos : lag0;
  l1 = hi < lav ? hi : lav;
  for(l = l0; l <= l1; l++)
    a += ((double)w[u + l - pos] - bs)*vl[l][j];
  *acc = a;
}

void fd_ctab_rows(struct fd_ctab *c, int nr, int ns)
{
  int i, j;
  free(c->rowon);
  c->rowon = (unsigned char *)calloc(nr > 0 ? nr : 1, 1);
  for(i = 0; i < nr; i++)
    for(j = 0; j < ns; j++)
      if(c->hi[(size_t)i*ns + j] > 0){
        c->rowon[i] = 1;
        break;
      }
}

/* the history product of a compressed dense pair (fd_tables.h): explicit lags directly, runs
   through the prefix moments of fd_ctab_prefix; receiver rows on OpenMP threads, each row's sum
   the same as on one thread. (Rows in blocks with the sources outermost were tried on 2026-12-06:
   bit-identical, faster for long explicit windows on one core, but 18 percent slower in the history
   of PD13 at 250 m on 16 threads, 1292 against 1097 s; removed.) */
void fd_ctab_hist(const struct fd_ctab *c, int nr, int ns, const double *P, const double *const *vl, int lag0, int lav, int L, double *out)
{
  int i, j;
  size_t L1;
  double a;
  const double *P0, *P1, *P2;
  L1 = (size_t)L + 1;
  P0 = P;
  P1 = P + L1*ns;
  P2 = P + 2*L1*ns;
  if(lav > L)
    lav = L;
#pragma omp parallel for schedule(dynamic, 4) private(j, a) if((size_t)nr*ns > 4096)
  for(i = 0; i < nr; i++){
    if(c->rowon && !c->rowon[i])
      continue;                                    /* no lags in this row (MPI: another rank's) */
    a = 0.0;
    for(j = 0; j < ns; j++)
      ctab_entry(c, (size_t)i*ns + j, j, ns, P0, P1, P2, vl, lag0, lav, &a);
    out[i] += a;
  }
}
