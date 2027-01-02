/* 3-D fully dynamic extension, several planes of any orientation: dense tables between them, compressed in time, split over the ranks; see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- several planar faults of any orientation (fd_plan.md G1) ----------------
   Each plane p is an fd3d marcher on its own table (whole space), cells (i, j), i along e1
   (strike), j down the dip; centre O_p + (i + 1/2) dx e1 - (j + 1/2) dx e2, e2 up dip,
   e3 = e1 x e2. Slip of plane p: motion of its +e3 side relative to the -e3 side along
   d_p = e1 (comp 1) or e2 (comp 2); shear traction d_p . sigma . e3, normal traction (tension
   positive) e3 . sigma . e3. Cross interactions are dense tables W[l][i][j], built from
   fd3d_rect_ramp_tensor in the source cell's frame and rotated. The current step's cross term
   K1 = S(dt) is kept (intersecting faults): solved by a fixed point between the planes around
   the planes' own local solves. */
static void mat_rot(const double E[3][3], const double s6[6], double S[3][3])
{
  /* s6 in the frame with rows E (s11 s22 s33 s12 s13 s23) to global S = E^T s E */
  double s[3][3] = {{s6[0], s6[3], s6[4]}, {s6[3], s6[1], s6[5]}, {s6[4], s6[5], s6[2]}};
  int a, b, c, d;
  double v;
  for(a = 0; a < 3; a++)
    for(b = 0; b < 3; b++){
      v = 0.0;
      for(c = 0; c < 3; c++)
        for(d = 0; d < 3; d++)
          v += E[c][a]*s[c][d]*E[d][b];
      S[a][b] = v;
    }
}
/* global centre of cell (i, j) of a plane (origin O, in-plane axes E[0] along strike, E[1] up dip,
   rows counted down dip) */
static void plane_centre(const struct fd3d_mplane *g, int i, int j, double X[3])
{
  int k;
  for(k = 0; k < 3; k++)
    X[k] = g->O[k] + (i + 0.5)*g->dx*g->E[0][k] - (j + 0.5)*g->dx*g->E[1][k];
}
/* shear (along the receiver's slip) and normal traction on plane gp of the stress tensor s6
   (s11 s22 s33 s12 s13 s23) given in the frame of plane gq */
static void cross_project(const struct fd3d_mplane *gq, const struct fd3d_mplane *gp, const double s6[6], double *ts, double *tn)
{
  double S[3][3], d[3], n[3], Sn[3];
  int k, a;
  mat_rot(gq->E, s6, S);
  for(k = 0; k < 3; k++){
    d[k] = gp->E[gp->comp - 1][k];
    n[k] = gp->E[2][k];
  }
  for(a = 0; a < 3; a++)
    Sn[a] = S[a][0]*n[0] + S[a][1]*n[1] + S[a][2]*n[2];
  *ts = d[0]*Sn[0] + d[1]*Sn[1] + d[2]*Sn[2];
  *tn = n[0]*Sn[0] + n[1]*Sn[1] + n[2]*Sn[2];
}

/* traction (shear along the receiver's slip, normal) on receiver plane gp at X from a unit-rate
   ramp of the source cell (iq, jq) of plane gq, at time t */
static void cross_resp1(const struct fd3d_mplane *gq, int iq, int jq, const struct fd3d_mplane *gp, const double X[3],
    double t, double cL, double cT, double rho, int image, double *ts, double *tn)
{
  double Y[3], r[3], x[3], s6[6];
  int k, a;
  plane_centre(gq, iq, jq, Y);
  if(image)
    Y[2] = -Y[2];          /* free-surface image (vertical strike-slip planes): mirrored centre, same frame and slip, as fd3d's mirror */
  for(k = 0; k < 3; k++)
    r[k] = X[k] - Y[k];
  for(a = 0; a < 3; a++)
    x[a] = r[0]*gq->E[a][0] + r[1]*gq->E[a][1] + r[2]*gq->E[a][2];
  for(a = 0; a < 3; a++)
    if(fabs(x[a]) < 1e-9*gq->dx)
      x[a] = 0.0;   /* rotation round-off: in-plane receivers stay in-plane */
  if(t <= 0.0){
    *ts = *tn = 0.0;
    return;
  }
  fd3d_rect_ramp_tensor(x[0], x[1], x[2], t, 0.5*gq->dx, 0.5*gq->dx, cL, cT, rho, gq->comp, s6);
  cross_project(gq, gp, s6, ts, tn);
}
/* shear and normal traction at X on plane gp from unit slip rate on cell (iq, jq) of plane gq at
   time t (cross_resp1 in gq's frame; with its image for a half space) */
static void cross_resp(const struct fd3d_mplane *gq, int iq, int jq, const struct fd3d_mplane *gp, const double X[3],
    double t, double cL, double cT, double rho, double *ts, double *tn)
{
  double ts2;
  double tn2;
  cross_resp1(gq, iq, jq, gp, X, t, cL, cT, rho, 0, ts, tn);
  if(gq->mirror){
    cross_resp1(gq, iq, jq, gp, X, t, cL, cT, rho, 1, &ts2, &tn2);
    *ts += ts2;
    *tn += tn2;
  }
}

/* the tractions at X on plane gp from every cell of source plane gq (nxq x nzq cells, cell
   index iq nzq + jq) at time t, added into ts[] and tn[] (zeroed first): cross_resp for all cells
   at once. Neighbouring cells share corners, so the quadrant tensors of rect_tensor0 are evaluated
   once per point of the (nxq + 1) x (nzq + 1) corner lattice and combined per cell, four times
   fewer evaluations (the cross tables were almost all of the set-up of several planes). In the
   frame of gq the receiver relative to cell (iq, jq) is x = B - (iq + 1/2) dx u0 + (jq + 1/2) dx u1,
   B = E (X - O), u0 = E e1, u1 = E e2 (for the image: X - M O, M e1, M e2, M = diag(1, 1, -1));
   the corners form a lattice when u0 = (s0, 0, 0) and u1 = (0, s1, 0), s = +-1 (always for the
   plane itself, for the image of a vertical plane), with corner coordinates B1 - s0 P dx and
   B2 + s1 Q dx. Cells with a corner coordinate within 1e-9 a of zero (the receiver on the extension
   of a cell edge, where fd3d_rect_ramp_tensor averages two shifted evaluations), and an image
   that is not a lattice, go through cross_resp1. work: 6 (nxq + 1)(nzq + 1) + 2 (nxq + nzq + 2)
   doubles. */
static void cross_resp_all(const struct fd3d_mplane *gq, int nxq, int nzq, const struct fd3d_mplane *gp, const double X[3],
    double t, double cL, double cT, double rho, double *ts, double *tn, double *work)
{
  double M[3] = {1.0, 1.0, -1.0};
  double R[3], B[3], u0[3], u1[3], x3, dx, a, e, mu, s6[6], q[6], r[6], sg, s0, s1, u, v, t1, t2;
  double *C, *eu, *ev;
  int img, nimg, k, P, Q, iq, jq, i1, i2, slow, lat;
  int ns, nq;
  ns = nxq*nzq;
  for(k = 0; k < ns; k++){
    ts[k] = 0.0;
    tn[k] = 0.0;
  }
  if(t <= 0.0)
    return;
  dx = gq->dx;
  a = 0.5*dx;
  e = 1e-9*a;
  mu = rho*cT*cT;
  nq = nzq + 1;
  C = work;
  eu = C + (size_t)6*(nxq + 1)*nq;
  ev = eu + nxq + 1;
  nimg = gq->mirror ? 2 : 1;
  for(img = 0; img < nimg; img++){
    for(k = 0; k < 3; k++)
      R[k] = X[k] - (img ? M[k] : 1.0)*gq->O[k];
    for(k = 0; k < 3; k++){
      B[k] = gq->E[k][0]*R[0] + gq->E[k][1]*R[1] + gq->E[k][2]*R[2];
      u0[k] = gq->E[k][0]*(img ? M[0] : 1.0)*gq->E[0][0] + gq->E[k][1]*(img ? M[1] : 1.0)*gq->E[0][1] + gq->E[k][2]*(img ? M[2] : 1.0)*gq->E[0][2];
      u1[k] = gq->E[k][0]*(img ? M[0] : 1.0)*gq->E[1][0] + gq->E[k][1]*(img ? M[1] : 1.0)*gq->E[1][1] + gq->E[k][2]*(img ? M[2] : 1.0)*gq->E[1][2];
    }
    lat = (fabs(fabs(u0[0]) - 1.0) < 1e-12) && (fabs(u0[1]) < 1e-12) && (fabs(u0[2]) < 1e-12)
       && (fabs(fabs(u1[1]) - 1.0) < 1e-12) && (fabs(u1[0]) < 1e-12) && (fabs(u1[2]) < 1e-12);
    if(!lat){
      for(iq = 0; iq < nxq; iq++)
        for(jq = 0; jq < nzq; jq++){
          cross_resp1(gq, iq, jq, gp, X, t, cL, cT, rho, img, &t1, &t2);
          ts[iq*nzq + jq] += t1;
          tn[iq*nzq + jq] += t2;
        }
      continue;
    }
    s0 = u0[0] > 0.0 ? 1.0 : -1.0;
    s1 = u1[1] > 0.0 ? 1.0 : -1.0;
    x3 = B[2];
    if(fabs(x3) < 1e-9*dx)
      x3 = 0.0;                          /* as cross_resp1: in-plane receivers stay in-plane */
    for(P = 0; P <= nxq; P++){
      u = B[0] - s0*P*dx;
      eu[P] = (fabs(u) < e) ? 1.0 : 0.0;
      for(Q = 0; Q <= nzq; Q++){
        v = B[1] + s1*Q*dx;
        if(P == 0)
          ev[Q] = (fabs(v) < e) ? 1.0 : 0.0;
        if(gq->comp == 3)
          fd3d_L3_all(u, v, x3, t, cL, cT, C + 6*((size_t)P*nq + Q));
        else if(gq->comp == 2){
          fd3d_L1_all(v, u, x3, t, cL, cT, r);
          q[0] = r[1];
          q[1] = r[0];
          q[2] = r[2];
          q[3] = r[3];
          q[4] = r[5];
          q[5] = r[4];
          memcpy(C + 6*((size_t)P*nq + Q), q, sizeof(q));
        }else
          fd3d_L1_all(u, v, x3, t, cL, cT, C + 6*((size_t)P*nq + Q));
      }
    }
    for(iq = 0; iq < nxq; iq++)
      for(jq = 0; jq < nzq; jq++){
        slow = 0;
        for(k = 0; k < 6; k++)
          s6[k] = 0.0;
        for(i1 = 0; i1 < 2; i1++)
          for(i2 = 0; i2 < 2; i2++){
            /* corner c1 = (i1 ? a : -a), c2 = (i2 ? a : -a) of rect_tensor0 */
            P = iq + (int)lround(0.5*(1.0 + s0*(i1 ? 1.0 : -1.0)));
            Q = jq + (int)lround(0.5*(1.0 - s1*(i2 ? 1.0 : -1.0)));
            if(eu[P] != 0.0 || ev[Q] != 0.0)
              slow = 1;
            sg = (i1 == i2) ? 1.0 : -1.0;
            for(k = 0; k < 6; k++)
              s6[k] += sg*C[6*((size_t)P*nq + Q) + k];
          }
        if(slow){
          cross_resp1(gq, iq, jq, gp, X, t, cL, cT, rho, img, &t1, &t2);
        }else{
          for(k = 0; k < 6; k++)
            s6[k] *= -mu/(2.0*cT);
          cross_project(gq, gp, s6, &t1, &t2);
        }
        ts[iq*nzq + jq] += t1;
        tn[iq*nzq + jq] += t2;
      }
  }
}

/* ---------------- MPI for the dense couplings (fd_plan.md H7) ----------------
   Every dense coupling keeps its lag tables only for the rank's own receiver rows; the static and
   first-lag blocks are complete on every rank. A receiver row is computed whole on its owner, in
   the order of the one-rank code, and the finished known parts are gathered, so the results do
   not depend on the number of ranks. */
/* first element of block r of n elements split into P nearly equal blocks (MPI rows) */
static int blk_lo(int n, int r, int P)
{
  return (int)(((long)n*r)/P);
}
/* owner of element i of n split in P blocks (as blk_lo) */
int fd3d_blk_owner(int n, int i, int P)
{
  int r;
  r = (int)(((long)i*P)/(n > 0 ? n : 1));
  while(r > 0 && i < blk_lo(n, r, P))
    r--;
  while(r < P - 1 && i >= blk_lo(n, r + 1, P))
    r++;
  return r;
}
/* rows in place: each rank's block (counts cnt, offsets dsp, in units of w doubles) to all */
void fd3d_dense_allgather(double *a, const int *cnt, const int *dsp, int w, int P, void *comm)
{
#ifdef FD3D_MPI
  int *c, *d, r;
  if(P <= 1)
    return;
  c = malloc(sizeof(int)*P);
  d = malloc(sizeof(int)*P);
  for(r = 0; r < P; r++){
    c[r] = cnt[r]*w;
    d[r] = dsp[r]*w;
  }
  MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, a, c, d, MPI_DOUBLE, *(MPI_Comm *)comm);
  free(c);
  free(d);
#else
  (void)a;
  (void)cnt;
  (void)dsp;
  (void)w;
  (void)P;
  (void)comm;
#endif
}
/* the full known part of plane p's receivers from the owners of its row blocks */
void fd3d_multi_gather(const struct fd3d_multi *m, int p, double *v)
{
  fd3d_dense_allgather(v, m->rcnt[p], m->rdsp[p], 1, m->mpi_size, COMM_PTR(m));
}
/* this rank's rows i0 .. i1 - 1 of plane p */
void fd3d_multi_rows(const struct fd3d_multi *m, int p, int *i0, int *i1)
{
  *i0 = m->rdsp[p][m->mpi_rank];
  *i1 = *i0 + m->rcnt[p][m->mpi_rank];
}

/* ---------------- domain partitioning of the dense lag tables (fd_plan.md gate 2, D1) ----------------
   For a square source the response to a slip ramp is a cubic in time between the P and the S
   wavefront strips and linear after the S strip (gate 2), so the lag increments (minus the
   static slope) are a quadratic in the lag between the strips and zero after them. Each entry
   keeps the lags of the two strips explicitly and the longest run of lags on one quadratic as
   three coefficients; its history term uses prefix moments of the source's history, so the
   cost per entry and step no longer grows with the span between the strips. Every middle is
   verified against the full increments to FD3D_DP_TOL (relative to the entry's largest
   increment, default 1e-10); -fd3d_dp 0 keeps all lags (the dense windows). */
static int g_dp = -1;
static double g_dp_tol = 1e-10;
/* partitioned dense tables on (-fd3d_dp, default 1) and their tolerance (-fd3d_dp_tol) */
static int dp_enabled(void)
{
  if(g_dp < 0){
    g_dp = fd_opt.fd3d_dp;
    g_dp_tol = fd_opt.fd3d_dp_tol;
  }
  return g_dp;
}

/* the runs of at least FD3D_DP_MINRUN lags (0-based, from lag 2 on) in lo..hi on one quadratic
   each (third differences below FD3D_DP_TOL), disjoint, each fitted and verified; returns how
   many were kept (at most nmax), in increasing order, in ma, mb (0-based), cf (3 per run) */
#define FD3D_DP_MINRUN 6
#define FD3D_DP_MAXMID 32
static int dp_middle(const double *w, int lo, int hi, double scale, int nmax, int *ma, int *mb, double *cf)
{
  int l, run0, a, n, ca, cb, last;
  double d3, tol3;
  tol3 = g_dp_tol*scale;
  run0 = -1;
  last = -1;                                     /* last lag of the previous kept run */
  n = 0;
  a = lo > 1 ? lo : 1;
  for(l = a + 3; l <= hi + 1; l++){              /* maximal runs; l = hi + 1 closes the last */
    if(l <= hi){
      d3 = w[l] - 3.0*w[l - 1] + 3.0*w[l - 2] - w[l - 3];
      if(fabs(d3) <= tol3){
        if(run0 < 0)
          run0 = l - 3;
        continue;
      }
    }
    if(run0 >= 0){                               /* run run0 .. l - 1 ends */
      ca = run0 > last ? run0 : last + 1;        /* neighbouring maximal runs share up to 2 lags */
      cb = l - 1;
      if(cb - ca + 1 >= FD3D_DP_MINRUN && n < nmax && fd_quad_fit(w, ca, cb, g_dp_tol*scale, FD3D_DP_LNORM, cf + 3*n)){
        ma[n] = ca;
        mb[n] = cb;
        last = cb;
        n++;
      }
      run0 = -1;
    }
  }
  return n;
}

/* a dense coupling between the active cells: rows ridx (full receiver indices), columns cidx;
   rown: owner rank of each stored row; this rank keeps its own rows only (fd_plan.md H7) */
void fd3d_dtab_alloc(struct fd3d_dtab *d, int nr, const int *ridx, int nc, const int *cidx, int L,
    const int *rown, int rank)
{
  size_t ne;
  int r;
  memset(d, 0, sizeof(struct fd3d_dtab));
  d->nr = nr;
  d->nc = nc;
  d->L = L;
  d->dp = dp_enabled();
  d->ridx = malloc(sizeof(int)*(nr > 0 ? nr : 1));
  d->cidx = malloc(sizeof(int)*(nc > 0 ? nc : 1));
  d->rown = malloc(sizeof(int)*(nr > 0 ? nr : 1));
  d->lrow = malloc(sizeof(int)*(nr > 0 ? nr : 1));
  memcpy(d->ridx, ridx, sizeof(int)*nr);
  memcpy(d->cidx, cidx, sizeof(int)*nc);
  d->nrl = 0;
  for(r = 0; r < nr; r++){
    d->rown[r] = rown[r];
    if(rown[r] == rank){
      d->lrow[r] = d->nrl;
      d->nrl++;
    }else
      d->lrow[r] = -1;
  }
  ne = (size_t)d->nrl*nc;
  d->Ks = calloc(ne > 0 ? ne : 1, sizeof(double));
  d->K1 = calloc(ne > 0 ? ne : 1, sizeof(double));
  d->lo = calloc(ne > 0 ? ne : 1, sizeof(int));
  d->hi = calloc(ne > 0 ? ne : 1, sizeof(int));
  d->nm = calloc(ne > 0 ? ne : 1, sizeof(unsigned char));
  d->moff = calloc(ne > 0 ? ne : 1, sizeof(size_t));
  d->woff = calloc(ne > 0 ? ne : 1, sizeof(size_t));
  d->nmdcap = 16;
  d->nmd = 0;
  d->mid = malloc(sizeof(struct fd3d_dpmid)*d->nmdcap);
  d->wk = malloc(sizeof(double)*(L > 0 ? L : 1));
  d->nwcap = ne*4 + 16;
  d->nw = 0;
  d->W = malloc(sizeof(double)*d->nwcap);
}
/* free a partitioned dense table */
void fd3d_dtab_free(struct fd3d_dtab *d)
{
  free(d->ridx);
  free(d->cidx);
  free(d->rown);
  free(d->lrow);
  free(d->Ks);
  free(d->K1);
  free(d->lo);
  free(d->hi);
  free(d->nm);
  free(d->moff);
  free(d->mid);
  free(d->wk);
  free(d->woff);
  free(d->W);
}
/* storage of the lag data of a table (bytes, this rank) */
double fd3d_dtab_bytes(const struct fd3d_dtab *d)
{
  double ne;
  ne = (double)d->nrl*d->nc;
  return 8.0*d->nw + (double)sizeof(struct fd3d_dpmid)*d->nmd + ne*(2.0*8.0 + 2.0*sizeof(int) + 2.0*sizeof(size_t) + 1.0) + 4.0*sizeof(int)*d->nr;
}

/* one entry (stored row, stored column) from the lag increments K (L values, K[0] the first
   lag) and the static slope ks, times fd3d_sgn: the increments minus ks dt between the first and the
   last nonzero one (with the partitioning, the ends below FD3D_DP_TOL of the largest value are
   dropped: after the S strip they are round-off of a vanishing difference), and up to two
   runs on quadratics (before the P strip, between the strips) as coefficients. Rows of other
   ranks are skipped. */
void fd3d_dtab_fill(struct fd3d_dtab *d, const struct fd3d_tab *t, int col, int row, const double *K, double ks, double fd3d_sgn)
{
  int l, lo, hi, L, n, k;
  int ma[FD3D_DP_MAXMID], mb[FD3D_DP_MAXMID];
  double cf[3*FD3D_DP_MAXMID];
  size_t e;
  double scale, thr;
  double *w;
  if(d->lrow[row] < 0)
    return;
  L = d->L;
  w = d->wk;
  e = (size_t)d->lrow[row]*d->nc + col;
  d->Ks[e] = fd3d_sgn*ks;
  d->K1[e] = fd3d_sgn*K[0];
  scale = 0.0;
  for(l = 0; l < L; l++){
    w[l] = fd3d_sgn*(K[l] - ks*t->dt);
    if(fabs(w[l]) > scale)
      scale = fabs(w[l]);
  }
  thr = d->dp ? g_dp_tol*scale : 0.0;
  lo = 0;
  hi = -1;
  for(l = 0; l < L; l++)
    if(w[l] != 0.0 && fabs(w[l]) > thr){
      if(hi < lo)
        lo = l;
      hi = l;
    }
  d->lo[e] = lo + 1;
  d->hi[e] = hi + 1;
  d->nm[e] = 0;
  d->moff[e] = d->nmd;
  if(hi < lo)
    return;
  d->nent++;
  d->nlag_win += (size_t)(hi - lo + 1);
  n = 0;
  if(d->dp)
    n = dp_middle(w, lo, hi, scale, FD3D_DP_MAXMID, ma, mb, cf);
  if(n == FD3D_DP_MAXMID)
    d->nmaxed++;
  if(n > 0){
    d->nmid++;
    if(d->nmd + n > d->nmdcap){
      while(d->nmd + n > d->nmdcap)
        d->nmdcap *= 2;
      d->mid = realloc(d->mid, sizeof(struct fd3d_dpmid)*d->nmdcap);
    }
    for(k = 0; k < n; k++){
      d->mid[d->nmd + k].a = ma[k] + 1;
      d->mid[d->nmd + k].b = mb[k] + 1;
      d->mid[d->nmd + k].c[0] = cf[3*k];
      d->mid[d->nmd + k].c[1] = cf[3*k + 1];
      d->mid[d->nmd + k].c[2] = cf[3*k + 2];
    }
    d->nmd += n;
    d->nm[e] = (unsigned char)n;
  }
  if(d->nw + (size_t)(hi - lo + 1) > d->nwcap){
    while(d->nw + (size_t)(hi - lo + 1) > d->nwcap)
      d->nwcap *= 2;
    d->W = realloc(d->W, sizeof(double)*d->nwcap);
  }
  d->woff[e] = d->nw;
  k = 0;
  for(l = lo; l <= hi; l++){                     /* the explicit lags, outside the runs */
    if(k < n && l > mb[k])
      k++;
    if(k < n && l >= ma[k] && l <= mb[k])
      continue;
    d->W[d->nw++] = w[l];
  }
}

/* y[ridx - rlo] += w M x[cidx] for M = Ks or K1, over this rank's stored rows whose full index
   is in [rlo, rhi) (rows in stored order, columns in increasing index, as the full dense
   product); the other ranks' rows are left unchanged (gathered by the caller) */
void fd3d_dtab_mv(const struct fd3d_dtab *d, const double *M, const double *x, double w, int rlo, int rhi, double *y)
{
  int r, c;
  double a;
  const double *Mr;
  for(r = 0; r < d->nr; r++){
    if(d->lrow[r] < 0 || d->ridx[r] < rlo || d->ridx[r] >= rhi)
      continue;
    Mr = M + (size_t)d->lrow[r]*d->nc;
    a = 0.0;
    for(c = 0; c < d->nc; c++)
      a += Mr[c]*x[d->cidx[c]];
    y[d->ridx[r] - rlo] += w*a;
  }
}

/* the prefix moments of one source history (ring of Lb slots of n values, newest at slot hk,
   lags 2..lav available, tables up to L lags) */
void fd3d_dpref_build(struct fd3d_dpref *pr, const double *ring, int Lb, long hk, int n, int L, int lav)
{
  int l, k, j;
  double y, yk;
  double *P, *Pm;
  const double *v;
  if(pr->n != n || pr->L < L){
    free(pr->P);
    free(pr->vl);
    pr->P = malloc(sizeof(double)*3*(size_t)(L + 1)*(n > 0 ? n : 1));
    pr->vl = malloc(sizeof(double *)*(L + 1));
    pr->n = n;
    pr->L = L;
  }
  L = pr->L;
  if(lav > L)
    lav = L;
  pr->lav = lav;
  for(l = 0; l <= L; l++)
    pr->vl[l] = NULL;
  for(l = 2; l <= lav; l++)
    pr->vl[l] = ring + (size_t)((hk - (l - 1) + (long)Lb*1000) % Lb)*n;
  for(k = 0; k < 3; k++){
    P = pr->P + (size_t)k*(L + 1)*n;
    for(j = 0; j < n; j++){
      P[j] = 0.0;
      P[(size_t)n + j] = 0.0;
    }
    for(l = 2; l <= L; l++){
      Pm = P + (size_t)l*n;
      if(l <= lav){
        v = pr->vl[l];
        y = l/FD3D_DP_LNORM;
        yk = (k == 0) ? 1.0 : (k == 1 ? y : y*y);
        for(j = 0; j < n; j++)
          Pm[j] = Pm[j - n] + yk*v[j];
      }else
        memcpy(Pm, Pm - n, sizeof(double)*n);
    }
  }
}
/* free the prefix moments of a partitioned table's history */
void fd3d_dpref_free(struct fd3d_dpref *pr)
{
  free(pr->P);
  free(pr->vl);
  pr->P = NULL;
  pr->vl = NULL;
  pr->n = 0;
  pr->L = 0;
}

/* the history (lags 2..lav) of this rank's stored rows in [rlo, rhi): y[ridx - rlo] += sum over
   the lags of W_l v(l) (explicit lags) and the middle quadratics through the prefix moments;
   each row is computed whole, in the order of its columns and lags */
void fd3d_dtab_hist(const struct fd3d_dtab *d, const struct fd3d_dpref *pr, int rlo, int rhi, double *y)
{
  int r, c, j, l, lo, hi, lav, n, L1, k, pos, ma, mb, u, nm;
  size_t e;
  double a, b;
  const double *w, *P0, *P1, *P2;
  const struct fd3d_dpmid *md;
  lav = pr->lav;
  n = pr->n;
  L1 = pr->L + 1;
  P0 = pr->P;
  P1 = pr->P + (size_t)L1*n;
  P2 = pr->P + (size_t)2*L1*n;
  for(r = 0; r < d->nr; r++){
    if(d->lrow[r] < 0 || d->ridx[r] < rlo || d->ridx[r] >= rhi)
      continue;
    a = 0.0;
    for(c = 0; c < d->nc; c++){
      e = (size_t)d->lrow[r]*d->nc + c;
      lo = d->lo[e];
      hi = d->hi[e];
      if(hi < lo)
        continue;
      j = d->cidx[c];
      w = d->W + d->woff[e];
      nm = d->nm[e];
      md = d->mid + d->moff[e];
      u = 0;                                     /* explicit values used so far */
      pos = lo;
      for(k = 0; k < nm; k++){
        ma = md[k].a;
        mb = md[k].b;
        for(l = pos; l < ma; l++){
          if(l >= 2 && l <= lav)
            a += w[u]*pr->vl[l][j];
          u++;
        }
        if(ma <= lav){
          b = md[k].c[0]*(P0[(size_t)mb*n + j] - P0[(size_t)(ma - 1)*n + j]);
          b += md[k].c[1]*(P1[(size_t)mb*n + j] - P1[(size_t)(ma - 1)*n + j]);
          b += md[k].c[2]*(P2[(size_t)mb*n + j] - P2[(size_t)(ma - 1)*n + j]);
          a += b;
        }
        pos = mb + 1;
      }
      for(l = pos; l <= hi; l++){
        if(l >= 2 && l <= lav)
          a += w[u]*pr->vl[l][j];
        u++;
      }
    }
    y[d->ridx[r] - rlo] += a;
  }
}

/* several planes of any orientation (fd3d.h, G1): per ordered pair of planes a dense coupling
   table (partitioned in lags, rows split over ranks), the planes' own Toeplitz tables kept */
struct fd3d_multi *fd3d_multi_create(int np, struct fd3d **f, const struct fd3d_mplane *geom)
{
  /* cross tables by shared corners (cross_resp_all; -fd3d_corners 0: cell by cell, the reference) */
  int corners, nxq;
  double *cw, *ca1, *cb1, *ca2, *cb2, *cs, *cn;
  struct fd3d_multi *m = calloc(1, sizeof(*m));
  int p, q, Lmax = 0;
  double cL = f[0]->t->cL, cT = f[0]->t->cT, rho = f[0]->t->rho, dt = f[0]->t->dt;
  struct fd3d_mpair *c;
  int nr;
  int ns;
  int i;
  int j;
  int l;
  int L;
  double rmax;
  double T1;
  double T2;
  double X[3];
  double Y[3];
  double rr;
  double zmin;
  int jj;
  double s0;
  double n0;
  double s1;
  double n1;
  double a1;
  double b1;
  double a2;
  double b2;
  double As;
  double An;
  int iq;
  int jq;
  double kself;
  double km;
  size_t e;
  int r;
  int i0;
  int i1;
  int *rid;
  int *cid;
  int *rwn;
  double *kis;
  double *kin;
  int nmax;
#ifdef FD3D_MPI
  int cmp;
#endif
  m->np = np;
  for(p = 0; p < np; p++){
    m->f[p] = f[p];
    m->g[p] = geom[p];
    /* a mirrored plane (half space) must be vertical with strike slip and its top row at the surface */
    if(f[p]->mirror && (!geom[p].mirror || geom[p].comp != 1 || fabs(geom[p].E[2][2]) > 1e-9 || fabs(geom[p].O[2]) > 1e-6*geom[p].dx)){
      free(m);
      return NULL;
    }
    if(f[p]->layer || fabs(f[p]->t->dt - dt) > 1e-12*dt || f[p]->t->mpi_size != f[0]->t->mpi_size){
      free(m);
      return NULL;
    }
#ifdef FD3D_MPI
    if(f[p]->t->mpi_size > 1){
      MPI_Comm_compare(f[p]->t->comm, f[0]->t->comm, &cmp);
      if(cmp != MPI_IDENT && cmp != MPI_CONGRUENT){
        free(m);
        return NULL;
      }
    }
#endif
    /* extension rows above the surface (f->next) are not in the cross tables (fd_plan.md G3b) */
  }
  /* MPI: the planes' communicator; receiver rows of each plane in blocks */
  m->mpi_size = f[0]->t->mpi_size;
  m->mpi_rank = f[0]->t->mpi_rank;
#ifdef FD3D_MPI
  m->comm = f[0]->t->comm;
#endif
  for(p = 0; p < np; p++){
    m->rcnt[p] = malloc(sizeof(int)*m->mpi_size);
    m->rdsp[p] = malloc(sizeof(int)*m->mpi_size);
    for(r = 0; r < m->mpi_size; r++){
      m->rdsp[p][r] = blk_lo(f[p]->N, r, m->mpi_size);
      m->rcnt[p][r] = blk_lo(f[p]->N, r + 1, m->mpi_size) - m->rdsp[p][r];
    }
  }
  nmax = 1;
  for(p = 0; p < np; p++)
    if(f[p]->N > nmax)
      nmax = f[p]->N;
  rid = malloc(sizeof(int)*nmax);
  cid = malloc(sizeof(int)*nmax);
  rwn = malloc(sizeof(int)*nmax);
  for(p = 0; p < np; p++)
    for(q = 0; q < np; q++){
      c = &m->c[q][p];               /* source q, receiver p */
      nr = f[p]->N;
      ns = f[q]->N;
      rmax = 0.0;
      if(p == q)
        continue;
      for(i = 0; i < nr; i++){
        plane_centre(&m->g[p], i/f[p]->nzp, i%f[p]->nzp, X);
        for(j = 0; j < ns; j += (ns > 64 ? ns/64 : 1)){
          plane_centre(&m->g[q], j/f[q]->nzp, j%f[q]->nzp, Y);
          rr = sqrt((X[0]-Y[0])*(X[0]-Y[0]) + (X[1]-Y[1])*(X[1]-Y[1]) + (X[2]-Y[2])*(X[2]-Y[2]));
          if(rr > rmax)
            rmax = rr;
        }
      }
      rmax += 2.0*m->g[q].dx;
      if(m->g[q].mirror){                              /* images lie up to twice the depth further */
        zmin = 0.0;
        for(jj = 0; jj < f[q]->nzp; jj++){
          plane_centre(&m->g[q], 0, jj, Y);
          if(Y[2] < zmin)
            zmin = Y[2];
        }
        rmax += 2.0*fabs(zmin);
      }
      L = (int)ceil(rmax/cT/dt) + 12;                  /* past the S arrival from the farthest cell: W vanishes in 3-D */
      T1 = 1.5*rmax/cT + 10.0*dt;
      T2 = 2.0*T1;
      c->L = L;
      c->nr = nr;
      c->ns = ns;
      fd3d_multi_rows(m, p, &i0, &i1);
      c->r0 = i0;
      c->nrl = i1 - i0;
      for(i = 0; i < nr; i++){
        rid[i] = i;
        rwn[i] = fd3d_blk_owner(nr, i, m->mpi_size);
      }
      for(j = 0; j < ns; j++)
        cid[j] = j;
      fd3d_dtab_alloc(&c->hs, nr, rid, ns, cid, L, rwn, m->mpi_rank);
      fd3d_dtab_alloc(&c->hn, nr, rid, ns, cid, L, rwn, m->mpi_rank);
      kis = malloc(sizeof(double)*L);
      kin = malloc(sizeof(double)*L);
      corners = fd_opt.fd3d_corners;
      if(corners){
        /* all source cells per receiver and time at once (cross_resp_all, shared corners): the
           ramp values of every cell at T1, T2 and each lag, then the entries as before */
        nxq = ns/f[q]->nzp;
        cw = (double *)malloc(sizeof(double)*((size_t)6*(nxq + 1)*(f[q]->nzp + 1) + 2*(nxq + f[q]->nzp + 2)));
        ca1 = (double *)malloc(sizeof(double)*(size_t)ns*4);
        cb1 = ca1 + ns;
        ca2 = cb1 + ns;
        cb2 = ca2 + ns;
        cs = (double *)malloc(sizeof(double)*(size_t)ns*(L + 1)*2);
        cn = cs + (size_t)ns*(L + 1);
        for(i = i0; i < i1; i++){
          plane_centre(&m->g[p], i/f[p]->nzp, i%f[p]->nzp, X);
          cross_resp_all(&m->g[q], nxq, f[q]->nzp, &m->g[p], X, T1, cL, cT, rho, ca1, cb1, cw);
          cross_resp_all(&m->g[q], nxq, f[q]->nzp, &m->g[p], X, T2, cL, cT, rho, ca2, cb2, cw);
          for(j = 0; j < ns; j++){
            cs[j] = 0.0;
            cn[j] = 0.0;
          }
          for(l = 1; l <= L; l++)
            cross_resp_all(&m->g[q], nxq, f[q]->nzp, &m->g[p], X, l*dt, cL, cT, rho, cs + (size_t)l*ns, cn + (size_t)l*ns, cw);
          for(j = 0; j < ns; j++){
            As = (ca2[j] - ca1[j])/(T2 - T1);
            An = (cb2[j] - cb1[j])/(T2 - T1);
            for(l = 1; l <= L; l++){
              kis[l - 1] = cs[(size_t)l*ns + j] - cs[(size_t)(l - 1)*ns + j];
              kin[l - 1] = cn[(size_t)l*ns + j] - cn[(size_t)(l - 1)*ns + j];
            }
            fd3d_dtab_fill(&c->hs, f[p]->t, j, i, kis, As, 1.0);
            fd3d_dtab_fill(&c->hn, f[p]->t, j, i, kin, An, 1.0);
          }
        }
        free(cw);
        free(ca1);
        free(cs);
      }else
      for(i = i0; i < i1; i++){
        plane_centre(&m->g[p], i/f[p]->nzp, i%f[p]->nzp, X);
        for(j = 0; j < ns; j++){
          iq = j/f[q]->nzp;
          jq = j%f[q]->nzp;
          cross_resp(&m->g[q], iq, jq, &m->g[p], X, T1, cL, cT, rho, &a1, &b1);
          cross_resp(&m->g[q], iq, jq, &m->g[p], X, T2, cL, cT, rho, &a2, &b2);
          As = (a2 - a1)/(T2 - T1);
          An = (b2 - b1)/(T2 - T1);
          s0 = n0 = 0.0;
          for(l = 1; l <= L; l++){
            cross_resp(&m->g[q], iq, jq, &m->g[p], X, l*dt, cL, cT, rho, &s1, &n1);
            kis[l - 1] = s1 - s0;
            kin[l - 1] = n1 - n0;
            s0 = s1;
            n0 = n1;
          }
          fd3d_dtab_fill(&c->hs, f[p]->t, j, i, kis, As, 1.0);
          fd3d_dtab_fill(&c->hn, f[p]->t, j, i, kin, An, 1.0);
        }
      }
      free(kis);
      free(kin);
      if(fd_opt.fd3d_dp_diag)
        fprintf(stderr, "fd3d_multi: pair %d -> %d: L %d, entries %zu / %zu with a middle (shear) %zu / %zu (normal); lags stored %zu / %zu of %zu / %zu in the windows; entries with all %d runs used %zu / %zu\n",
            q, p, L, c->hs.nmid, c->hs.nent, c->hn.nmid, c->hn.nent, c->hs.nw, c->hn.nw, c->hs.nlag_win, c->hn.nlag_win, FD3D_DP_MAXMID, c->hs.nmaxed, c->hn.nmaxed);
      c->Ks = c->hs.Ks;                                /* own rows, (i - r0) x ns */
      c->K1s = c->hs.K1;
      c->Kn = c->hn.Ks;
      c->K1n = c->hn.K1;

      {                                                 /* the cross first lag, kept only where it matters */
        kself = fabs(f[p]->t->k1[1][1]);
        km = 0.0;
        for(e = 0; e < (size_t)c->nrl*ns; e++)
          if(fabs(c->K1s[e]) > km)
            km = fabs(c->K1s[e]);
#ifdef FD3D_MPI
        if(m->mpi_size > 1)
          MPI_Allreduce(MPI_IN_PLACE, &km, 1, MPI_DOUBLE, MPI_MAX, m->comm);
#endif
        c->has_k1 = km > 1e-12*kself;
        if(c->has_k1)
          m->implicit = 1;
      }
      if(L > Lmax)
        Lmax = L;
    }
  for(p = 0; p < np; p++)
    if(f[p]->t->L > Lmax)
      Lmax = f[p]->t->L;   /* the planes' own windows count too (history seeding, quiet window) */
  m->Lb = Lmax + 1;
  for(p = 0; p < np; p++){
    m->ring[p] = calloc((size_t)m->Lb*f[p]->N, sizeof(double));
    m->sig0[p] = calloc(f[p]->N, sizeof(double));
    m->tn[p] = calloc(f[p]->N, sizeof(double));
  }
  m->tol = 1e-12;
  m->maxit = 200;
  free(rid);
  free(cid);
  free(rwn);
  return m;
}

/* free a multi-plane system (not the marchers) */
void fd3d_multi_free(struct fd3d_multi *m)
{
  int p, q;
  struct fd3d_mpair *c;
  if(!m)
    return;
  for(p = 0; p < m->np; p++){
    free(m->ring[p]);
    free(m->sig0[p]);
    free(m->tn[p]);
    free(m->sbuf[p]);
    free(m->rcnt[p]);
    free(m->rdsp[p]);
    for(q = 0; q < m->np; q++){
      c = &m->c[q][p];
      if(p != q){
        fd3d_dtab_free(&c->hs);                       /* Ks, Kn, K1s, K1n point into these */
        fd3d_dtab_free(&c->hn);
      }
    }
    fd3d_dpref_free(&m->pr[p]);
  }
  free(m);
}

/* zero the histories of all planes and couplings (start of a phase) */
void fd3d_multi_reset(struct fd3d_multi *m)
{
  int p;
  for(p = 0; p < m->np; p++){
    fd3d_reset(m->f[p]);
    memset(m->ring[p], 0, sizeof(double)*(size_t)m->Lb*m->f[p]->N);
  }
  m->hk = 0;
}

/* push a slice of all planes (history seeding from QD, and after each step) */
void fd3d_multi_push(struct fd3d_multi *m, double **V)
{
  int p;
  for(p = 0; p < m->np; p++){
    memcpy(m->ring[p] + (size_t)(m->hk % m->Lb)*m->f[p]->N, V[p], sizeof(double)*m->f[p]->N);
    fd3d_push(m->f[p], V[p]);
  }
  m->hk++;
}

/* static callback handing out plane p's precomputed exact static traction */
void fd3d_multi_sbuf_out(void *ctx, const double *delta, double *out)
{
  struct fd3d_multi_slot *s = (struct fd3d_multi_slot *)ctx;
  (void)delta;
  memcpy(out, s->m->sbuf[s->p], sizeof(double)*s->m->f[s->p]->N);
}

/* the history of source plane q at receiver plane p (own rows): Kx += sg (lags >= 2), Kn += sn (...) */
void fd3d_mx_hist(const struct fd3d_multi *m, int p, int q, double sg, double sn, double *Kx, double *Kn)
{
  int i, i0, i1, nr;
  double *tx, *tn;
  nr = m->f[p]->N;
  fd3d_multi_rows(m, p, &i0, &i1);
  tx = calloc(nr + 1, sizeof(double));
  tn = calloc(nr + 1, sizeof(double));
  fd3d_dtab_hist(&m->c[q][p].hs, &m->pr[q], 0, nr, tx);
  fd3d_dtab_hist(&m->c[q][p].hn, &m->pr[q], 0, nr, tn);
  for(i = i0; i < i1; i++){
    Kx[i] += sg*tx[i];
    Kn[i] += sn*tn[i];
  }
  free(tx);
  free(tn);
}
/* prefix moments of every plane's slip-rate history for the partitioned cross tables (gate 2) */
void fd3d_multi_prefix(struct fd3d_multi *m)
{
  int p, q, L;
  for(q = 0; q < m->np; q++){
    L = 2;
    for(p = 0; p < m->np; p++)
      if(p != q && m->c[q][p].L > L)
        L = m->c[q][p].L;
    fd3d_dpref_build(&m->pr[q], m->ring[q], m->Lb, m->hk, m->f[q]->N, L, (int)(m->hk + 1 < L ? m->hk + 1 : L));
  }
}
/* memory of the cross tables' lag data on this rank (bytes) and, in win, what the dense
   windows (all lags lo..hi of every entry) would take */
double fd3d_multi_memory(const struct fd3d_multi *m, double *win)
{
  int p, q;
  double mem;
  const struct fd3d_mpair *c;
  mem = 0.0;
  if(win)
    *win = 0.0;
  for(p = 0; p < m->np; p++)
    for(q = 0; q < m->np; q++){
      if(p == q)
        continue;
      c = &m->c[q][p];
      mem += fd3d_dtab_bytes(&c->hs) + fd3d_dtab_bytes(&c->hn);
      if(win)
        *win += 8.0*(c->hs.nlag_win + c->hn.nlag_win);
    }
  return mem;
}
/* one fine step of the coupled planes: each plane's known part gets the cross histories and
   statics, the planes' solves alternate until the cross terms of the current step converge */
int fd3d_multi_step(struct fd3d_multi *m, double **load)
{
  double *th0[FD3D_MULTI_MAX];
  int np = m->np, p, q, i, j, it, itot = 0;
  double *Kx[FD3D_MULTI_MAX], *Kn[FD3D_MULTI_MAX], *Hs[FD3D_MULTI_MAX], *Vprev[FD3D_MULTI_MAX];
  double * dl[8];
  int nr;
  struct fd3d_mpair *c;
  int ns;
  double a;
  double b;
  const double *rs;
  const double *rn;
  double *o;
  double ch;
  double vm;
  struct fd3d *f;
  double hw;
  double *tnc;
  double *sl;
  int i0;
  int i1;
  int dist;
  if(m->static_fn){                                   /* exact statics of all planes from all slips */

    for(p = 0; p < np; p++){
      if(!m->sbuf[p])
        m->sbuf[p] = malloc(sizeof(double)*m->f[p]->N);
      dl[p] = m->f[p]->delta;
    }
    m->static_fn(m->static_ctx, dl, m->sbuf);
    for(p = 0; p < np; p++){
      m->slot[p].m = m;
      m->slot[p].p = p;
      m->f[p]->static_fn = fd3d_multi_sbuf_out;
      m->f[p]->static_ctx = &m->slot[p];
    }
  }
  for(p = 0; p < np; p++)
    fd3d_step_begin(m->f[p], load ? load[p] : NULL);
  /* known cross part: statics (tables unless exact) and lags >= 2 */
  fd3d_multi_prefix(m);                                 /* gate 2: prefix moments of the histories */
  for(p = 0; p < np; p++){
    nr = m->f[p]->N;
    fd3d_multi_rows(m, p, &i0, &i1);                    /* MPI: own receiver rows, gathered below */
    Kx[p] = calloc(nr, sizeof(double));
    Kn[p] = calloc(nr, sizeof(double));
    Hs[p] = malloc(sizeof(double)*nr);
    Vprev[p] = malloc(sizeof(double)*nr);
    for(q = 0; q < np; q++){
      c = &m->c[q][p];

      if(p == q)
        continue;
      ns = c->ns;
      if(!m->static_fn)
        for(i = i0; i < i1; i++){
          a = 0.0;
          b = 0.0;
          rs = c->Ks + (size_t)(i - i0)*ns;
          rn = c->Kn + (size_t)(i - i0)*ns;
          for(j = 0; j < ns; j++){
            a += rs[j]*m->f[q]->delta[j];
            b += rn[j]*m->f[q]->delta[j];
          }
          Kx[p][i] += a;
          Kn[p][i] += b;
        }
      fd3d_dtab_hist(&c->hs, &m->pr[q], 0, nr, Kx[p]);  /* lags >= 2 (own rows) */
      fd3d_dtab_hist(&c->hn, &m->pr[q], 0, nr, Kn[p]);
      if(m->f[p]->nl && c->has_k1)
        for(i = i0; i < i1; i++){   /* NL: half of the current-step term from V_old */
          a = 0.0;
          b = 0.0;
          for(j = 0; j < ns; j++){
            a += c->K1s[(size_t)(i - i0)*ns + j]*m->f[q]->Vold[j];
            b += c->K1n[(size_t)(i - i0)*ns + j]*m->f[q]->Vold[j];
          }
          Kx[p][i] += 0.5*a;
          Kn[p][i] += 0.5*b;
        }
    }
    fd3d_multi_gather(m, p, Kx[p]);
    fd3d_multi_gather(m, p, Kn[p]);
  }
  if(m->static_n_fn)
    for(p = 0; p < np; p++){       /* exact static normal traction (all planes' slips) */
      o = malloc(sizeof(double)*m->f[p]->N);
      for(q = 0; q < np; q++)
        dl[q] = m->f[q]->delta;
      m->static_n_fn(m->static_n_ctx, p, dl, o);
      for(i = 0; i < m->f[p]->N; i++)
        Kn[p][i] += o[i];
      free(o);
    }
  /* solve: fixed point between the planes for the current-step cross terms. The local solve
     advances the state variable (rate and state) to the end of the step, so every repeat
     starts again from the state at the beginning of the step. */
  for(p = 0; p < np; p++){
    memcpy(Vprev[p], m->f[p]->Vold, sizeof(double)*m->f[p]->N);
    th0[p] = NULL;
    if(m->f[p]->law == 1 && m->implicit){
      th0[p] = malloc(sizeof(double)*m->f[p]->N);
      memcpy(th0[p], m->f[p]->theta, sizeof(double)*m->f[p]->N);
    }
  }
  for(it = 0; it < (m->implicit ? m->maxit : 1); it++){
    ch = 0.0;
    vm = 1e-9;
    for(p = 0; p < np; p++){
      f = m->f[p];
      nr = f->N;
      hw = f->nl ? 0.5 : 1.0;
      tnc = calloc(nr, sizeof(double));
      for(i = 0; i < nr; i++)
        Hs[p][i] = Kx[p][i];
      fd3d_multi_rows(m, p, &i0, &i1);
      dist = 0;
      for(q = 0; q < np; q++){
        c = &m->c[q][p];
        if(p == q || !c->has_k1)
          continue;
        dist = 1;
        for(i = i0; i < i1; i++){
          a = 0.0;
          b = 0.0;
          for(j = 0; j < c->ns; j++){
            a += c->K1s[(size_t)(i - i0)*c->ns + j]*m->f[q]->V[j];
            b += c->K1n[(size_t)(i - i0)*c->ns + j]*m->f[q]->V[j];
          }
          Hs[p][i] += hw*a;
          tnc[i] += hw*b;
        }
      }
      if(dist){                                    /* MPI: own rows above, gathered */
        fd3d_multi_gather(m, p, Hs[p]);
        fd3d_multi_gather(m, p, tnc);
      }
      for(i = 0; i < nr; i++)
        m->tn[p][i] = Kn[p][i] + tnc[i];
      if(m->normal_coupling)
        for(i = 0; i < nr; i++){
          f->sigma[i] = m->sig0[p][i] - m->tn[p][i];
          if(f->sigma[i] < 0.0)
            f->sigma[i] = 0.0;
        }
      free(tnc);
      if(it > 0){
        memcpy(Vprev[p], f->V, sizeof(double)*nr);
        if(th0[p])
          memcpy(f->theta, th0[p], sizeof(double)*nr);
      }
      itot += fd3d_step_solve_g(f, Hs[p], it > 0 ? f->V : NULL, NULL);
      for(i = 0; i < nr; i++){
        if(fabs(f->V[i] - Vprev[p][i]) > ch)
          ch = fabs(f->V[i] - Vprev[p][i]);
        if(fabs(f->V[i]) > vm)
          vm = fabs(f->V[i]);
      }
    }
    if(m->implicit && it > 0 && ch <= m->tol*vm)
      break;
  }
  m->last_iters = it + 1;
  for(p = 0; p < np; p++){
    f = m->f[p];
    sl = m->ring[p] + (size_t)(m->hk % m->Lb)*f->N;
    for(i = 0; i < f->N; i++){
      f->H[i] += Hs[p][i];
      sl[i] = f->nl ? 0.5*(f->Vold[i] + f->V[i]) : f->V[i];
    }
    fd3d_step_end(f);
    free(Kx[p]);
    free(Kn[p]);
    free(Hs[p]);
    free(Vprev[p]);
    free(th0[p]);
  }
  m->hk++;
  return itot;
}
