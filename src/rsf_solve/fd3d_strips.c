/* 3-D fully dynamic extension, several faults of any strike, each with its own strip of the surface; see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- H6: per-fault surface strips of their own strike (fd_plan.md H6) ---------------- */

/* traction t = G n on a receiver with normal n, projected on nr directions: out[r] = dirs[r] . t */
static void project_traction(double G[3][3], const double n[3], int nr, double dirs[][3], double *out)
{
  double tv[3];
  int u, v, r;
  for(u = 0; u < 3; u++){
    tv[u] = 0.0;
    for(v = 0; v < 3; v++)
      tv[u] += G[u][v]*n[v];
  }
  for(r = 0; r < nr; r++)
    out[r] = dirs[r][0]*tv[0] + dirs[r][1]*tv[1] + dirs[r][2]*tv[2];
}

/* out = R in for a 3 x 3 matrix R */
void fd3d_rot_vec(double R[3][3], const double in[3], double out[3])
{
  int u, v;
  for(u = 0; u < 3; u++){
    out[u] = 0.0;
    for(v = 0; v < 3; v++)
      out[u] += R[u][v]*in[v];
  }
}

/* Generic response of a receiver to a source rectangle, both in global coordinates.
   source: centre c, frame R (rows: the rectangle's axes, R[2] its normal; slip comp 1, 2 along
   R[0], R[1], 3 opening), half sizes a1 (along R[0]) and a2 (along R[1]);
   receiver at X with normal n and nr projection directions dirs[r];
   output: K[r L + l - 1] the step increments (traction at l dt minus at (l - 1) dt, unit slip
   rate from t = 0) and ks[r] the static slope. */
void fd3d_elem_resp(const struct fd3d_tab *t, const double c[3], double R[3][3], int comp, double a1, double a2,
    const double X[3], const double n[3], int nr, double dirs[][3], int L, double *K, double *ks)
{
  double d[3], x[3], s[6], G[3][3], late[2][3], prev[3], tr[3];
  double T1, T2, Tq;
  int i, l, q, r;

  for(i = 0; i < 3; i++)
    d[i] = X[i] - c[i];
  for(i = 0; i < 3; i++){
    x[i] = R[i][0]*d[0] + R[i][1]*d[1] + R[i][2]*d[2];
    if(fabs(x[i]) < 1e-9*(a1 + a2))
      x[i] = 0.0;
  }
  /* static slope from two late times, after all waves have passed */
  T1 = 3.0*(sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]) + 4.0*(a1 + a2))/t->cT + 10.0*t->dt;
  T2 = 2.0*T1;
  for(q = 0; q < 2; q++){
    Tq = q ? T2 : T1;
    fd3d_rect_ramp_tensor(x[0], x[1], x[2], Tq, a1, a2, t->cL, t->cT, t->rho, comp, s);
    fd3d_to_global(R, s, G);
    project_traction(G, n, nr, dirs, late[q]);
  }
  for(r = 0; r < nr; r++)
    ks[r] = (late[1][r] - late[0][r])/(T2 - T1);
  /* step increments */
  for(r = 0; r < 3; r++)
    prev[r] = 0.0;
  for(l = 1; l <= L; l++){
    fd3d_rect_ramp_tensor(x[0], x[1], x[2], l*t->dt, a1, a2, t->cL, t->cT, t->rho, comp, s);
    fd3d_to_global(R, s, G);
    project_traction(G, n, nr, dirs, tr);
    for(r = 0; r < nr; r++){
      K[(size_t)r*L + l - 1] = tr[r] - prev[r];
      prev[r] = tr[r];
    }
  }
}



/* strip k's local frame to global: position and vector */
static void strip_l2g(const struct fd3d_strips *s, int k, const double xl[3], double X[3])
{
  double ct, st;
  ct = cos(s->th[k]);
  st = sin(s->th[k]);
  X[0] = s->O[k][0] + xl[0]*ct - xl[1]*st;
  X[1] = s->O[k][1] + xl[0]*st + xl[1]*ct;
  X[2] = s->O[k][2] + xl[2];
}
/* a vector from fault k's strip frame to the global frame (rotation by its strike) */
static void strip_v2g(const struct fd3d_strips *s, int k, const double vl[3], double v[3])
{
  double ct, st;
  ct = cos(s->th[k]);
  st = sin(s->th[k]);
  v[0] = vl[0]*ct - vl[1]*st;
  v[1] = vl[0]*st + vl[1]*ct;
  v[2] = vl[2];
}

/* horizontal distance from p to the segment a-b */
static double seg2_dist(const double p[2], const double a[2], const double b[2])
{
  double ab[2], ap[2], l2, u;
  ab[0] = b[0] - a[0];
  ab[1] = b[1] - a[1];
  ap[0] = p[0] - a[0];
  ap[1] = p[1] - a[1];
  l2 = ab[0]*ab[0] + ab[1]*ab[1];
  u = l2 > 0.0 ? (ap[0]*ab[0] + ap[1]*ab[1])/l2 : 0.0;
  if(u < 0.0)
    u = 0.0;
  if(u > 1.0)
    u = 1.0;
  return hypot(p[0] - a[0] - u*ab[0], p[1] - a[1] - u*ab[1]);
}

/* MPI: the active cells of strip k owned by this rank and the others, gathered into v (3 ns_k) */
static void strips_sgather(const struct fd3d_strips *s, int k, double *v)
{
  int P, n, u, u0, u1;
  double *buf;
  P = s->mpi_size;
  if(P <= 1)
    return;
  n = s->sg_dsp[k][P - 1] + s->sg_cnt[k][P - 1];
  buf = malloc(sizeof(double)*(n > 0 ? n : 1));
  u0 = s->sg_dsp[k][s->mpi_rank];
  u1 = u0 + s->sg_cnt[k][s->mpi_rank];
  for(u = u0; u < u1; u++)
    buf[u] = v[s->sg_idx[k][u]];
  fd3d_dense_allgather(buf, s->sg_cnt[k], s->sg_dsp[k], 1, P, COMM_PTR(s));
  for(u = 0; u < n; u++)
    v[s->sg_idx[k][u]] = buf[u];
  free(buf);
}
/* MPI: fault k's vector from the owners of its cells (the blocks of fd3d_multi) */
static void strips_fgather(const struct fd3d_strips *s, int k, double *v)
{
  if(s->mx && s->mpi_size > 1)
    fd3d_multi_gather(s->mx, k, v);
}
/* the strip solve: dense LU up to FD3D_STRIPS_LU_MAX active unknowns, above that GMRES with the
   band block-Jacobi preconditioner (fd_plan.md H8); -fd_strips_solver lu|circ|bj chooses
   (circ: GMRES with the circulant preconditioner) */
#define FD3D_STRIPS_LU_MAX 6000
static void strips_choose_solver(struct fd3d_strips *s)
{
  int k, i, na;
  na = 0;
  for(k = 0; k < s->nf; k++)
    for(i = 0; i < s->ly[k]->ns; i++)
      na += 3*s->active[k][i];
  s->solver = na <= FD3D_STRIPS_LU_MAX ? 0 : 2;
  if(fd_opt.strips_solver >= 0)                     /* -fd_strips_solver lu|circ|bj */
    s->solver = fd_opt.strips_solver;
}
/* owners of the receiver cells and the gather lists (after the masks) */
static void strips_owners(struct fd3d_strips *s)
{
  int k, i, c, r, P, ns, na, a, u;
  P = s->mpi_size;
  for(k = 0; k < s->nf; k++){
    s->fown[k] = malloc(sizeof(int)*(s->f[k]->N > 0 ? s->f[k]->N : 1));
    for(i = 0; i < s->f[k]->N; i++)
      s->fown[k][i] = fd3d_blk_owner(s->f[k]->N, i, P);
    ns = s->ly[k]->ns;
    na = 0;
    for(i = 0; i < ns; i++)
      na += s->active[k][i];
    s->sown[k] = malloc(sizeof(int)*(ns > 0 ? ns : 1));
    a = 0;
    for(i = 0; i < ns; i++){
      if(s->active[k][i]){
        s->sown[k][i] = fd3d_blk_owner(na, a, P);
        a++;
      }else
        s->sown[k][i] = -1;
    }
    s->sg_cnt[k] = calloc(P, sizeof(int));
    s->sg_dsp[k] = calloc(P, sizeof(int));
    s->sg_idx[k] = malloc(sizeof(int)*(3*na > 0 ? 3*na : 1));
    u = 0;
    for(r = 0; r < P; r++){
      s->sg_dsp[k][r] = u;
      for(c = 0; c < 3; c++)
        for(i = 0; i < ns; i++)
          if(s->sown[k][i] == r)
            s->sg_idx[k][u++] = c*ns + i;
      s->sg_cnt[k][r] = u - s->sg_dsp[k][r];
    }
  }
}

/* fault <-> fault: the several-plane tables (G1) in global frames; cell (0, 0) at the top row,
   first column: local (x0f, ytop, ztop) */
static int strips_fault_tables(struct fd3d_strips *s, struct fd3d **f, const double *x0f, const double *ytop,
    const double *ztop, const double *dip_deg, int fcomp)
{
  struct fd3d_mplane g[FD3D_MULTI_MAX];
  double F[3][3], o[3];
  int k, r;
  for(k = 0; k < s->nf; k++){
    o[0] = x0f[k];
    o[1] = ytop[k];
    o[2] = ztop[k];
    fd3d_frame_fault(dip_deg[k], F);
    memset(&g[k], 0, sizeof(g[k]));
    g[k].dx = f[k]->t->dx;
    g[k].comp = fcomp;
    for(r = 0; r < 3; r++)
      strip_v2g(s, k, F[r], g[k].E[r]);
    strip_l2g(s, k, o, g[k].O);
  }
  s->mx = fd3d_multi_create(s->nf, f, g);
  return s->mx ? 0 : 1;
}

/* global centres: strip cells (p, q) at (xs0 + (p + 1/2) hx, yc[q], 0); fault cells (i, j) at
   (x0f + (i + 1/2) dx, ytop - (j + 1/2) dx cos(dip), ztop - (j + 1/2) dx sin(dip)); trace ends */
static void strips_geometry(struct fd3d_strips *s, const double *x0f, const double *ytop, const double *ztop,
    const double *dip_deg, const double *xs0)
{
  struct fd3d_layer *ly;
  const struct fd3d_tab *t;
  double F[3][3], xl[3];
  int k, p, q, i, j;
  for(k = 0; k < s->nf; k++){
    ly = s->ly[k];
    t = s->f[k]->t;
    fd3d_frame_fault(dip_deg[k], F);
    s->xg[k] = malloc(sizeof(double)*3*ly->ns);
    s->fg[k] = malloc(sizeof(double)*3*s->f[k]->N);
    for(p = 0; p < ly->nxs; p++)
      for(q = 0; q < ly->nys; q++){
        xl[0] = xs0[k] + (p + 0.5)*ly->hx;
        xl[1] = ly->yc[q];
        xl[2] = 0.0;
        strip_l2g(s, k, xl, s->xg[k] + 3*((size_t)p*ly->nys + q));
      }
    for(i = 0; i < t->nx; i++)
      for(j = 0; j < s->f[k]->nzp; j++){
        xl[0] = x0f[k] + (i + 0.5)*t->dx;
        xl[1] = ytop[k] - (j + 0.5)*t->dx*F[1][1];
        xl[2] = ztop[k] - (j + 0.5)*t->dx*F[1][2];
        strip_l2g(s, k, xl, s->fg[k] + 3*((size_t)i*s->f[k]->nzp + j));
      }
    /* the trace: the fault's top line in the surface plane */
    xl[0] = x0f[k];
    xl[1] = ytop[k];
    xl[2] = 0.0;
    strip_l2g(s, k, xl, s->ta[k]);
    xl[0] = x0f[k] + t->nx*t->dx;
    strip_l2g(s, k, xl, s->tb[k]);
  }
}

/* masks: a strip cell is active where its own trace is the nearest (ties to the lower index) */
static void strips_masks(struct fd3d_strips *s)
{
  double *X, dk, dq;
  int k, q, i;
  for(k = 0; k < s->nf; k++){
    s->active[k] = malloc(s->ly[k]->ns);
    for(i = 0; i < s->ly[k]->ns; i++){
      X = s->xg[k] + 3*(size_t)i;
      dk = seg2_dist(X, s->ta[k], s->tb[k]);
      s->active[k][i] = 1;
      for(q = 0; q < s->nf; q++){
        if(q == k)
          continue;
        dq = seg2_dist(X, s->ta[q], s->tb[q]);
        if(dq < dk || (dq == dk && q < k))
          s->active[k][i] = 0;
      }
    }
  }
}

/* do two squares overlap? centres d apart (from the first to the second), half sizes
   (hxi, hyi) along axes ax[0], ax[1] and (hxj, hyj) along ax[2], ax[3]; separating axes */
static int squares_overlap(const double d[2], double ax[4][2], double hxi, double hyi, double hxj, double hyj)
{
  double pd, ri, rj;
  int u;
  for(u = 0; u < 4; u++){
    pd = fabs(d[0]*ax[u][0] + d[1]*ax[u][1]);
    ri = hxi*fabs(ax[0][0]*ax[u][0] + ax[0][1]*ax[u][1]) + hyi*fabs(ax[1][0]*ax[u][0] + ax[1][1]*ax[u][1]);
    rj = hxj*fabs(ax[2][0]*ax[u][0] + ax[2][1]*ax[u][1]) + hyj*fabs(ax[3][0]*ax[u][0] + ax[3][1]*ax[u][1]);
    if(pd > ri + rj)
      return 0;
  }
  return 1;
}

/* trim (fd_plan.md H6 step 4): where turned cells of different strips overlap (their centres on
   either side of the partition boundary), the one whose centre lies closer to the boundary is
   masked, so that no part of the surface is represented twice (overlaps made the turned cases
   unstable); the gaps this leaves along an oblique boundary are smaller than a cell. Squares
   shrunk by 1e-6 to ignore touching edges. -fd_strips_trim 0 turns this off. */
static void strips_trim(struct fd3d_strips *s)
{
  struct fd3d_layer *lk, *lq;
  double *marg[FD3D_MULTI_MAX], ax[4][2], d[2], *X, *Xi, *Xj;
  double dk, dq, dmin, ck, sk, cq, fd3d_sq, hxi, hyi, hxj, hyj;
  int changed, k, q, i, j;
  if(!fd_opt.strips_trim)
    return;
  /* margin of each cell: distance to the nearest other trace minus to its own */
  for(k = 0; k < s->nf; k++){
    marg[k] = malloc(sizeof(double)*s->ly[k]->ns);
    for(i = 0; i < s->ly[k]->ns; i++){
      X = s->xg[k] + 3*(size_t)i;
      dk = 0.0;
      dmin = 1e300;
      for(q = 0; q < s->nf; q++){
        dq = seg2_dist(X, s->ta[q], s->tb[q]);
        if(q == k)
          dk = dq;
        else if(dq < dmin)
          dmin = dq;
      }
      marg[k][i] = dmin - dk;
    }
  }
  changed = 1;
  while(changed){
    changed = 0;
    for(k = 0; k < s->nf; k++)
      for(q = k + 1; q < s->nf; q++){
        lk = s->ly[k];
        lq = s->ly[q];
        ck = cos(s->th[k]);
        sk = sin(s->th[k]);
        cq = cos(s->th[q]);
        fd3d_sq = sin(s->th[q]);
        ax[0][0] = ck;
        ax[0][1] = sk;
        ax[1][0] = -sk;
        ax[1][1] = ck;
        ax[2][0] = cq;
        ax[2][1] = fd3d_sq;
        ax[3][0] = -fd3d_sq;
        ax[3][1] = cq;
        for(i = 0; i < lk->ns; i++){
          if(!s->active[k][i])
            continue;
          Xi = s->xg[k] + 3*(size_t)i;
          hxi = 0.5*lk->hx*(1.0 - 1e-6);
          hyi = 0.5*lk->wy[i % lk->nys]*(1.0 - 1e-6);
          for(j = 0; j < lq->ns && s->active[k][i]; j++){
            if(!s->active[q][j])
              continue;
            Xj = s->xg[q] + 3*(size_t)j;
            hxj = 0.5*lq->hx*(1.0 - 1e-6);
            hyj = 0.5*lq->wy[j % lq->nys]*(1.0 - 1e-6);
            d[0] = Xj[0] - Xi[0];
            d[1] = Xj[1] - Xi[1];
            if(hypot(d[0], d[1]) > (hxi + hyi + hxj + hyj))
              continue;
            if(squares_overlap(d, ax, hxi, hyi, hxj, hyj)){
              if(marg[k][i] < marg[q][j])
                s->active[k][i] = 0;
              else
                s->active[q][j] = 0;
              changed = 1;
            }
          }
        }
      }
  }
  for(k = 0; k < s->nf; k++)
    free(marg[k]);
}

/* dense tables between fault q / strip q (sources) and strip k / fault k (receivers), q != k;
   strip components in their own frame (x, y, opening), the fault source with its slip sign */
static void strips_dense_pair(struct fd3d_strips *s, int q, int k, const double *dip_deg, const double *fsign, int fcomp)
{
  struct fd3d_layer *lk, *lq;
  const struct fd3d_tab *t;
  double Fq[3][3], Fk[3][3], Rq[3][3], Rk[3][3], RSq[3][3], dirs_s[3][3], dk2[2][3], e[3], sl[3], sdk[3], nk[3];
  double ez[3] = {0, 0, 1}, ks[3], *K;
  int Nq, Nk, nsk, nsq, L, r, i, j, c, nak, naq, a, b;
  int *rows_s, *cols_s, *rows_f, *cols_f, *own_s, *own_f, rk;
  lk = s->ly[k];
  lq = s->ly[q];
  t = s->f[0]->t;
  L = s->L;
  Nq = s->f[q]->N;
  Nk = s->f[k]->N;
  nsk = lk->ns;
  nsq = lq->ns;
  K = malloc(sizeof(double)*3*L);
  fd3d_frame_fault(dip_deg[q], Fq);
  fd3d_frame_fault(dip_deg[k], Fk);
  for(r = 0; r < 3; r++){
    e[0] = (r == 0);
    e[1] = (r == 1);
    e[2] = (r == 2);
    strip_v2g(s, q, Fq[r], Rq[r]);
    strip_v2g(s, q, e, RSq[r]);
    strip_v2g(s, k, e, Rk[r]);
  }
  for(r = 0; r < 3; r++)
    for(i = 0; i < 3; i++)
      dirs_s[r][i] = Rk[r][i];
  for(i = 0; i < 3; i++)
    sl[i] = fsign[k]*Fk[fcomp - 1][i];
  strip_v2g(s, k, sl, sdk);
  strip_v2g(s, k, Fk[2], nk);
  for(i = 0; i < 3; i++){
    dk2[0][i] = sdk[i];
    dk2[1][i] = nk[i];
  }
  /* active cells of strip k (receivers, 3 components) and strip q (sources, 3 components), in
     increasing full index c ns + i; all fault cells */
  nak = 0;
  for(i = 0; i < nsk; i++)
    nak += s->active[k][i];
  naq = 0;
  for(i = 0; i < nsq; i++)
    naq += s->active[q][i];
  rows_s = malloc(sizeof(int)*3*nak + sizeof(int));
  cols_s = malloc(sizeof(int)*3*naq + sizeof(int));
  rows_f = calloc(2*Nk + 1, sizeof(int));
  cols_f = calloc(Nq + 1, sizeof(int));
  a = 0;
  for(r = 0; r < 3; r++)
    for(i = 0; i < nsk; i++)
      if(s->active[k][i])
        rows_s[a++] = r*nsk + i;
  b = 0;
  for(c = 0; c < 3; c++)
    for(j = 0; j < nsq; j++)
      if(s->active[q][j])
        cols_s[b++] = c*nsq + j;
  for(i = 0; i < 2*Nk; i++)
    rows_f[i] = i;
  for(j = 0; j < Nq; j++)
    cols_f[j] = j;
  /* MPI: owners of the receiver rows (a cell's components stay together) */
  own_s = malloc(sizeof(int)*3*nak + sizeof(int));
  own_f = malloc(sizeof(int)*(2*Nk + 1));
  for(i = 0; i < 3*nak; i++)
    own_s[i] = s->sown[k][rows_s[i] % nsk];
  for(i = 0; i < 2*Nk; i++)
    own_f[i] = s->fown[k][i % Nk];
  rk = s->mpi_rank;
  /* fault q -> strip k (source slip: the marcher's variable, fsign along Fq[fcomp-1]) */
  fd3d_dtab_alloc(&s->fs[q][k], 3*nak, rows_s, Nq, cols_f, L, own_s, rk);
  for(j = 0; j < Nq; j++){
    a = 0;
    for(i = 0; i < nsk; i++){
      if(!s->active[k][i])
        continue;
      if(s->sown[k][i] != rk){
        a++;
        continue;
      }
      fd3d_elem_resp(t, s->fg[q] + 3*(size_t)j, Rq, fcomp, 0.5*t->dx, 0.5*t->dx, s->xg[k] + 3*(size_t)i, ez, 3, dirs_s, L, K, ks);
      for(r = 0; r < 3; r++)
        fd3d_dtab_fill(&s->fs[q][k], t, j, r*nak + a, K + (size_t)r*L, ks[r], fsign[q]);
      a++;
    }
  }
  /* strip q -> fault k (receiver: shear along fault k's slip direction, normal) */
  fd3d_dtab_alloc(&s->sf[q][k], 2*Nk, rows_f, 3*naq, cols_s, L, own_f, rk);
  for(c = 1; c <= 3; c++){
    b = 0;
    for(j = 0; j < nsq; j++){
      if(!s->active[q][j])
        continue;
      for(i = 0; i < Nk; i++){
        if(s->fown[k][i] != rk)
          continue;
        fd3d_elem_resp(t, s->xg[q] + 3*(size_t)j, RSq, c, 0.5*lq->hx, 0.5*lq->wy[j % lq->nys], s->fg[k] + 3*(size_t)i, nk, 2, dk2, L, K, ks);
        for(r = 0; r < 2; r++)
          fd3d_dtab_fill(&s->sf[q][k], t, (c - 1)*naq + b, r*Nk + i, K + (size_t)r*L, ks[r], 1.0);
      }
      b++;
    }
  }
  /* strip q -> strip k */
  fd3d_dtab_alloc(&s->ss[q][k], 3*nak, rows_s, 3*naq, cols_s, L, own_s, rk);
  for(c = 1; c <= 3; c++){
    b = 0;
    for(j = 0; j < nsq; j++){
      if(!s->active[q][j])
        continue;
      a = 0;
      for(i = 0; i < nsk; i++){
        if(!s->active[k][i])
          continue;
        if(s->sown[k][i] != rk){
          a++;
          continue;
        }
        fd3d_elem_resp(t, s->xg[q] + 3*(size_t)j, RSq, c, 0.5*lq->hx, 0.5*lq->wy[j % lq->nys], s->xg[k] + 3*(size_t)i, ez, 3, dirs_s, L, K, ks);
        for(r = 0; r < 3; r++)
          fd3d_dtab_fill(&s->ss[q][k], t, (c - 1)*naq + b, r*nak + a, K + (size_t)r*L, ks[r], 1.0);
        a++;
      }
      b++;
    }
  }
  free(rows_s);
  free(cols_s);
  free(rows_f);
  free(cols_f);
  free(own_s);
  free(own_f);
  free(K);
}

/* per-fault surface strips for faults of different strikes (fd3d.h, H6): each fault's strip in its
   own frame, the cells inside other strips deactivated, and the dense couplings between faults and
   strips (partitioned in lags) */
struct fd3d_strips *fd3d_strips_create(int nf, struct fd3d **f, const double *th_deg, const double (*O)[3],
    const double *x0f, const double *ytop, const double *ztop, const double *dip_deg,
    const double *fsign, int fcomp, int m, const int *nxs, const int *nys,
    const double *xs0, const double **yc, const double **wy, int L)
{
  struct fd3d_strips *s;
  const struct fd3d_tab *t;
  int k, q, i;

  s = calloc(1, sizeof(*s));
  t = f[0]->t;
  s->nf = nf;
  s->L = L;
  for(k = 0; k < nf; k++){
    s->f[k] = f[k];
    s->th[k] = th_deg[k]*M_PI/180.0;
    s->fsg[k] = fsign[k];
    for(i = 0; i < 3; i++)
      s->O[k][i] = O[k][i];
  }
  /* fault <-> fault (before the layers are attached: fd3d_multi_create needs bare marchers) */
  if(nf > 1 && strips_fault_tables(s, f, x0f, ytop, ztop, dip_deg, fcomp)){
    free(s);
    return NULL;
  }
  /* each fault's strip: the one-fault surface layer in its local frame */
  for(k = 0; k < nf; k++){
    if(f[k]->t->dt != t->dt || f[k]->mirror || f[k]->next){
      fd3d_strips_free(s);
      return NULL;
    }
    s->ly[k] = fd3d_surf_create_rows(f[k], x0f[k], ytop[k], ztop[k], dip_deg[k], fcomp, m, nxs[k], nys[k],
        xs0[k], yc[k], wy[k], L, fsign[k]);
    if(!s->ly[k]){
      fd3d_strips_free(s);
      return NULL;
    }
    f[k]->layer = s->ly[k];
  }
  strips_geometry(s, x0f, ytop, ztop, dip_deg, xs0);
  strips_masks(s);
  strips_trim(s);
  s->mpi_size = t->mpi_size;
  s->mpi_rank = t->mpi_rank;
#ifdef FD3D_MPI
  s->comm = t->comm;
#endif
  strips_owners(s);
  strips_choose_solver(s);
  for(q = 0; q < nf; q++)
    for(k = 0; k < nf; k++)
      if(q != k)
        strips_dense_pair(s, q, k, dip_deg, fsign, fcomp);
  /* real-space history rings of the pushed slices */
  s->Lb = L + 1;
  s->hk = 0;
  for(k = 0; k < nf; k++){
    s->sring[k] = calloc((size_t)s->Lb*3*s->ly[k]->ns, sizeof(double));
    s->fring[k] = calloc((size_t)s->Lb*f[k]->N, sizeof(double));
  }
  return s;
}

/* memory of the dense couplings of the strips (bytes) */
double fd3d_strips_memory(const struct fd3d_strips *s)
{
  const struct fd3d_dtab *d[3];
  double mem;
  int k, q, u;
  mem = 0.0;
  for(k = 0; k < s->nf; k++)
    for(q = 0; q < s->nf; q++){
      if(k == q)
        continue;
      d[0] = &s->fs[k][q];
      d[1] = &s->sf[k][q];
      d[2] = &s->ss[k][q];
      for(u = 0; u < 3; u++)
        mem += fd3d_dtab_bytes(d[u]);
    }
  return mem;
}

/* free the strips (with the solver statistics if FD_STRIPS_DIAG) */
void fd3d_strips_free(struct fd3d_strips *s)
{
  int k, q;
  if(!s)
    return;
  if(fd_opt.strips_diag && s->n_solves > 0 && s->mpi_rank == 0)
    fprintf(stderr, "fd3d_strips: solver %d, %ld solves, %.1f GMRES iterations per solve\n", s->solver, s->n_solves, (double)s->n_gmres/s->n_solves);
  if(s->mx)
    fd3d_multi_free(s->mx);
  for(k = 0; k < s->nf; k++){
    if(s->ly[k]){
      if(s->f[k])
        s->f[k]->layer = NULL;
      fd3d_layer_free(s->ly[k]);
    }
    free(s->active[k]);
    free(s->xg[k]);
    free(s->fg[k]);
    free(s->fown[k]);
    free(s->sown[k]);
    fd3d_dpref_free(&s->pf[k]);
    fd3d_dpref_free(&s->ps[k]);
    free(s->bab[k]);
    free(s->bpiv[k]);
    free(s->bpos[k]);
    free(s->sg_idx[k]);
    free(s->sg_cnt[k]);
    free(s->sg_dsp[k]);
    free(s->sring[k]);
    free(s->fring[k]);
    for(q = 0; q < s->nf; q++){
      fd3d_dtab_free(&s->fs[k][q]);
      fd3d_dtab_free(&s->sf[k][q]);
      fd3d_dtab_free(&s->ss[k][q]);
    }
  }
  free(s->lu);
  free(s->lpiv);
  free(s->aidx);
  free(s);
}

/* the increment of lag l (1-based) of the entry (full row, full column) of a dense coupling,
   W + Ks dt; NAN if the entry is not stored (a masked cell) */
/* the increment (minus the static slope) of local entry e at lag l (1-based), from the explicit
   lags or the fitted runs (D1) */
double fd3d_dtab_lagval(const struct fd3d_dtab *d, size_t e, int l)
{
  int k, u, pos, y0;
  const struct fd3d_dpmid *md;
  double y;
  if(l < d->lo[e] || l > d->hi[e])
    return 0.0;
  md = d->mid + d->moff[e];
  u = 0;
  pos = d->lo[e];
  for(k = 0; k < d->nm[e]; k++){
    if(l < md[k].a)
      return d->W[d->woff[e] + u + (l - pos)];
    u += md[k].a - pos;
    if(l <= md[k].b){
      y = l/FD3D_DP_LNORM;
      return md[k].c[0] + md[k].c[1]*y + md[k].c[2]*y*y;
    }
    pos = md[k].b + 1;
  }
  y0 = u + (l - pos);
  return d->W[d->woff[e] + y0];
}
/* the value of a partitioned dense table at full row rfull, column cfull and lag l (tests and
   diagnostics; the steps use the partitioned products) */
double fd3d_dtab_value(const struct fd3d_dtab *d, int rfull, int cfull, int l, double dt)
{
  int r, c;
  size_t e;
  double w;
  for(r = 0; r < d->nr; r++)
    if(d->ridx[r] == rfull)
      break;
  for(c = 0; c < d->nc; c++)
    if(d->cidx[c] == cfull)
      break;
  if(r == d->nr || c == d->nc || d->lrow[r] < 0)
    return NAN;
  e = (size_t)d->lrow[r]*d->nc + c;
  w = fd3d_dtab_lagval(d, e, l);
  return w + d->Ks[e]*dt;
}


/* y[r] += w sum_c M[r][c] x[c] for an nr x nc row-major matrix */
/* joint operator of all strips' zero-traction conditions on the stacked rates v (strip k at
   off[k], 3 ns_k each), masked cells held at zero: out = A v restricted to active rows */
struct strips_ctx {
  struct fd3d_strips *s;
  int nl;
  double hw, Es[3];
  int off[FD3D_MULTI_MAX + 1];
  double _Complex *S3[FD3D_MULTI_MAX], *P3[FD3D_MULTI_MAX];
  double *tmp;
};
/* zero the inactive strip cells of v (they belong to another fault's strip) */
static void strips_mask(struct strips_ctx *x, double *v)
{
  int k, c, i;
  int ns;
  for(k = 0; k < x->s->nf; k++){
    ns = x->s->ly[k]->ns;
    for(c = 0; c < 3; c++)
      for(i = 0; i < ns; i++)
        if(!x->s->active[k][i])
          v[x->off[k] + c*ns + i] = 0.0;
  }
}
/* gather = 0: the dense parts only on this rank's rows (MPI; the other rows are incomplete) */
static void strips_A_g(struct strips_ctx *x, const double *v, double *out, int gather)
{
  struct fd3d_strips *s = x->s;
  int k, j;
  double *vm = malloc(sizeof(double)*x->off[s->nf]);
  memcpy(vm, v, sizeof(double)*x->off[s->nf]);
  strips_mask(x, vm);
  for(k = 0; k < s->nf; k++){
    fd3d_surf_A(s->ly[k], x->nl, x->hw, x->Es, vm + x->off[k], out + x->off[k], x->S3[k], x->P3[k]);
    for(j = 0; j < s->nf; j++)
      if(j != k)
        fd3d_dtab_mv(&s->ss[j][k], s->ss[j][k].K1, vm + x->off[j], x->hw, 0, 3*s->ly[k]->ns, out + x->off[k]);
    if(gather && s->nf > 1)
      strips_sgather(s, k, out + x->off[k]);
  }
  strips_mask(x, out);
  free(vm);
}
/* the strips' zero-traction operator A v (first-lag surface tables, inactive cells masked) */
static void strips_A(struct strips_ctx *x, const double *v, double *out)
{
  strips_A_g(x, v, out, 1);
}
extern void dgbtrf_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, int *ipiv, int *info);
/* the trailing size_t is the hidden length of the character argument (gfortran ABI) */
extern void dgbtrs_(char *tr, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info, size_t ltr);

/* ---------------- block-Jacobi preconditioner of the strip solve (fd_plan.md H8) ----------------
   The first-lag operator of a strip couples only cells within reach of one time step, so the
   strip's own operator over its active cells (the masks included, which the circulant
   preconditioner cannot represent) is a band matrix when the unknowns are ordered along strike,
   across strike, component. It is probed with 3 (2R + 1)^2 applications of fd3d_surf_A (unit
   vectors at cells 2R + 1 apart, R the reach found from one probe) and LU-factorised with
   dgbtrf; the coupling between strips is left to GMRES. Every rank does the same probes
   (fd3d_surf_A is collective) and the same factorisation. */
static int strips_reach(struct strips_ctx *x, int k, double *v, double *out)
{
  struct fd3d_strips *s = x->s;
  struct fd3d_layer *ly = s->ly[k];
  int ns, nys, nxs, p0, q0, p, q, c, c2, R, cell, best, d, dmin;
  double mx;
  ns = ly->ns;
  nys = ly->nys;
  nxs = ly->nxs;
  best = -1;
  dmin = 1 << 30;
  for(p = 0; p < nxs; p++)                       /* the active cell nearest the centre */
    for(q = 0; q < nys; q++)
      if(s->active[k][p*nys + q]){
        d = abs(2*p - nxs) + abs(2*q - nys);
        if(d < dmin){
          dmin = d;
          best = p*nys + q;
        }
      }
  if(best < 0)
    return 0;
  p0 = best/nys;
  q0 = best%nys;
  R = 0;
  for(c = 0; c < 3; c++){
    memset(v, 0, sizeof(double)*3*ns);
    v[(size_t)c*ns + best] = 1.0;
    fd3d_surf_A(ly, x->nl, x->hw, x->Es, v, out, x->S3[k], x->P3[k]);
    mx = 0.0;
    for(cell = 0; cell < 3*ns; cell++)
      if(fabs(out[cell]) > mx)
        mx = fabs(out[cell]);
    for(c2 = 0; c2 < 3; c2++)
      for(cell = 0; cell < ns; cell++)
        if(fabs(out[(size_t)c2*ns + cell]) > 1e-13*mx){
          p = cell/nys;
          q = cell%nys;
          if(abs(p - p0) > R)
            R = abs(p - p0);
          if(abs(q - q0) > R)
            R = abs(q - q0);
        }
  }
  return R;
}
/* probe pass: pass 0 finds the band widths, pass 1 fills the band storage */
static void strips_bj_probe(struct strips_ctx *x, int k, const int *bmap, int pass, double *v, double *out)
{
  struct fd3d_strips *s = x->s;
  struct fd3d_layer *ly = s->ly[k];
  int ns, nys, nxs, R, S, c, c2, a, b, p, q, p2, q2, br, bc, kl, ku, ld, cell, cell2;
  double val;
  ns = ly->ns;
  nys = ly->nys;
  nxs = ly->nxs;
  R = s->bR[k];
  S = 2*R + 1;
  kl = s->bkl[k];
  ku = kl;
  ld = 2*kl + ku + 1;
  for(c = 0; c < 3; c++)
    for(a = 0; a < S; a++)
      for(b = 0; b < S; b++){
        memset(v, 0, sizeof(double)*3*ns);
        for(p = a; p < nxs; p += S)
          for(q = b; q < nys; q += S)
            if(s->active[k][p*nys + q])
              v[(size_t)c*ns + p*nys + q] = 1.0;
        fd3d_surf_A(ly, x->nl, x->hw, x->Es, v, out, x->S3[k], x->P3[k]);
        for(p = a; p < nxs; p += S)
          for(q = b; q < nys; q += S){
            cell = p*nys + q;
            if(!s->active[k][cell])
              continue;
            bc = bmap[(size_t)c*ns + cell];
            for(p2 = p - R; p2 <= p + R; p2++){
              if(p2 < 0 || p2 >= nxs)
                continue;
              for(q2 = q - R; q2 <= q + R; q2++){
                if(q2 < 0 || q2 >= nys)
                  continue;
                cell2 = p2*nys + q2;
                if(!s->active[k][cell2])
                  continue;
                for(c2 = 0; c2 < 3; c2++){
                  val = out[(size_t)c2*ns + cell2];
                  br = bmap[(size_t)c2*ns + cell2];
                  if(val == 0.0)
                    continue;
                  if(pass == 0){
                    if(abs(br - bc) > s->bkl[k])
                      s->bkl[k] = abs(br - bc);
                  }else
                    s->bab[k][(size_t)bc*ld + (kl + ku + br - bc)] = val;
                }
              }
            }
          }
      }
}
/* the band block-Jacobi preconditioner (H8): per strip the band of A around the diagonal in
   along-strike order, factorised by dgbtrf */
static void strips_bj_setup(struct strips_ctx *x)
{
  struct fd3d_strips *s = x->s;
  struct fd3d_layer *ly;
  int k, ns, nys, nxs, p, q, c, n, ld, info, kl, ku;
  int *bmap;
  double *v, *out;
  for(k = 0; k < s->nf; k++){
    if(s->bab[k])
      continue;
    ly = s->ly[k];
    ns = ly->ns;
    nys = ly->nys;
    nxs = ly->nxs;
    bmap = malloc(sizeof(int)*3*(size_t)ns);
    s->bpos[k] = malloc(sizeof(int)*3*(size_t)ns);
    for(c = 0; c < 3*ns; c++)
      bmap[c] = -1;
    n = 0;
    for(p = 0; p < nxs; p++)
      for(q = 0; q < nys; q++)
        if(s->active[k][p*nys + q])
          for(c = 0; c < 3; c++){
            bmap[(size_t)c*ns + p*nys + q] = n;
            s->bpos[k][n] = c*ns + p*nys + q;
            n++;
          }
    s->bn[k] = n;
    v = malloc(sizeof(double)*3*(size_t)ns);
    out = malloc(sizeof(double)*3*(size_t)ns);
    s->bR[k] = strips_reach(x, k, v, out);
    s->bkl[k] = 0;
    strips_bj_probe(x, k, bmap, 0, v, out);
    kl = s->bkl[k];
    ku = kl;
    ld = 2*kl + ku + 1;
    s->bab[k] = calloc((size_t)ld*(n > 0 ? n : 1), sizeof(double));
    s->bpiv[k] = malloc(sizeof(int)*(n > 0 ? n : 1));
    strips_bj_probe(x, k, bmap, 1, v, out);
    dgbtrf_(&n, &n, &kl, &ku, s->bab[k], &ld, s->bpiv[k], &info);
    if(info != 0)
      fprintf(stderr, "fd3d_strips: strip %d band operator singular (dgbtrf %d)\n", k, info);
    if(fd_opt.strips_diag)
      fprintf(stderr, "fd3d_strips: strip %d: %d unknowns, reach %d cells, band %d, %.1f MB\n", k, n, s->bR[k], kl, 8e-6*ld*(double)n);
    free(bmap);
    free(v);
    free(out);
  }
}
/* apply the band block-Jacobi preconditioner (dgbtrs per strip) */
static void strips_P(struct strips_ctx *x, const double *r, double *z)
{
  struct fd3d_strips *s = x->s;
  int k, i, n, kl, ku, ld, one, info;
  char tr;
  double *b;
  if(s->solver == 2){
    strips_bj_setup(x);
    memset(z, 0, sizeof(double)*x->off[s->nf]);
    one = 1;
    tr = 'N';
    for(k = 0; k < s->nf; k++){
      n = s->bn[k];
      kl = s->bkl[k];
      ku = kl;
      ld = 2*kl + ku + 1;
      b = malloc(sizeof(double)*(n > 0 ? n : 1));
      for(i = 0; i < n; i++)
        b[i] = r[x->off[k] + s->bpos[k][i]];
      dgbtrs_(&tr, &n, &kl, &ku, &one, s->bab[k], &ld, s->bpiv[k], b, &n, &info, 1);
      for(i = 0; i < n; i++)
        z[x->off[k] + s->bpos[k][i]] = b[i];
      free(b);
    }
    return;
  }
  for(k = 0; k < s->nf; k++){
    fd3d_surf_precond_setup(s->ly[k], x->nl, x->hw, x->Es);
    fd3d_surf_precond(s->ly[k], r + x->off[k], z + x->off[k], x->S3[k]);
  }
  strips_mask(x, z);
}
/* direct solve of the joint strip system (fd_plan.md H6 step 4): the first-lag operator over
   the active cells does not change in time, so it is assembled once (columns from strips_A on
   unit vectors) and LU-factorised (dgetrf); each solve is then exact. The GMRES path below,
   preconditioned per strip, converged slowly where the partition cuts strips obliquely (355
   iterations per step at 30 degrees against 15 with a shared strike). -fd_strips_solver circ keeps
   GMRES. Dense: (3 active cells)^2 doubles; fine for test sizes, not for production strips. */
/* MPI (fd_plan.md H7): every rank evaluates the columns with the dense parts on its own rows,
   keeps those rows (row major), and one gather gives each rank the whole operator, entry for
   entry as on one rank, so that the factors are identical on all ranks */
static void strips_assemble_mpi(struct strips_ctx *x, double *e, double *col)
{
  struct fd3d_strips *s = x->s;
  int na, P, rk, i, j, k, c, r, u, cell;
  int *aown, *cnt, *dsp;
  double *blk;
  size_t nown, tot;
  na = s->na;
  P = s->mpi_size;
  rk = s->mpi_rank;
  aown = malloc(sizeof(int)*(na > 0 ? na : 1));
  cnt = calloc(P, sizeof(int));
  dsp = calloc(P, sizeof(int));
  for(i = 0; i < na; i++){
    k = 0;
    while(k + 1 < s->nf && s->aidx[i] >= x->off[k + 1])
      k++;
    cell = (s->aidx[i] - x->off[k]) % s->ly[k]->ns;
    aown[i] = s->sown[k][cell];
    cnt[aown[i]]++;
  }
  tot = (size_t)na*na;
  if(tot > 2147483647u)
    fprintf(stderr, "fd3d_strips: the strip operator (%d unknowns) is too large for the gather\n", na);
  u = 0;
  for(r = 0; r < P; r++){
    dsp[r] = u*na;
    u += cnt[r];
    cnt[r] *= na;
  }
  nown = (size_t)cnt[rk]/(na > 0 ? na : 1);
  blk = malloc(sizeof(double)*(tot > 0 ? tot : 1));
  for(j = 0; j < na; j++){
    e[s->aidx[j]] = 1.0;
    strips_A_g(x, e, col, 0);
    u = 0;
    for(i = 0; i < na; i++)
      if(aown[i] == rk){
        blk[(size_t)dsp[rk] + (size_t)u*na + j] = col[s->aidx[i]];
        u++;
      }
    e[s->aidx[j]] = 0.0;
  }
  (void)nown;
#ifdef FD3D_MPI
  MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, blk, cnt, dsp, MPI_DOUBLE, s->comm);
#endif
  for(r = 0; r < P; r++){
    u = 0;
    for(i = 0; i < na; i++)
      if(aown[i] == r){
        for(c = 0; c < na; c++)
          s->lu[(size_t)c*na + i] = blk[(size_t)dsp[r] + (size_t)u*na + c];   /* column major */
        u++;
      }
  }
  free(blk);
  free(aown);
  free(cnt);
  free(dsp);
}
extern void dgetrf_(int *m, int *n, double *a, int *lda, int *ipiv, int *info);
/* the trailing size_t is the hidden length of the character argument (gfortran ABI) */
extern void dgetrs_(char *tr, int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info, size_t ltr);
/* the strip solve by dense LU of A (small systems, up to FD3D_STRIPS_LU_MAX active unknowns) */
static int strips_direct(struct strips_ctx *x, const double *rhs, double *V)
{
  struct fd3d_strips *s = x->s;
  int n = x->off[s->nf], i, j, k, c, info, one = 1;
  char tr = 'N';
  double *e;
  double *col;
  int na;
  int ns;
  double *b;
  if(!s->lu){
    e = calloc(n, sizeof(double));
    col = malloc(sizeof(double)*n);
    na = 0;
    s->aidx = malloc(sizeof(int)*n);
    for(k = 0; k < s->nf; k++){
      ns = s->ly[k]->ns;
      for(c = 0; c < 3; c++)
        for(i = 0; i < ns; i++)
          if(s->active[k][i])
            s->aidx[na++] = x->off[k] + c*ns + i;
    }
    s->na = na;
    s->lu = malloc(sizeof(double)*(size_t)na*na);
    s->lpiv = malloc(sizeof(int)*na);
    if(s->mpi_size <= 1 || s->nf < 2){
      for(j = 0; j < na; j++){
        e[s->aidx[j]] = 1.0;
        strips_A(x, e, col);
        for(i = 0; i < na; i++)
          s->lu[(size_t)j*na + i] = col[s->aidx[i]];          /* column major */
        e[s->aidx[j]] = 0.0;
      }
    }else
      strips_assemble_mpi(x, e, col);
    dgetrf_(&na, &na, s->lu, &na, s->lpiv, &info);
    free(e);
    free(col);
    if(info != 0){
      fprintf(stderr, "fd3d_strips: the strip operator is singular (dgetrf %d)\n", info);
    }
  }
  {
    na = s->na;
    b = malloc(sizeof(double)*na);
    for(i = 0; i < na; i++)
      b[i] = rhs[s->aidx[i]];
    dgetrs_(&tr, &na, &one, s->lu, &na, s->lpiv, b, &na, &info, 1);
    memset(V, 0, sizeof(double)*n);
    for(i = 0; i < na; i++)
      V[s->aidx[i]] = b[i];
    free(b);
  }
  return 1;
}
/* the strips' operator in the form fd3d_gmres calls (ctx: a struct strips_ctx) */
static void strips_op(void *ctx, const double *v, double *out)
{
  strips_A((struct strips_ctx *)ctx, v, out);
}
/* their preconditioner */
static void strips_pre(void *ctx, const double *v, double *out)
{
  strips_P((struct strips_ctx *)ctx, v, out);
}
/* zeroes the inactive cells, which are not unknowns */
static void strips_msk(void *ctx, double *v)
{
  strips_mask((struct strips_ctx *)ctx, v);
}
/* the joint strip system: direct (solver 0) or GMRES; returns the number of iterations */
static int strips_solve(struct strips_ctx *x, const double *rhs, double *V)
{
  int it;
  x->s->n_solves++;
  if(x->s->solver == 0)
    return strips_direct(x, rhs, V);
  it = fd3d_gmres(x->off[x->s->nf], (void *)x, strips_op, strips_pre, strips_msk, rhs, V);
  x->s->n_gmres += it;
  return it;
}

/* one fine step of several faults with per-fault strips: fault solves and the strips' zero-traction
   solve alternate to convergence (as fd3d_msurf_step) */
int fd3d_strips_step(struct fd3d_strips *s, double **load)
{
  const struct fd3d_tab *t = s->f[0]->t;
  int nf = s->nf, i, l, it, c, r, k, q, j, itot = 0, nl = s->f[0]->nl, nst = 0;
  double dt = t->dt, hw = nl ? 0.5 : 1.0;
  struct strips_ctx X;
  double *Hx[FD3D_MULTI_MAX], *Hn[FD3D_MULTI_MAX], *Kx[FD3D_MULTI_MAX], *Kn[FD3D_MULTI_MAX], *Vp[FD3D_MULTI_MAX], *thb[FD3D_MULTI_MAX], *Hs[FD3D_MULTI_MAX];
  double _Complex *Xf[FD3D_MULTI_MAX], *Yf[FD3D_MULTI_MAX], *Ys[FD3D_MULTI_MAX], *Xs[FD3D_MULTI_MAX];
  double *V, *rhs;
  long lmaxd = s->hk;
  int lav;
  double * dl[8];
  struct fd3d_layer *ly;
  int N;
  int nz;
  int nys;
  size_t Mh;
  size_t Q;
  int ns;
  size_t nfs;
  size_t mm;
  int lmax;
  int slot;
  _Complex double *Yt;
  _Complex double *Yt2;
  struct fd3d_dtab *a;
  struct fd3d_dtab *b;
  struct fd3d_dtab *d;
  int nsk;
  int Nk;
  struct fd3d_mpair *cp;
  double sg;
  double sn;
  int nr;
  int nsr;
  double sum_s;
  double sum_n;
  double ch;
  double vm;
  struct fd3d *f;
  double *Hf;
  double *tnc;
  double *hsx;
  double * dend[8];
  double *o;
  int nq;
  double *Vn;
  double *tmpf;
  double *vmf;
  double *vms;
  int i0;
  int i1;
  memset(&X, 0, sizeof(X));
  X.s = s;
  X.nl = nl;
  X.hw = hw;
  X.Es[0] = X.Es[1] = 0.5*t->rho*t->cT;
  X.Es[2] = 0.5*t->rho*t->cL;
  for(k = 0; k < nf; k++){
    X.off[k] = nst;
    nst += 3*s->ly[k]->ns;
  }
  X.off[nf] = nst;
  V = malloc(sizeof(double)*nst);
  rhs = malloc(sizeof(double)*nst);
  if(s->mx && s->mx->static_fn){
    for(k = 0; k < nf; k++){
      if(!s->mx->sbuf[k])
        s->mx->sbuf[k] = malloc(sizeof(double)*s->f[k]->N);
      dl[k] = s->f[k]->delta;
    }
    s->mx->static_fn(s->mx->static_ctx, dl, s->mx->sbuf);
    for(k = 0; k < nf; k++){
      s->mx->slot[k].m = s->mx;
      s->mx->slot[k].p = k;
      s->f[k]->static_fn = fd3d_multi_sbuf_out;
      s->f[k]->static_ctx = &s->mx->slot[k];
    }
  }
  for(k = 0; k < nf; k++){
    ly = s->ly[k];
    N = s->f[k]->N;
    nz = ly->nz;
    nys = ly->nys;
    Mh = ly->Mh;
    Q = Mh*nys;
    fd3d_step_begin(s->f[k], load ? load[k] : NULL);
    Hx[k] = calloc(N, sizeof(double));
    Hn[k] = calloc(N, sizeof(double));
    Kx[k] = calloc(N, sizeof(double));
    Kn[k] = calloc(N, sizeof(double));
    Vp[k] = malloc(sizeof(double)*N);
    thb[k] = (s->f[k]->law == 1) ? malloc(sizeof(double)*N) : NULL;
    Xf[k] = malloc(sizeof(double _Complex)*Mh*nz);
    Yf[k] = calloc(2*Mh*nz, sizeof(double _Complex));
    Ys[k] = calloc(3*Q, sizeof(double _Complex));
    Xs[k] = malloc(sizeof(double _Complex)*Q);
    X.S3[k] = malloc(sizeof(double _Complex)*3*Q);
    X.P3[k] = malloc(sizeof(double _Complex)*3*Q);
    Hs[k] = calloc(3*ly->ns, sizeof(double));
    memcpy(ly->Vold3, ly->V3, sizeof(double)*3*ly->ns);
  }
  /* ---- known parts (as fd3d_msurf_step, per strip with its own fault; plus the dense couplings) ---- */
  for(k = 0; k < nf; k++){
    ly = s->ly[k];
    ns = ly->ns;
    nys = ly->nys;
    nz = ly->nz;
    Mh = ly->Mh;
    Q = Mh*nys;
    nfs = (size_t)nys*nz;
    lmax = ly->L < ly->nhist + 1 ? ly->L : ly->nhist + 1;
    for(c = 0; c < 3; c++)
      fd3d_layer_rows_hat(ly, ly->delta3 + (size_t)c*ns, X.S3[k] + (size_t)c*Q);
    fd3d_surf_apply_rows(ly, 1, 0, X.S3[k], 1.0, Ys[k]);
    fd3d_fault_rows_hat(ly, s->f[k]->delta, Xf[k]);
    for(r = 0; r < 3; r++)
      fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][1], Xf[k], Ys[k] + (size_t)r*Mh*nys);
    for(c = 0; c < 3; c++){
      fd3d_layer_rows_hat(ly, ly->delta3 + (size_t)c*ns, Xs[k]);
      if(!s->f[k]->static_fn)
        fd3d_lxp_apply(ly, nz, nys, ly->Tsf[0][c][1], Xs[k], Yf[k]);
      if(!s->static_n_fn)
        fd3d_lxp_apply(ly, nz, nys, ly->Tsf[1][c][1], Xs[k], Yf[k] + Mh*nz);
    }
    for(l = 2; l <= lmax; l++){
      slot = (ly->hk - (l - 1) + 2*ly->L) % ly->L;
      fd3d_surf_apply_rows(ly, 0, l - 1, ly->hsx3 + (size_t)slot*3*Q, 1.0, Ys[k]);
      for(r = 0; r < 3; r++)
        fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][0] + (size_t)(l - 1)*ly->nk*nfs, ly->hfx + (size_t)slot*Mh*nz, Ys[k] + (size_t)r*Mh*nys);
      for(c = 0; c < 3; c++)
        for(r = 0; r < 2; r++)
          fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][0] + (size_t)(l - 1)*ly->nk*nfs, ly->hsx3 + ((size_t)slot*3 + c)*Mh*nys, Yf[k] + (size_t)r*Mh*nz);
    }
    if(nl){
      Yt = calloc(3*Q, sizeof(double _Complex));
      Yt2 = calloc(2*Mh*nz, sizeof(double _Complex));
      fd3d_fault_rows_hat(ly, s->f[k]->Vold, Xf[k]);
      for(r = 0; r < 3; r++)
        fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][2], Xf[k], Yt + (size_t)r*Mh*nys);
      for(mm = 0; mm < 3*Q; mm++)
        Ys[k][mm] += 0.5*Yt[mm];
      for(c = 0; c < 3; c++){
        fd3d_layer_rows_hat(ly, ly->Vold3 + (size_t)c*ns, Xs[k]);
        for(r = 0; r < 2; r++)
          fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs[k], Yt2 + (size_t)r*Mh*nz);
      }
      for(mm = 0; mm < 2*Mh*nz; mm++)
        Yf[k][mm] += 0.5*Yt2[mm];
      for(c = 0; c < 3; c++)
        fd3d_layer_rows_hat(ly, ly->Vold3 + (size_t)c*ns, X.S3[k] + (size_t)c*Q);
      fd3d_surf_apply_rows(ly, 2, 0, X.S3[k], 0.5, Ys[k]);
      free(Yt);
      free(Yt2);
    }
    fd3d_surf_reduce(ly, Yf[k], 2*Mh*nz);
    fd3d_lx_inv(ly, nz, Yf[k], ly->nx, ly->m, 1.0, Hx[k]);
    fd3d_lx_inv(ly, nz, Yf[k] + Mh*nz, ly->nx, ly->m, 1.0, Hn[k]);
    fd3d_surf_reduce(ly, Ys[k], 3*Q);
    for(c = 0; c < 3; c++){
      fd3d_lx_inv(ly, nys, Ys[k] + (size_t)c*Q, ly->nxs, 1, 1.0, Hs[k] + (size_t)c*ns);
      if(nl)
        for(i = 0; i < ns; i++)
          Hs[k][(size_t)c*ns + i] += 0.5*X.Es[c]*ly->Vold3[(size_t)c*ns + i];
    }
  }
  /* dense: other faults and strips -> strip k; other strips -> fault k (statics, lags >= 2, NL half) */
  if(nf > 1)
    for(q = 0; q < nf; q++){                    /* gate 2: prefix moments of the histories */
      lav = (int)(lmaxd + 1 < s->L ? lmaxd + 1 : s->L);
      fd3d_dpref_build(&s->pf[q], s->fring[q], s->Lb, s->hk, s->f[q]->N, s->L, lav);
      fd3d_dpref_build(&s->ps[q], s->sring[q], s->Lb, s->hk, 3*s->ly[q]->ns, s->L, lav);
    }
  for(k = 0; k < nf; k++)
    for(q = 0; q < nf; q++){
      a = &s->fs[q][k];
      b = &s->ss[q][k];
      d = &s->sf[q][k];
      nsk = 3*s->ly[k]->ns;
      Nk = s->f[k]->N;
      if(q == k)
        continue;
      fd3d_dtab_mv(a, a->Ks, s->f[q]->delta, 1.0, 0, nsk, Hs[k]);
      fd3d_dtab_mv(b, b->Ks, s->ly[q]->delta3, 1.0, 0, nsk, Hs[k]);
      if(!s->f[k]->static_fn)
        fd3d_dtab_mv(d, d->Ks, s->ly[q]->delta3, 1.0, 0, Nk, Kx[k]);
      if(!s->static_n_fn)
        fd3d_dtab_mv(d, d->Ks, s->ly[q]->delta3, 1.0, Nk, 2*Nk, Kn[k]);
      fd3d_dtab_hist(a, &s->pf[q], 0, nsk, Hs[k]);   /* lags >= 2 (own rows) */
      fd3d_dtab_hist(b, &s->ps[q], 0, nsk, Hs[k]);
      fd3d_dtab_hist(d, &s->ps[q], 0, Nk, Kx[k]);
      fd3d_dtab_hist(d, &s->ps[q], Nk, 2*Nk, Kn[k]);
      if(nl){
        fd3d_dtab_mv(a, a->K1, s->f[q]->Vold, 0.5, 0, nsk, Hs[k]);
        fd3d_dtab_mv(b, b->K1, s->ly[q]->Vold3, 0.5, 0, nsk, Hs[k]);
        fd3d_dtab_mv(d, d->K1, s->ly[q]->Vold3, 0.5, 0, Nk, Kx[k]);
        fd3d_dtab_mv(d, d->K1, s->ly[q]->Vold3, 0.5, Nk, 2*Nk, Kn[k]);
      }
      (void)nsk;
    }
  /* fault <- fault (as fd3d_msurf_step) */
  if(s->mx)
    fd3d_multi_prefix(s->mx);
  if(s->mx)
    for(k = 0; k < nf; k++)
      for(q = 0; q < nf; q++){
        cp = &s->mx->c[q][k];
        sg = s->fsg[k]*s->fsg[q];
        sn = s->fsg[q];
        nr = s->f[k]->N;
        nsr = cp->ns;
        if(k == q)
          continue;
        fd3d_multi_rows(s->mx, k, &i0, &i1);           /* MPI: own rows, gathered below */
        (void)nr;
        if(!s->mx->static_fn)
          for(i = i0; i < i1; i++){
            sum_s = 0.0;
            sum_n = 0.0;
            for(j = 0; j < nsr; j++){
              sum_s += cp->Ks[(size_t)(i - i0)*nsr + j]*s->f[q]->delta[j];
              sum_n += cp->Kn[(size_t)(i - i0)*nsr + j]*s->f[q]->delta[j];
            }
            Kx[k][i] += sg*sum_s;
            Kn[k][i] += sn*sum_n;
          }
        fd3d_mx_hist(s->mx, k, q, sg, sn, Kx[k], Kn[k]);   /* lags >= 2 (own rows; gate 2) */
        if(nl && cp->has_k1)
          for(i = i0; i < i1; i++){
            sum_s = 0.0;
            sum_n = 0.0;
            for(j = 0; j < nsr; j++){
              sum_s += cp->K1s[(size_t)(i - i0)*nsr + j]*s->f[q]->Vold[j];
              sum_n += cp->K1n[(size_t)(i - i0)*nsr + j]*s->f[q]->Vold[j];
            }
            Kx[k][i] += 0.5*sg*sum_s;
            Kn[k][i] += 0.5*sn*sum_n;
          }
      }
  if(nf > 1)
    for(k = 0; k < nf; k++){                   /* MPI: the known parts from the owners of their rows */
      strips_sgather(s, k, Hs[k]);
      strips_fgather(s, k, Kx[k]);
      strips_fgather(s, k, Kn[k]);
    }
  /* ---- iterate faults and strips ---- */
  for(k = 0; k < nf; k++){
    memcpy(V + X.off[k], s->ly[k]->Vold3, sizeof(double)*3*s->ly[k]->ns);
    s->f[k]->thnew = thb[k];
  }
  for(it = 0; it < 200; it++){
    ch = 0.0;
    vm = 1e-30;
    for(k = 0; k < nf; k++){
      f = s->f[k];
      ly = s->ly[k];
      N = f->N;
      nz = ly->nz;
      nys = ly->nys;
      ns = ly->ns;
      Mh = ly->Mh;
      Hf = malloc(sizeof(double)*N);
      tnc = calloc(N, sizeof(double));
      hsx = calloc(2*N, sizeof(double));
      memset(Yf[k], 0, sizeof(double _Complex)*2*Mh*nz);
      for(c = 0; c < 3; c++){
        fd3d_layer_rows_hat(ly, V + X.off[k] + (size_t)c*ns, Xs[k]);
        for(r = 0; r < 2; r++)
          fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs[k], Yf[k] + (size_t)r*Mh*nz);
      }
      fd3d_surf_reduce(ly, Yf[k], 2*Mh*nz);
      for(i = 0; i < N; i++)
        Hf[i] = Hx[k][i] + Kx[k][i];
      fd3d_lx_inv(ly, nz, Yf[k], ly->nx, ly->m, hw, Hf);
      memcpy(ly->tn, Hn[k], sizeof(double)*N);
      fd3d_lx_inv(ly, nz, Yf[k] + Mh*nz, ly->nx, ly->m, hw, ly->tn);
      for(i = 0; i < N; i++)
        ly->tn[i] += Kn[k][i];
      for(q = 0; q < nf; q++)
        if(q != k){               /* the current step's other strips -> fault k */
          d = &s->sf[q][k];
          fd3d_dtab_mv(d, d->K1, V + X.off[q], hw, 0, N, hsx);
          fd3d_dtab_mv(d, d->K1, V + X.off[q], hw, N, 2*N, hsx + N);
        }
      for(i = 0; i < N; i++){
        Hf[i] += hsx[i];
        tnc[i] += hsx[N + i];
      }
      if(s->mx)
        for(q = 0; q < nf; q++){
          cp = &s->mx->c[q][k];
          if(q == k || !cp->has_k1)
            continue;
          fd3d_multi_rows(s->mx, k, &i0, &i1);
          for(i = i0; i < i1; i++){
            sum_s = 0.0;
            sum_n = 0.0;
            for(j = 0; j < cp->ns; j++){
              sum_s += cp->K1s[(size_t)(i - i0)*cp->ns + j]*s->f[q]->V[j];
              sum_n += cp->K1n[(size_t)(i - i0)*cp->ns + j]*s->f[q]->V[j];
            }
            Hf[i] += hw*s->fsg[k]*s->fsg[q]*sum_s;
            tnc[i] += hw*s->fsg[q]*sum_n;
          }
        }
      if(nf > 1){                                /* MPI: own rows above, gathered */
        strips_fgather(s, k, Hf);
        strips_fgather(s, k, tnc);
      }
      for(i = 0; i < N; i++)
        ly->tn[i] += tnc[i];
      if(s->static_n_fn){
        o = malloc(sizeof(double)*N);
        for(q = 0; q < nf; q++){
          nq = s->f[q]->N;
          dend[q] = malloc(sizeof(double)*nq);
          for(i = 0; i < nq; i++)
            dend[q][i] = s->f[q]->delta[i] + (nl ? 0.5*dt*(s->f[q]->Vold[i] + s->f[q]->V[i]) : dt*s->f[q]->V[i]);
        }
        s->static_n_fn(s->static_n_ctx, k, dend, o);
        for(i = 0; i < N; i++)
          ly->tn[i] += o[i];
        for(q = 0; q < nf; q++)
          free(dend[q]);
        free(o);
      }
      if(ly->normal_coupling)
        for(i = 0; i < N; i++){
          f->sigma[i] = ly->sig0[i] - ly->tn[i];
          if(f->sigma[i] < 0.0)
            f->sigma[i] = 0.0;
        }
      memcpy(Vp[k], f->V, sizeof(double)*N);
      itot += fd3d_step_solve_g(f, Hf, it > 0 ? Vp[k] : NULL, NULL);
      free(Hf);
      free(tnc);
      free(hsx);
    }
    /* strips: zero traction, jointly */
    for(k = 0; k < nf; k++){
      ly = s->ly[k];
      nys = ly->nys;
      ns = ly->ns;
      Mh = ly->Mh;
      Q = Mh*nys;
      memset(Ys[k], 0, sizeof(double _Complex)*3*Q);
      fd3d_fault_rows_hat(ly, s->f[k]->V, Xf[k]);
      for(r = 0; r < 3; r++)
        fd3d_lxp_apply(ly, nys, ly->nz, ly->Tfs[r][2], Xf[k], Ys[k] + (size_t)r*Mh*nys);
      fd3d_surf_reduce(ly, Ys[k], 3*Q);
      for(i = 0; i < 3*ns; i++)
        rhs[X.off[k] + i] = -Hs[k][i];
      for(c = 0; c < 3; c++)
        fd3d_lx_inv(ly, nys, Ys[k] + (size_t)c*Q, ly->nxs, 1, -hw, rhs + X.off[k] + (size_t)c*ns);
      for(q = 0; q < nf; q++)
        if(q != k)
          fd3d_dtab_mv(&s->fs[q][k], s->fs[q][k].K1, s->f[q]->V, -hw, 0, 3*s->ly[k]->ns, rhs + X.off[k]);
      if(nf > 1)
        strips_sgather(s, k, rhs + X.off[k]);
    }
    {
      Vn = malloc(sizeof(double)*nst);
      memcpy(Vn, V, sizeof(double)*nst);
      s->n_inner += strips_solve(&X, rhs, Vn);
      for(i = 0; i < nst; i++){
        if(fabs(Vn[i] - V[i]) > ch)
          ch = fabs(Vn[i] - V[i]);
        if(fabs(Vn[i]) > vm)
          vm = fabs(Vn[i]);
      }
      memcpy(V, Vn, sizeof(double)*nst);
      free(Vn);
    }
    for(k = 0; k < nf; k++)
      for(i = 0; i < s->f[k]->N; i++){
        if(fabs(s->f[k]->V[i] - Vp[k][i]) > ch)
          ch = fabs(s->f[k]->V[i] - Vp[k][i]);
        if(fabs(s->f[k]->V[i]) > vm)
          vm = fabs(s->f[k]->V[i]);
      }
    if(it > 0 && ch <= 1e-12*vm)
      break;
  }
  s->last_iters = it + 1;
  s->n_outer += it + 1;
  s->n_steps++;
  for(k = 0; k < nf; k++){
    memcpy(s->ly[k]->V3, V + X.off[k], sizeof(double)*3*s->ly[k]->ns);
    s->f[k]->thnew = NULL;
    if(thb[k]){
      memcpy(s->f[k]->theta, thb[k], sizeof(double)*s->f[k]->N);
      free(thb[k]);
    }
  }
  /* ---- finish: faults' known parts, rings, fd3d_step_end ---- */
  for(k = 0; k < nf; k++){
    f = s->f[k];
    ly = s->ly[k];
    N = f->N;
    nz = ly->nz;
    nys = ly->nys;
    ns = ly->ns;
    slot = ly->hk % ly->L;
    Mh = ly->Mh;
    tmpf = calloc(N, sizeof(double));
    vmf = malloc(sizeof(double)*N);
    vms = malloc(sizeof(double)*3*ns);
    for(i = 0; i < 3*ns; i++){
      vms[i] = nl ? 0.5*(ly->Vold3[i] + ly->V3[i]) : ly->V3[i];
      ly->delta3[i] += vms[i]*dt;
    }
    for(c = 0; c < 3; c++)
      fd3d_layer_rows_hat(ly, vms + (size_t)c*ns, ly->hsx3 + ((size_t)slot*3 + c)*Mh*nys);
    memcpy(s->sring[k] + (size_t)(s->hk % s->Lb)*3*ns, vms, sizeof(double)*3*ns);
    memset(Yf[k], 0, sizeof(double _Complex)*2*Mh*nz);
    for(c = 0; c < 3; c++){
      fd3d_layer_rows_hat(ly, ly->V3 + (size_t)c*ns, Xs[k]);
      for(r = 0; r < 2; r++)
        fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs[k], Yf[k] + (size_t)r*Mh*nz);
    }
    fd3d_surf_reduce(ly, Yf[k], 2*Mh*nz);
    fd3d_lx_inv(ly, nz, Yf[k], ly->nx, ly->m, hw, tmpf);
    for(i = 0; i < N; i++)
      f->H[i] += Hx[k][i] + Kx[k][i] + tmpf[i];
    for(q = 0; q < nf; q++)
      if(q != k)
        fd3d_dtab_mv(&s->sf[q][k], s->sf[q][k].K1, s->ly[q]->V3, hw, 0, N, f->H);
    if(s->mx)
      for(q = 0; q < nf; q++){
        cp = &s->mx->c[q][k];
        if(q == k || !cp->has_k1)
          continue;
        fd3d_multi_rows(s->mx, k, &i0, &i1);
        for(i = i0; i < i1; i++){
          sum_s = 0.0;
          for(j = 0; j < cp->ns; j++)
            sum_s += cp->K1s[(size_t)(i - i0)*cp->ns + j]*s->f[q]->V[j];
          f->H[i] += hw*s->fsg[k]*s->fsg[q]*sum_s;
        }
      }
    if(nf > 1)
      strips_fgather(s, k, f->H);
    for(i = 0; i < N; i++)
      vmf[i] = nl ? 0.5*(f->Vold[i] + f->V[i]) : f->V[i];
    fd3d_fault_rows_hat(ly, vmf, ly->hfx + (size_t)slot*Mh*nz);
    memcpy(s->fring[k] + (size_t)(s->hk % s->Lb)*N, vmf, sizeof(double)*N);
    if(s->mx)
      memcpy(s->mx->ring[k] + (size_t)(s->mx->hk % s->mx->Lb)*N, vmf, sizeof(double)*N);
    ly->hk = (ly->hk + 1) % ly->L;
    if(ly->nhist < ly->L)
      ly->nhist++;
    free(tmpf);
    free(vmf);
    free(vms);
  }
  s->hk++;
  if(s->mx)
    s->mx->hk++;
  for(k = 0; k < nf; k++){
    f = s->f[k];
    ly = s->ly[k];
    fd3d_step_end(f);
    if(ly->normal_coupling)
      for(i = 0; i < f->N; i++){
        f->sigma[i] = ly->sig0[i] - ly->tn[i];
        if(f->sigma[i] < 0.0)
          f->sigma[i] = 0.0;
      }
    free(Hx[k]);
    free(Hn[k]);
    free(Kx[k]);
    free(Kn[k]);
    free(Vp[k]);
    free(Xf[k]);
    free(Yf[k]);
    free(Ys[k]);
    free(Xs[k]);
    free(X.S3[k]);
    free(X.P3[k]);
    free(Hs[k]);
  }
  free(V);
  free(rhs);
  return itot;
}




/* tests (fd_plan.md H7): the faults' state and other vectors in exact hexadecimal form, for byte
   comparisons between runs on different numbers of ranks */
void fd3d_dump_state(const char *fn, const char *mode, int nf, struct fd3d **f)
{
  FILE *o;
  int k, i;
  o = fopen(fn, mode);
  if(!o)
    return;
  for(k = 0; k < nf; k++)
    for(i = 0; i < f[k]->N; i++)
      fprintf(o, "f %d %d %a %a %a %a\n", k, i, f[k]->V[i], f[k]->delta[i], f[k]->tau[i], f[k]->sigma[i]);
  fclose(o);
}
/* append a vector in exact (hexadecimal) form to a dump file (byte comparisons in the tests) */
void fd3d_dump_vec(const char *fn, const char *tag, int n, const double *v)
{
  FILE *o;
  int i;
  o = fopen(fn, "a");
  if(!o)
    return;
  for(i = 0; i < n; i++)
    fprintf(o, "%s %d %a\n", tag, i, v[i]);
  fclose(o);
}
