/* 3-D fully dynamic extension, two parallel planes (stepovers); see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- two parallel planes (stepovers), fd_plan.md P1 ---------------- */

/* cross tables from plane q to plane p (normal offset x3 of the receiver plane from the
   source plane): shear traction along the slip and normal traction (tension positive), split
   by kx rows and built over lags in blocks as the self tables */
static void cross_build(struct fd3d_tab *t, double x3, int comp, fd3d_cplx **Wsh, fd3d_cplx **Wno,
    double _Complex **Ksh, double _Complex **Kno, double *k1max, double **ks_off_out)
{
  size_t jm;
  int nx = t->nx, nz = t->nz, ox = 2*nx - 1, oz = 2*nz - 1, i, j, l, r, P = t->mpi_size, which;
  double a = 0.5*t->dx, dt = t->dt, T1, T2, rmax, s[6];
  size_t Mh = (size_t)t->Mh, M2 = (size_t)ox*oz;
  double *A[2], *S0[2], *S1[2];
  int la = 1 + (int)(((long)t->L*t->mpi_rank)/P), lb = 1 + (int)(((long)t->L*(t->mpi_rank + 1))/P), nl = lb - la;
  double v1[2];
  double v2[2];
  _Complex double * mine[2];
  double v[2];
  double *Wl;
  int ii;
  int jj;
  _Complex double *dst;
  fd3d_cplx *Wout;
  int *sc;
  int *sd;
  int *rc;
  int *rd;
  int q;
  _Complex double *sbuf;
  _Complex double *rbuf;
  size_t o;
  int qa;
  int qn;
  int ll;
  int ra;
  int rb;
#define CROSS_K(x1, x2, tt, out2) do{ fd3d_rect_ramp_tensor((x1), (x2), x3, (tt), a, a, t->cL, t->cT, t->rho, comp, s); \
    (out2)[0] = (comp == 1) ? s[4] : s[5]; (out2)[1] = s[2]; }while(0)
  for(which = 0; which < 2; which++){
    A[which] = malloc(sizeof(double)*M2);
    S0[which] = calloc(M2, sizeof(double));
    S1[which] = malloc(sizeof(double)*M2);
  }
  rmax = sqrt(2.0)*(nx > nz ? nx : nz)*t->dx + t->dx + fabs(x3);
  T1 = 1.5*rmax/t->cT + 10.0*dt;
  T2 = 2.0*T1;
  for(i = 0; i < ox; i++)
    for(j = 0; j < oz; j++){
      CROSS_K((i - (nx - 1))*t->dx, (j - (nz - 1))*t->dx, T1, v1);
      CROSS_K((i - (nx - 1))*t->dx, (j - (nz - 1))*t->dx, T2, v2);
      for(which = 0; which < 2; which++)
        A[which][(size_t)i*oz + j] = (v2[which] - v1[which])/(T2 - T1);
    }
  *Ksh = malloc(sizeof(double _Complex)*(size_t)t->Mx*t->Mz);
  *Kno = malloc(sizeof(double _Complex)*(size_t)t->Mx*t->Mz);
  if(ks_off_out){
    ks_off_out[0] = malloc(sizeof(double)*M2);
    memcpy(ks_off_out[0], A[0], sizeof(double)*M2);
    ks_off_out[1] = malloc(sizeof(double)*M2);
    memcpy(ks_off_out[1], A[1], sizeof(double)*M2);
  }
  fd3d_put_offsets(t, A[0], *Ksh);
  fd3d_fft2(t, *Ksh, -1);
  fd3d_put_offsets(t, A[1], *Kno);
  fd3d_fft2(t, *Kno, -1);
  *Wsh = malloc(sizeof(fd3d_cplx)*(size_t)t->L*t->nxr*Mh);
  *Wno = malloc(sizeof(fd3d_cplx)*(size_t)t->L*t->nxr*Mh);
  *k1max = 0.0;
  {
    for(which = 0; which < 2; which++)
      mine[which] = malloc(sizeof(double _Complex)*((size_t)(nl > 0 ? nl : 1))*t->Mx*Mh);
    if(la > 1)
      for(i = 0; i < ox; i++)
        for(j = 0; j < oz; j++){
          CROSS_K((i - (nx - 1))*t->dx, (j - (nz - 1))*t->dx, (la - 1)*dt, v);
          S0[0][(size_t)i*oz + j] = v[0];
          S0[1][(size_t)i*oz + j] = v[1];
        }
    for(l = la; l < lb; l++){
      for(i = 0; i < ox; i++)
        for(j = 0; j < oz; j++){
          double vk[2];
          CROSS_K((i - (nx - 1))*t->dx, (j - (nz - 1))*t->dx, l*dt, vk);
          S1[0][(size_t)i*oz + j] = vk[0];
          S1[1][(size_t)i*oz + j] = vk[1];
          if(l == 1 && fabs(vk[0]) > *k1max)
            *k1max = fabs(vk[0]);
        }
      for(which = 0; which < 2; which++){
        Wl = malloc(sizeof(double)*M2);
        dst = mine[which] + (size_t)(l - la)*t->Mx*Mh;
        for(i = 0; i < (int)M2; i++)
          Wl[i] = S1[which][i] - S0[which][i] - A[which][i]*dt;
        fd3d_put_offsets(t, Wl, t->work);
        fd3d_fft2(t, t->work, -1);
        for(ii = 0; ii < t->Mx; ii++)
          for(jj = 0; jj < t->Mh; jj++)
            dst[(size_t)ii*Mh + jj] = t->work[(size_t)ii*t->Mz + jj];
        memcpy(S0[which], S1[which], sizeof(double)*M2);
        free(Wl);
      }
    }
    for(which = 0; which < 2; which++){
      Wout = which ? *Wno : *Wsh;
      if(P == 1){
        for(jm = 0; jm < (size_t)t->L*t->Mx*Mh; jm++)
          Wout[jm] = (fd3d_cplx)mine[which][jm];
      }
#ifdef FD3D_MPI
      else{
        sc = calloc(P, sizeof(int));
        sd = calloc(P, sizeof(int));
        rc = calloc(P, sizeof(int));
        rd = calloc(P, sizeof(int));
        sbuf = malloc(sizeof(double _Complex)*((size_t)(nl > 0 ? nl : 1))*t->Mx*Mh);
        rbuf = malloc(sizeof(double _Complex)*(size_t)t->L*t->nxr*Mh);
        o = 0;
        for(q = 0; q < P; q++){
          qa = t->rdispls[q]/t->Mh;
          qn = t->rcounts[q]/t->Mh;
          sd[q] = (int)o;
          for(ll = 0; ll < nl; ll++){
            memcpy(sbuf + o, mine[which] + ((size_t)ll*t->Mx + qa)*Mh, sizeof(double _Complex)*qn*Mh);
            o += (size_t)qn*Mh;
          }
          sc[q] = (int)o - sd[q];
        }
        o = 0;
        for(r = 0; r < P; r++){
          ra = 1 + (int)(((long)t->L*r)/P);
          rb = 1 + (int)(((long)t->L*(r + 1))/P);
          rd[r] = (int)o;
          rc[r] = (rb - ra)*t->nxr*t->Mh;
          o += (size_t)rc[r];
        }
        MPI_Alltoallv(sbuf, sc, sd, MPI_C_DOUBLE_COMPLEX, rbuf, rc, rd, MPI_C_DOUBLE_COMPLEX, t->comm);
        for(jm = 0; jm < (size_t)t->L*t->nxr*Mh; jm++)
          Wout[jm] = (fd3d_cplx)rbuf[jm];
        free(sc);
        free(sd);
        free(rc);
        free(rd);
        free(sbuf);
        free(rbuf);
      }
#endif
      free(mine[which]);
    }
#ifdef FD3D_MPI
    if(P > 1)
      MPI_Allreduce(MPI_IN_PLACE, k1max, 1, MPI_DOUBLE, MPI_MAX, t->comm);
#endif
  }
  for(which = 0; which < 2; which++){
    free(A[which]);
    free(S0[which]);
    free(S1[which]);
  }
#undef CROSS_K
}

/* two parallel planes W apart on one table (fd3d.h): the cross tables between them (Toeplitz in
   the in-plane offsets) and the coupled two-plane step */
struct fd3d_pair *fd3d_pair_create(struct fd3d *f0, struct fd3d *f1, double W, int comp)
{
  struct fd3d_pair *pp;
  struct fd3d_tab *t = f0->t;
  double k1c[2], kself = fabs(t->k1[1][1]);
  /* both planes on the same table; with a mirror image (vertical planes reaching the free
     surface) both carry it, the table then covering the doubled rows */
  if(f1->t != t || f0->mirror != f1->mirror || f0->nzp != f1->nzp || f0->layer || f1->layer)
    return NULL;
  pp = calloc(1, sizeof(*pp));
  pp->f[0] = f0;
  pp->f[1] = f1;
  pp->W = W;
  /* receiver plane 1 at +W from source plane 0, and plane 0 at -W from plane 1 */
  cross_build(t, W, comp, &pp->Wsh[0], &pp->Wno[0], &pp->Ksh[0], &pp->Kno[0], &k1c[0], pp->ks_off[0]);   /* 0 -> 1 */
  cross_build(t, -W, comp, &pp->Wsh[1], &pp->Wno[1], &pp->Ksh[1], &pp->Kno[1], &k1c[1], pp->ks_off[1]);  /* 1 -> 0 */
  pp->k1c = k1c[0] > k1c[1] ? k1c[0] : k1c[1];
  if(pp->k1c > 1e-6*kself){
    fd3d_pair_free(pp);
    return NULL;
  }   /* the planes interact within one step: not supported */
  pp->normal_coupling = 0;
  pp->sig0[0] = calloc(f0->N, sizeof(double));
  pp->sig0[1] = calloc(f1->N, sizeof(double));
  pp->tn[0] = calloc(f0->N, sizeof(double));
  pp->tn[1] = calloc(f1->N, sizeof(double));
  return pp;
}

/* free a plane pair (not the marchers) */
void fd3d_pair_free(struct fd3d_pair *pp)
{
  int k;
  if(!pp)
    return;
  for(k = 0; k < 2; k++){
    free(pp->Wsh[k]);
    free(pp->Wno[k]);
    free(pp->Ksh[k]);
    free(pp->Kno[k]);
    free(pp->sig0[k]);
    free(pp->tn[k]);
    free(pp->sbuf[k]);
    free(pp->ks_off[k][0]);
    free(pp->ks_off[k][1]);
  }
  free(pp);
}

/* cross contribution to plane p from plane q = 1 - p: lags >= 2 of q's history plus (without
   exact statics) the static part of q's slip; shear and normal traction in element order */
static void cross_known(struct fd3d_pair *pp, int p, double *sh, double *no)
{
  struct fd3d *fq = pp->f[1 - p], *fp = pp->f[p];
  const struct fd3d_tab *t = fp->t;
  int q = 1 - p, which, l, i, j, lmax = t->L < fq->nhist + 1 ? t->L : fq->nhist + 1, row0 = fp->mirror ? fp->nzp : fp->next, nzp = fp->nzp;
  size_t Mhh = (size_t)t->Mx*t->Mh, Mho = (size_t)t->nxr*t->Mh, M = (size_t)t->Mx*t->Mz, m;
  double _Complex *acc = malloc(sizeof(double _Complex)*M), *dh = NULL;
  const fd3d_cplx *Wt;
  const _Complex double *Ks;
  _Complex double *ah;
  _Complex double *ao;
  double *out;
  int ii;
  int jj;
  const fd3d_cplx *Wl;
  const fd3d_cplx *Vh;
  if(!fp->static_fn){
    dh = malloc(sizeof(double _Complex)*M);
    fd3d_field_hat(fq, fq->delta, dh);
  }
  for(which = 0; which < 2; which++){
    Wt = which ? pp->Wno[q] : pp->Wsh[q];
    Ks = which ? pp->Kno[q] : pp->Ksh[q];
    ah = calloc(Mhh, sizeof(double _Complex));
    ao = ah + (size_t)t->xr0*t->Mh;
    out = which ? no : sh;

    for(l = 2; l <= lmax; l++){
      Wl = Wt + (size_t)(l - 1)*Mho;
      Vh = fq->hist + (size_t)((fq->hk - (l - 1) + 2*t->L) % t->L)*Mho;
      for(m = 0; m < Mho; m++)
        ao[m] += (double _Complex)(Wl[m]*Vh[m]);
    }
    fd3d_tab_allgather(t, ah);
    if(dh)
      for(m = 0; m < M; m++)
        acc[m] = Ks[m]*dh[m];
    else
      memset(acc, 0, sizeof(double _Complex)*M);
    for(ii = 0; ii < t->Mx; ii++)
      for(jj = 0; jj < t->Mh; jj++)
        acc[(size_t)ii*t->Mz + jj] += ah[(size_t)ii*t->Mh + jj];
    free(ah);
    fd3d_from_half(t, acc);
    fd3d_fft2(t, acc, +1);
    for(i = 0; i < t->nx; i++)
      for(j = 0; j < nzp; j++)
        out[i*nzp + j] = creal(acc[(size_t)i*t->Mz + row0 + j])/M;
  }
  free(acc);
  free(dh);
}

/* exact statics of both planes: pp->static_fn fills both outputs once per step, each marcher's
   static_fn then returns its part (and the cross tables' static part is skipped) */
static void pair_static_out0(void *ctx, const double *delta, double *out)
{
  struct fd3d_pair *pp = (struct fd3d_pair *)ctx;
  (void)delta;
  memcpy(out, pp->sbuf[0], sizeof(double)*pp->f[0]->N);
}
/* static callbacks that hand out the precomputed exact static tractions of plane 0 and 1 */
static void pair_static_out1(void *ctx, const double *delta, double *out)
{
  struct fd3d_pair *pp = (struct fd3d_pair *)ctx;
  (void)delta;
  memcpy(out, pp->sbuf[1], sizeof(double)*pp->f[1]->N);
}
/* one fine step of two coupled parallel planes: each plane's step with the other's contribution
   (cross tables and the exact static coupling) in its known part, alternated to convergence */
int fd3d_pair_step(struct fd3d_pair *pp, const double *load0, const double *load1)
{
  int p, i, it = 0;
  double *sh[2], *no[2];
  struct fd3d *f;
  if(pp->static_fn){
    if(!pp->sbuf[0]){
      pp->sbuf[0] = malloc(sizeof(double)*pp->f[0]->N);
      pp->sbuf[1] = malloc(sizeof(double)*pp->f[1]->N);
    }
    pp->static_fn(pp->static_ctx, pp->f[0]->delta, pp->f[1]->delta, pp->sbuf[0], pp->sbuf[1]);
    pp->f[0]->static_fn = pair_static_out0;
    pp->f[0]->static_ctx = pp;
    pp->f[1]->static_fn = pair_static_out1;
    pp->f[1]->static_ctx = pp;
  }
  fd3d_step_begin(pp->f[0], load0);
  fd3d_step_begin(pp->f[1], load1);
  for(p = 0; p < 2; p++){
    sh[p] = malloc(sizeof(double)*pp->f[p]->N);
    no[p] = malloc(sizeof(double)*pp->f[p]->N);
    cross_known(pp, p, sh[p], no[p]);
  }
  for(p = 0; p < 2; p++){
    f = pp->f[p];
    if(pp->static_n_fn)
      pp->static_n_fn(pp->static_n_ctx, p, pp->f[1 - p]->delta, f->delta, pp->tn[p]);
    else
      memcpy(pp->tn[p], no[p], sizeof(double)*f->N);
    if(pp->static_n_fn)
      for(i = 0; i < f->N; i++)
        pp->tn[p][i] += no[p][i];
    if(pp->normal_coupling)
      for(i = 0; i < f->N; i++){
        f->sigma[i] = pp->sig0[p][i] - pp->tn[p][i];
        if(f->sigma[i] < 0.0)
          f->sigma[i] = 0.0;
      }
    it += fd3d_step_solve(f, sh[p]);
    for(i = 0; i < f->N; i++)
      f->H[i] += sh[p][i];
  }
  for(p = 0; p < 2; p++){
    fd3d_step_end(pp->f[p]);
    free(sh[p]);
    free(no[p]);
  }
  return it;
}
