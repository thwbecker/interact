/* 3-D fully dynamic extension, free surface as a virtual surface, for one dipping fault; see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- full virtual surface for dipping faults (stage B) ---------------- */

void fd3d_frame_fault(double dip_deg, double F[3][3])
{
  double d = dip_deg*M_PI/180.0;
  F[0][0] = 1.0;
  F[0][1] = 0.0;
  F[0][2] = 0.0;
  F[1][0] = 0.0;
  F[1][1] = cos(d);
  F[1][2] = sin(d);                 /* up dip */
  F[2][0] = 0.0;
  F[2][1] = -sin(d);
  F[2][2] = cos(d);                /* e1 x e2 */
}
/* global stress tensor from local s6 (11 22 33 12 31 32) in frame R (rows = local axes) */
void fd3d_to_global(double R[3][3], const double s[6], double G[3][3])
{
  double S[3][3] = {{s[0], s[3], s[4]}, {s[3], s[1], s[5]}, {s[4], s[5], s[2]}};
  int i, j, a, b;
  double v;
  for(i = 0; i < 3; i++)
    for(j = 0; j < 3; j++){
      v = 0.0;
      for(a = 0; a < 3; a++)
        for(b = 0; b < 3; b++)
          v += R[a][i]*S[a][b]*R[b][j];
      G[i][j] = v;
    }
}
/* tractions at a receiver for unit rate on a source rectangle, all lags plus the static slope:
   src_fault: fault frame (comp fcomp) else surface frame (comp 1, 2, 3);
   rcv_fault: (shear along s, normal on n) else (sxz, syz, szz); K[r][l], ks[r] */
void fd3d_surf_resp(const struct fd3d_tab *t, double F[3][3], int src_fault, int comp, const double c[3], double a1, double a2,
    const double X[3], int rcv_fault, const double sdir[3], int L, double *K, double *ks)
{
  double Ide[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, (*R)[3] = src_fault ? F : Ide, d[3], x[3], s[6], G[3][3], tr[3], prev[3] = {0, 0, 0}, late[2][3], T1, T2;
  int i, l, q, nr = rcv_fault ? 2 : 3;
  for(i = 0; i < 3; i++)
    d[i] = X[i] - c[i];
  for(i = 0; i < 3; i++)
    x[i] = R[i][0]*d[0] + R[i][1]*d[1] + R[i][2]*d[2];
  T1 = 3.0*(sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]) + 4.0*(a1 + a2))/t->cT + 10.0*t->dt;
  T2 = 2.0*T1;
#define SURF_TR(G, tr) do{ if(rcv_fault){ double *n = F[2]; \
      tr[0] = 0.0; tr[1] = 0.0; \
      { int u, v; for(u = 0; u < 3; u++) for(v = 0; v < 3; v++){ tr[0] += sdir[u]*G[u][v]*n[v]; tr[1] += n[u]*G[u][v]*n[v]; } } \
    }else{ tr[0] = G[0][2]; tr[1] = G[1][2]; tr[2] = G[2][2]; } }while(0)
  for(q = 0; q < 2; q++){
    fd3d_rect_ramp_tensor(x[0], x[1], x[2], q ? T2 : T1, a1, a2, t->cL, t->cT, t->rho, comp, s);
    fd3d_to_global(R, s, G);
    SURF_TR(G, late[q]);
  }
  for(i = 0; i < nr; i++)
    ks[i] = (late[1][i] - late[0][i])/(T2 - T1);
  for(l = 1; l <= L; l++){
    fd3d_rect_ramp_tensor(x[0], x[1], x[2], l*t->dt, a1, a2, t->cL, t->cT, t->rho, comp, s);
    fd3d_to_global(R, s, G);
    SURF_TR(G, tr);
    for(i = 0; i < nr; i++){
      K[(size_t)i*L + l - 1] = tr[i] - prev[i];
      prev[i] = tr[i];
    }
  }
#undef SURF_TR
}

/* along-strike FFT of one real row */
static void fft_x_inplace(const struct fd3d_layer *ly, const double *in, double _Complex *out, double _Complex *buf)
{
  double _Complex *a = malloc(sizeof(double _Complex)*ly->Mx);
  int x;
  for(x = 0; x < ly->Mx; x++)
    a[x] = in[x];
  fd_fft_exec(ly->pf, a, buf);
  for(x = 0; x < ly->Mh; x++)
    out[x] = buf[x];
  free(a);
}

struct fd3d_layer *fd3d_surf_create_rows(struct fd3d *f, double x0f, double ytop, double ztop, double dip_deg, int fcomp,
    int m, int nxs, int nys, double xs0, const double *yc, const double *wy, int L, double fsign);
/* several faults sharing one virtual surface (fd_plan.md G3b): the second and further faults
   need only their fault <-> surface tables; the surface-surface tables are built once */
int fd3d_g_surf_skip_T2 = 0;
/* the virtual free surface of a planar fault of any dip (fd3d.h): uniform rows of width dx/m
   (fd3d_surf_create_rows does the work) */
struct fd3d_layer *fd3d_surf_create(struct fd3d *f, double x0f, double ytop, double ztop, double dip_deg, int fcomp,
    int m, int nxs, int nys, double xs0, double ys0, int L, double fsign)
{
  double hx = f->t->dx/m, *yc = malloc(sizeof(double)*nys), *wy = malloc(sizeof(double)*nys);
  struct fd3d_layer *ly;
  int q;
  for(q = 0; q < nys; q++){
    yc[q] = ys0 + (q + 0.5)*hx;
    wy[q] = hx;
  }
  ly = fd3d_surf_create_rows(f, x0f, ytop, ztop, dip_deg, fcomp, m, nxs, nys, xs0, yc, wy, L, fsign);
  free(yc);
  free(wy);
  return ly;
}
/* rows of given centres yc[q] and widths wy[q] (any grading; receivers must not fall within about
   1e-2 of a width from another row's edge line unless exactly on it, see fd_plan.md B5): the
   surface-surface tables are then Toeplitz along strike with dense (row) x (row) blocks */
struct fd3d_layer *fd3d_surf_create_rows(struct fd3d *f, double x0f, double ytop, double ztop, double dip_deg, int fcomp,
    int m, int nxs, int nys, double xs0, const double *yc, const double *wy, int L, double fsign)
{
  static const int pr[5] = {0, 0, 1, 1, 2}, ps[5] = {0, 1, 0, 1, 2};
  const struct fd3d_tab *t = f->t;
  struct fd3d_layer *ly;
  int nx = t->nx, nz = f->nzp, d, dmin, dmax, q, j, l, c, r, p, k, N = f->N;
  double dx = t->dx, hx = dx/m, F[3][3], sdir[3], *K = malloc(sizeof(double)*3*L), ks[3];
  size_t Mh, nfs;
  size_t nss;
  size_t nkk;
  size_t Lx;
  double *Ap;
  double cen[3];
  _Complex double *buf;
  _Complex double *col;
  double *line;
  int qs;
  int qr;
  int x;
  int uniform;
  size_t s1;
  size_t s0;
  size_t pos;
  double X[3];
  double *Aq;
  _Complex double *dst;
  double *Afs;
  double *Asf;
  double yq;
  double yj;
  double zj;
  double cf[3];
  double Xs[3];
  double cs[3];
  double Xf[3];
  int e;
  double *K2;
  double ks2[3];
  double ce[3];
  double *Ar;
  size_t sfs;
  size_t ssf;
  if(f->mirror || m < 1 || (fcomp != 1 && fcomp != 2))
    return NULL;
  fd3d_frame_fault(dip_deg, F);
  for(c = 0; c < 3; c++)
    sdir[c] = fsign*F[fcomp - 1][c];          /* slip direction of the marcher's slip variable */
  ly = calloc(1, sizeof(*ly));
  ly->fft = 1;
  ly->surf = 1;
  ly->fcomp = fcomp;
  ly->dip = dip_deg;
  ly->ytop = ytop;
  ly->ztop = ztop;
  ly->m = m;
  ly->nxs = nxs;
  ly->nys = nys;
  ly->ns = nxs*nys;
  ly->L = L;
  ly->hx = hx;
  ly->hy = wy[0];
  ly->xs0 = xs0;
  ly->ys0 = yc[0] - 0.5*wy[0];
  ly->x0f = x0f;
  ly->nx = nx;
  ly->nz = nz;
  ly->eta_p = 0.5*t->rho*t->cL;
  ly->yc = malloc(sizeof(double)*nys);
  ly->wy = malloc(sizeof(double)*nys);
  memcpy(ly->yc, yc, sizeof(double)*nys);
  memcpy(ly->wy, wy, sizeof(double)*nys);
  ly->self_c = calloc((size_t)3*nys, sizeof(double));
  ly->c0 = xs0 + 0.5*hx - x0f - 0.5*dx;
  ly->Mx = fd_fft_size_for((nxs + m*(nx - 1) + 1) > (2*nxs - 1) ? (nxs + m*(nx - 1) + 1) : (2*nxs - 1));   /* fault <-> surface and surface <-> surface offsets */
  ly->Mh = ly->Mx/2 + 1;
  Mh = ly->Mh;
  /* MPI (fd_plan.md S3): the tables are kept for this rank's block of along-strike wavenumbers
     only; the rings and work spectra stay full, partial sums are combined by MPI_Allreduce */
  ly->mpi_size = t->mpi_size;
  ly->k0 = (int)(((long)Mh*t->mpi_rank)/t->mpi_size);
  ly->nk = (int)(((long)Mh*(t->mpi_rank + 1))/t->mpi_size) - ly->k0;
#ifdef FD3D_MPI
  ly->comm = t->comm;
#endif
  ly->Mx2 = fd_fft_size_for(2*nxs - 1);
  ly->My2 = fd_fft_size_for(2*nys - 1);
  ly->Mh2 = ly->My2/2 + 1;
  nfs = (size_t)nys*nz;
  ly->pf = fd_fft_plan_create(ly->Mx, FD_FFT_FORWARD);
  ly->pb = fd_fft_plan_create(ly->Mx, FD_FFT_BACKWARD);
  ly->pf2x = fd_fft_plan_create(ly->Mx2, FD_FFT_FORWARD);
  ly->pb2x = fd_fft_plan_create(ly->Mx2, FD_FFT_BACKWARD);
  ly->pf2y = fd_fft_plan_create(ly->My2, FD_FFT_FORWARD);
  ly->pb2y = fd_fft_plan_create(ly->My2, FD_FFT_BACKWARD);
  /* surface-surface: pairs (rcv, src) (0,0) (0,1) (1,0) (1,1) (2,2), Toeplitz along strike (offset
     d = p' - p), dense in (receiver row, source row); row widths may differ. Built one row pair
     at a time (temporary memory O(L Mx)); each rank keeps its wavenumbers (fd_plan.md S3) */
  if(!fd3d_g_surf_skip_T2) {
    nss = (size_t)nys*nys;
    nkk = (size_t)ly->nk;
    Lx = (size_t)(L + 2)*ly->Mx;
    Ap = malloc(sizeof(double)*5*Lx);
    buf = malloc(sizeof(double _Complex)*ly->Mx);
    col = malloc(sizeof(double _Complex)*Mh);

    uniform = 1;
    for(p = 0; p < 5; p++){
      ly->T2[p][0] = malloc(sizeof(double _Complex)*(size_t)L*nkk*nss + 1);
      ly->T2[p][1] = malloc(sizeof(double _Complex)*nkk*nss + 1);
      ly->T2[p][2] = malloc(sizeof(double _Complex)*nkk*nss + 1);
    }
    for(qs = 1; qs < nys; qs++)
      if(fabs(wy[qs] - wy[0]) > 1e-9*wy[0] || fabs((yc[qs] - yc[qs - 1]) - wy[0]) > 1e-9*wy[0])
        uniform = 0;
    for(qs = 0; qs < nys; qs++){
      cen[0] = 0.0;
      cen[1] = yc[qs];
      cen[2] = 0.0;
      for(qr = 0; qr < nys; qr++){
        s1 = (size_t)qr*nys + qs;
        if(uniform && qs > 0 && qr > 0){
          /* uniform rows: the response depends on qr - qs only, copy the entry of (qr - 1, qs - 1) */
          s0 = (size_t)(qr - 1)*nys + qs - 1;
          for(p = 0; p < 5; p++){
            for(l = 0; l < L; l++)
              for(k = 0; k < (int)nkk; k++)
                ly->T2[p][0][((size_t)l*nkk + k)*nss + s1] = ly->T2[p][0][((size_t)l*nkk + k)*nss + s0];
            for(k = 0; k < (int)nkk; k++){
              ly->T2[p][1][(size_t)k*nss + s1] = ly->T2[p][1][(size_t)k*nss + s0];
              ly->T2[p][2][(size_t)k*nss + s1] = ly->T2[p][2][(size_t)k*nss + s0];
            }
          }
          if(qr == qs)
            for(r = 0; r < 3; r++)
              ly->self_c[(size_t)r*nys + qs] = ly->self_c[(size_t)r*nys];
          continue;
        }
        memset(Ap, 0, sizeof(double)*5*Lx);
        for(d = -(nxs - 1); d <= nxs - 1; d++){
          pos = (size_t)((d + ly->Mx) % ly->Mx);
          X[0] = d*hx;
          X[1] = yc[qr];
          X[2] = 0.0;
          for(c = 0; c < 3; c++){
            fd3d_surf_resp(t, F, 0, c + 1, cen, 0.5*hx, 0.5*wy[qs], X, 0, sdir, L, K, ks);
            for(p = 0; p < 5; p++)
              if(ps[p] == c){
                Aq = Ap + (size_t)p*Lx;
                r = pr[p];
                for(l = 0; l < L; l++)
                  Aq[(size_t)l*ly->Mx + pos] = K[(size_t)r*L + l] - ks[r]*t->dt;
                Aq[(size_t)L*ly->Mx + pos] = ks[r];
                Aq[(size_t)(L + 1)*ly->Mx + pos] = K[(size_t)r*L];
                if(d == 0 && qr == qs && (p == 0 || p == 3 || p == 4))
                  ly->self_c[(size_t)r*nys + qs] = K[(size_t)r*L];
              }
          }
        }
        for(p = 0; p < 5; p++)
          for(l = 0; l < L + 2; l++){
            dst = l < L ? ly->T2[p][0] + (size_t)l*nkk*nss : ly->T2[p][l - L + 1];
            line = Ap + (size_t)p*Lx + (size_t)l*ly->Mx;
            fft_x_inplace(ly, line, col, buf);
            for(k = ly->k0; k < ly->k0 + ly->nk; k++)
              dst[(size_t)(k - ly->k0)*nss + s1] = col[k];
          }
      }
    }
    ly->self_sh = ly->self_c[0];
    ly->self_op = ly->self_c[(size_t)2*nys];
    free(Ap);
    free(buf);
    free(col);
    (void)x;
  }
  /* fault <-> surface, one (surface row, fault row) pair at a time */
  dmin = -(nxs - 1) < -m*(nx - 1) ? -(nxs - 1) : -m*(nx - 1);
  dmax = (nxs - 1) > m*(nx - 1) ? (nxs - 1) : m*(nx - 1);
  {
    Lx = (size_t)(L + 2)*ly->Mx;
    nkk = (size_t)ly->nk;
    Afs = malloc(sizeof(double)*3*Lx);
    Asf = malloc(sizeof(double)*6*Lx);
    buf = malloc(sizeof(double _Complex)*ly->Mx);
    col = malloc(sizeof(double _Complex)*Mh);
    for(r = 0; r < 3; r++){
      ly->Tfs[r][0] = malloc(sizeof(double _Complex)*(size_t)L*nkk*nfs + 1);
      ly->Tfs[r][1] = malloc(sizeof(double _Complex)*nkk*nfs + 1);
      ly->Tfs[r][2] = malloc(sizeof(double _Complex)*nkk*nfs + 1);
    }
    for(r = 0; r < 2; r++)
      for(c = 0; c < 3; c++){
        ly->Tsf[r][c][0] = malloc(sizeof(double _Complex)*(size_t)L*nkk*nfs + 1);
        ly->Tsf[r][c][1] = malloc(sizeof(double _Complex)*nkk*nfs + 1);
        ly->Tsf[r][c][2] = malloc(sizeof(double _Complex)*nkk*nfs + 1);
      }
    for(q = 0; q < nys; q++){
      yq = yc[q];
      for(j = 0; j < nz; j++){
        yj = ytop - (j + 0.5)*dx*F[1][1];
        zj = ztop - (j + 0.5)*dx*F[1][2];
        memset(Afs, 0, sizeof(double)*3*Lx);
        memset(Asf, 0, sizeof(double)*6*Lx);
        for(d = dmin; d <= dmax; d++){
          pos = (size_t)((d + ly->Mx) % ly->Mx);
          cf[0] = 0.0;
          cf[1] = yj;
          cf[2] = zj;
          Xs[0] = d*hx + ly->c0;
          Xs[1] = yq;
          Xs[2] = 0.0;
          cs[0] = 0.0;
          cs[1] = yq;
          cs[2] = 0.0;
          Xf[0] = d*hx - ly->c0;
          Xf[1] = yj;
          Xf[2] = zj;
          if(d >= -m*(nx - 1) && d <= nxs - 1){        /* fault -> surface: d = p - m i */
            fd3d_surf_resp(t, F, 1, fcomp, cf, 0.5*dx, 0.5*dx, Xs, 0, sdir, L, K, ks);
            if(j == 0 && f->next){                       /* extension rows above the surface, tied to row 0 */
              K2 = malloc(sizeof(double)*3*L);
              for(e = 0; e < f->next; e++){
                ce[0] = 0.0;
                ce[1] = ytop + (e + 0.5)*dx*F[1][1];
                ce[2] = ztop + (e + 0.5)*dx*F[1][2];
                fd3d_surf_resp(t, F, 1, fcomp, ce, 0.5*dx, 0.5*dx, Xs, 0, sdir, L, K2, ks2);
                for(r = 0; r < 3; r++){
                  ks[r] += ks2[r];
                  for(l = 0; l < L; l++)
                    K[(size_t)r*L + l] += K2[(size_t)r*L + l];
                }
              }
              free(K2);
            }
            for(r = 0; r < 3; r++){
              ks[r] *= fsign;
              for(l = 0; l < L; l++)
                K[(size_t)r*L + l] *= fsign;
            }
            for(r = 0; r < 3; r++){
              Ar = Afs + (size_t)r*Lx;
              for(l = 0; l < L; l++)
                Ar[(size_t)l*ly->Mx + pos] = K[(size_t)r*L + l] - ks[r]*t->dt;
              Ar[(size_t)L*ly->Mx + pos] = ks[r];
              Ar[(size_t)(L + 1)*ly->Mx + pos] = K[(size_t)r*L];
            }
          }
          if(d >= -(nxs - 1) && d <= m*(nx - 1))
            for(c = 0; c < 3; c++){   /* surface -> fault: d = m i - p */
              fd3d_surf_resp(t, F, 0, c + 1, cs, 0.5*hx, 0.5*wy[q], Xf, 1, sdir, L, K, ks);
              for(r = 0; r < 2; r++){
                Ar = Asf + (size_t)(r*3 + c)*Lx;
                for(l = 0; l < L; l++)
                  Ar[(size_t)l*ly->Mx + pos] = K[(size_t)r*L + l] - ks[r]*t->dt;
                Ar[(size_t)L*ly->Mx + pos] = ks[r];
                Ar[(size_t)(L + 1)*ly->Mx + pos] = K[(size_t)r*L];
              }
            }
        }
        for(l = 0; l < L + 2; l++){
          sfs = (size_t)q*nz + j;
          ssf = (size_t)j*nys + q;
          for(r = 0; r < 3; r++){
            dst = l < L ? ly->Tfs[r][0] + (size_t)l*nkk*nfs : ly->Tfs[r][l - L + 1];
            fft_x_inplace(ly, Afs + (size_t)r*Lx + (size_t)l*ly->Mx, col, buf);
            for(k = ly->k0; k < ly->k0 + ly->nk; k++)
              dst[(size_t)(k - ly->k0)*nfs + sfs] = col[k];
          }
          for(r = 0; r < 2; r++)
            for(c = 0; c < 3; c++){
              dst = l < L ? ly->Tsf[r][c][0] + (size_t)l*nkk*nfs : ly->Tsf[r][c][l - L + 1];
              fft_x_inplace(ly, Asf + (size_t)(r*3 + c)*Lx + (size_t)l*ly->Mx, col, buf);
              for(k = ly->k0; k < ly->k0 + ly->nk; k++)
                dst[(size_t)(k - ly->k0)*nfs + ssf] = col[k];
            }
        }
      }
    }
    free(Afs);
    free(Asf);
    free(buf);
    free(col);
  }
  free(K);
  ly->V3 = calloc((size_t)3*ly->ns, sizeof(double));
  ly->Vold3 = calloc((size_t)3*ly->ns, sizeof(double));
  ly->delta3 = calloc((size_t)3*ly->ns, sizeof(double));
  ly->H3 = calloc((size_t)3*ly->ns, sizeof(double));
  ly->hsx3 = calloc((size_t)3*L*Mh*nys, sizeof(double _Complex));
  ly->hfx = calloc((size_t)L*Mh*nz, sizeof(double _Complex));
  ly->sig0 = calloc(N, sizeof(double));
  ly->tn = calloc(N, sizeof(double));
  ly->normal_coupling = 1;
  return ly;
}

/* free the tables, preconditioner and rings of a virtual surface */
void fd3d_surf_free(struct fd3d_layer *ly)
{
  int p, r, c, s;
  for(p = 0; p < 5; p++)
    for(s = 0; s < 3; s++)
      free(ly->T2[p][s]);
  for(r = 0; r < 3; r++)
    for(s = 0; s < 3; s++)
      free(ly->Tfs[r][s]);
  for(r = 0; r < 2; r++)
    for(c = 0; c < 3; c++)
      for(s = 0; s < 3; s++)
        free(ly->Tsf[r][c][s]);
  free(ly->V3);
  free(ly->Vold3);
  free(ly->delta3);
  free(ly->H3);
  free(ly->hsx3);
  free(ly->yc);
  free(ly->wy);
  free(ly->self_c);
  free(ly->pre_lu);
  free(ly->pre_piv);
  free(ly->hfx);
  free(ly->sig0);
  free(ly->tn);
  fd_fft_plan_destroy(ly->pf);
  fd_fft_plan_destroy(ly->pb);
  fd_fft_plan_destroy(ly->pf2x);
  fd_fft_plan_destroy(ly->pb2x);
  fd_fft_plan_destroy(ly->pf2y);
  fd_fft_plan_destroy(ly->pb2y);
  free(ly);
}

/* Y[k][nr] += T[k - k0][nr][nc] X[k][nc] over this rank's wavenumbers (surface tables) */
void fd3d_lxp_apply(const struct fd3d_layer *ly, int nr, int nc, const double _Complex *T, const double _Complex *X, double _Complex *Y)
{
  int k, r, c;
  const _Complex double *Tk;
  const _Complex double *Xk;
  _Complex double *Yk;
  _Complex double s;
  for(k = ly->k0; k < ly->k0 + ly->nk; k++){
    Tk = T + (size_t)(k - ly->k0)*nr*nc;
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
/* combine the wavenumber blocks of a spectrum filled by fd3d_lxp_apply / fd3d_surf_apply_rows */
void fd3d_surf_reduce(const struct fd3d_layer *ly, double _Complex *Y, size_t n)
{
#ifdef FD3D_MPI
  if(ly->mpi_size > 1)
    MPI_Allreduce(MPI_IN_PLACE, Y, (int)n, MPI_C_DOUBLE_COMPLEX, MPI_SUM, ly->comm);
#else
  (void)ly;
  (void)Y;
  (void)n;
#endif
}
/* Y_r[k][q'] += w sum_c T[r][c][k][q'][q] X_c[k][q] for the surface-surface tables (row spectra) */
static const int SP_R[5] = {0, 0, 1, 1, 2}, SP_S[5] = {0, 1, 0, 1, 2};
/* surface-surface product for one lag (row spectra, three traction components), added with
   weight w */
void fd3d_surf_apply_rows(const struct fd3d_layer *ly, int slot_kind, int lag, const double _Complex *X3, double w, double _Complex *Y3)
{
  size_t nss = (size_t)ly->nys*ly->nys, Mh = ly->Mh, Q = Mh*ly->nys, k;
  int p, r, s;
  const _Complex double *T;
  const _Complex double *X;
  _Complex double *Y;
  const _Complex double *Tk;
  const _Complex double *Xk;
  _Complex double *Yk;
  _Complex double a;
  for(p = 0; p < 5; p++){
    T = slot_kind == 0 ? ly->T2[p][0] + (size_t)lag*ly->nk*nss : ly->T2[p][slot_kind];
    X = X3 + (size_t)SP_S[p]*Q;
    Y = Y3 + (size_t)SP_R[p]*Q;
    for(k = (size_t)ly->k0; k < (size_t)(ly->k0 + ly->nk); k++){
      Tk = T + (k - ly->k0)*nss;
      Xk = X + k*ly->nys;
      Yk = Y + k*ly->nys;
      for(r = 0; r < ly->nys; r++){
        a = 0.0;
        for(s = 0; s < ly->nys; s++)
          a += Tk[(size_t)r*ly->nys + s]*Xk[s];
        Yk[r] += w*a;
      }
    }
  }
}


/* ---- the surface's zero-traction solve (fd_plan.md H4) ----
   A v = hw IFFT_x( T2(first lag) FFT_x(v) ) - (nl) Es/2 v = rhs over the surface cells (3
   components). Damped Jacobi needed hundreds of sweeps where the surface edge is near the
   faults (H3). Instead: GMRES, right-preconditioned by the circulant approximation of A (the
   along-strike convolution taken periodic on the FFT length), whose blocks per wavenumber
   (3 nys x 3 nys) are factorised once; -fd_surf_jacobi restores the old iteration. */
extern void zgetrf_(int *m, int *n, double _Complex *a, int *lda, int *ipiv, int *info);
extern void zgetrs_(char *tr, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb, int *info);
/* the surface operator A v of the zero-traction solve (see the note above) */
void fd3d_surf_A(struct fd3d_layer *ly, int nl, double hw, const double Es[3], const double *v, double *out, double _Complex *S3, double _Complex *P3)
{
  int ns = ly->ns, nys = ly->nys, c, i;
  size_t Q = (size_t)ly->Mh*nys;
  for(c = 0; c < 3; c++)
    fd3d_layer_rows_hat(ly, v + (size_t)c*ns, S3 + (size_t)c*Q);
  memset(P3, 0, sizeof(double _Complex)*3*Q);
  fd3d_surf_apply_rows(ly, 2, 0, S3, 1.0, P3);
  fd3d_surf_reduce(ly, P3, 3*Q);
  memset(out, 0, sizeof(double)*3*ns);
  for(c = 0; c < 3; c++){
    fd3d_lx_inv(ly, nys, P3 + (size_t)c*Q, ly->nxs, 1, hw, out + (size_t)c*ns);
    if(nl)
      for(i = 0; i < ns; i++)
        out[(size_t)c*ns + i] -= 0.5*Es[c]*v[(size_t)c*ns + i];
  }
}
/* factorise the per-wavenumber blocks (3 nys x 3 nys) of the circulant preconditioner (zgetrf) */
void fd3d_surf_precond_setup(struct fd3d_layer *ly, int nl, double hw, const double Es[3])
{
  static const int pr[5] = {0, 0, 1, 1, 2}, ps[5] = {0, 1, 0, 1, 2};
  int nys = ly->nys, n = 3*nys, k, p, qr, qs, info, c;
  size_t nss = (size_t)nys*nys;
  _Complex double *M;
  const _Complex double *T;
  if(ly->pre_lu)
    return;
  ly->pre_lu = malloc(sizeof(double _Complex)*(size_t)(ly->nk > 0 ? ly->nk : 1)*n*n);
  ly->pre_piv = malloc(sizeof(int)*(size_t)(ly->nk > 0 ? ly->nk : 1)*n);
  for(k = 0; k < ly->nk; k++){
    M = ly->pre_lu + (size_t)k*n*n;
    memset(M, 0, sizeof(double _Complex)*n*n);
    for(p = 0; p < 5; p++){
      T = ly->T2[p][2] + (size_t)k*nss;
      for(qr = 0; qr < nys; qr++)
        for(qs = 0; qs < nys; qs++)
          M[(size_t)(ps[p]*nys + qs)*n + (pr[p]*nys + qr)] += hw*T[(size_t)qr*nys + qs];    /* column major: row pr*nys+qr, column ps*nys+qs */
    }
    if(nl)
      for(c = 0; c < 3; c++)
        for(qr = 0; qr < nys; qr++)
          M[(size_t)(c*nys + qr)*n + (c*nys + qr)] -= 0.5*Es[c];
    zgetrf_(&n, &n, M, &n, ly->pre_piv + (size_t)k*n, &info);
  }
}
/* apply the circulant preconditioner: FFT along x, block solves (zgetrs), inverse FFT */
void fd3d_surf_precond(struct fd3d_layer *ly, const double *r, double *z, double _Complex *S3)
{
  int ns = ly->ns, nys = ly->nys, n = 3*nys, c, k, qr, one = 1, info;
  size_t Q = (size_t)ly->Mh*nys;
  char tr = 'N';
  double _Complex *b = malloc(sizeof(double _Complex)*n);
  int own;
  for(c = 0; c < 3; c++)
    fd3d_layer_rows_hat(ly, r + (size_t)c*ns, S3 + (size_t)c*Q);
  for(k = 0; k < ly->Mh; k++){
    own = (k >= ly->k0) && (k < ly->k0 + ly->nk);
    if(!own){
      for(c = 0; c < 3; c++)
        for(qr = 0; qr < nys; qr++)
          S3[(size_t)c*Q + (size_t)k*nys + qr] = 0.0;
      continue;
    }
    for(c = 0; c < 3; c++)
      for(qr = 0; qr < nys; qr++)
        b[c*nys + qr] = S3[(size_t)c*Q + (size_t)k*nys + qr];
    zgetrs_(&tr, &n, &one, ly->pre_lu + (size_t)(k - ly->k0)*n*n, &n, ly->pre_piv + (size_t)(k - ly->k0)*n, b, &n, &info);
    for(c = 0; c < 3; c++)
      for(qr = 0; qr < nys; qr++)
        S3[(size_t)c*Q + (size_t)k*nys + qr] = b[c*nys + qr];
  }
  fd3d_surf_reduce(ly, S3, 3*Q);
  memset(z, 0, sizeof(double)*3*ns);
  for(c = 0; c < 3; c++)
    fd3d_lx_inv(ly, nys, S3 + (size_t)c*Q, ly->nxs, 1, 1.0, z + (size_t)c*ns);
  free(b);
}
/* GMRES(FD3D_GMRES_M), right preconditioned, at most 10 restarts, to 1e-13 of |rhs|: A V = rhs for the zero-traction solves of
   the virtual surface and of the strips. V: initial guess in, solution out. op(ctx,v,out): out = A v; pre(ctx,v,out): the
   preconditioner; mask(ctx,v) (or NULL) zeroes the entries that are not unknowns. Returns the number of iterations */
#define FD3D_GMRES_M 40
int fd3d_gmres(int n, void *ctx, void (*op)(void *, const double *, double *), void (*pre)(void *, const double *, double *),
    void (*mask)(void *, double *), const double *rhs, double *V)
{
  int i, it = 0, m = FD3D_GMRES_M, j, jj, k, restart;
  double cs[FD3D_GMRES_M], sn[FD3D_GMRES_M], g[FD3D_GMRES_M + 1], y[FD3D_GMRES_M];
  double *r, *w, *z, *Vk, *fd3d_H, *vj, *vn, *vk;
  double bnorm = 0.0, beta, h, hn, a1, a2, rr, s;
  for(i = 0; i < n; i++)
    bnorm += rhs[i]*rhs[i];
  bnorm = sqrt(bnorm);
  if(bnorm == 0.0){
    memset(V, 0, sizeof(double)*n);
    return 0;
  }
  r = malloc(sizeof(double)*n);
  w = malloc(sizeof(double)*n);
  z = malloc(sizeof(double)*n);
  Vk = malloc(sizeof(double)*(size_t)(m + 1)*n);              /* Krylov vectors */
  fd3d_H = calloc((size_t)(m + 1)*m, sizeof(double));              /* Hessenberg matrix, made triangular by the rotations cs, sn */
  if(mask)
    mask(ctx, V);
  for(restart = 0; restart < 10; restart++){
    op(ctx, V, w);
    for(i = 0; i < n; i++)
      r[i] = rhs[i] - w[i];
    if(mask)
      mask(ctx, r);
    beta = 0.0;
    for(i = 0; i < n; i++)
      beta += r[i]*r[i];
    beta = sqrt(beta);
    if(beta <= 1e-13*bnorm)
      break;
    for(i = 0; i < n; i++)
      Vk[i] = r[i]/beta;
    memset(g, 0, sizeof(g));
    g[0] = beta;
    for(j = 0; j < m; j++){
      vj = Vk + (size_t)j*n;
      vn = Vk + (size_t)(j + 1)*n;
      pre(ctx, vj, z);
      op(ctx, z, vn);
      it++;
      for(k = 0; k <= j; k++){                                /* orthogonalise (modified Gram-Schmidt) */
        h = 0.0;
        vk = Vk + (size_t)k*n;
        for(i = 0; i < n; i++)
          h += vn[i]*vk[i];
        fd3d_H[(size_t)k*m + j] = h;
        for(i = 0; i < n; i++)
          vn[i] -= h*vk[i];
      }
      hn = 0.0;
      for(i = 0; i < n; i++)
        hn += vn[i]*vn[i];
      hn = sqrt(hn);
      fd3d_H[(size_t)(j + 1)*m + j] = hn;
      if(hn > 0.0)
        for(i = 0; i < n; i++)
          vn[i] /= hn;
      for(k = 0; k < j; k++){                                 /* the earlier rotations on the new column, then its own */
        a1 = fd3d_H[(size_t)k*m + j];
        a2 = fd3d_H[(size_t)(k + 1)*m + j];
        fd3d_H[(size_t)k*m + j] = cs[k]*a1 + sn[k]*a2;
        fd3d_H[(size_t)(k + 1)*m + j] = -sn[k]*a1 + cs[k]*a2;
      }
      a1 = fd3d_H[(size_t)j*m + j];
      a2 = fd3d_H[(size_t)(j + 1)*m + j];
      rr = sqrt(a1*a1 + a2*a2);
      cs[j] = rr > 0 ? a1/rr : 1.0;
      sn[j] = rr > 0 ? a2/rr : 0.0;
      fd3d_H[(size_t)j*m + j] = rr;
      fd3d_H[(size_t)(j + 1)*m + j] = 0.0;
      g[j + 1] = -sn[j]*g[j];
      g[j] = cs[j]*g[j];
      if(fabs(g[j + 1]) <= 1e-13*bnorm){
        j++;
        break;
      }
    }
    for(jj = j - 1; jj >= 0; jj--){                           /* back substitution, then the update of V */
      s = g[jj];
      for(k = jj + 1; k < j; k++)
        s -= fd3d_H[(size_t)jj*m + k]*y[k];
      y[jj] = s/fd3d_H[(size_t)jj*m + jj];
    }
    memset(w, 0, sizeof(double)*n);
    for(k = 0; k < j; k++)
      for(i = 0; i < n; i++)
        w[i] += Vk[(size_t)k*n + i]*y[k];
    pre(ctx, w, z);
    for(i = 0; i < n; i++)
      V[i] += z[i];
  }
  if(mask)
    mask(ctx, V);
  free(r);
  free(w);
  free(z);
  free(Vk);
  free(fd3d_H);
  return it;
}

/* what fd3d_surf_A and fd3d_surf_precond need, for fd3d_gmres */
struct surf_ctx {
  struct fd3d_layer *ly;
  int nl;
  double hw;
  const double *Es;
  double _Complex *S3, *P3;
};
/* the operator of the surface solve in the form fd3d_gmres calls (ctx: a struct surf_ctx) */
static void surf_op(void *ctx, const double *v, double *out)
{
  struct surf_ctx *x = (struct surf_ctx *)ctx;
  fd3d_surf_A(x->ly, x->nl, x->hw, x->Es, v, out, x->S3, x->P3);
}
/* its preconditioner */
static void surf_pre(void *ctx, const double *v, double *out)
{
  struct surf_ctx *x = (struct surf_ctx *)ctx;
  fd3d_surf_precond(x->ly, v, out, x->S3);
}
/* solves A V3 = rhs (V3: initial guess in, solution out) by GMRES, or with -fd_surf_jacobi by damped Jacobi sweeps; returns the number of iterations */
int fd3d_surf_solve(struct fd3d_layer *ly, int nl, double hw, const double Es[3], const double *rhs, double *V3,
    double _Complex *S3, double _Complex *P3, double *tmps)
{
  struct surf_ctx x;
  int ns = ly->ns, nys = ly->nys, i, inner, c;
  double chi, vmi, diag, dv;
  size_t ii;
  if(fd_opt.surf_jacobi){
    for(inner = 0; inner < 500; inner++){
      chi = 0.0;
      vmi = 1e-30;
      fd3d_surf_A(ly, nl, hw, Es, V3, tmps, S3, P3);
      for(c = 0; c < 3; c++)
        for(i = 0; i < ns; i++){
          ii = (size_t)c*ns + i;
          diag = hw*ly->self_c[(size_t)c*nys + i % nys] - (nl ? 0.5*Es[c] : 0.0);
          dv = (rhs[ii] - tmps[ii])/diag;
          V3[ii] += dv;
          if(fabs(dv) > chi)
            chi = fabs(dv);
          if(fabs(V3[ii]) > vmi)
            vmi = fabs(V3[ii]);
        }
      if(chi <= 1e-13*vmi)
        break;
    }
    return inner + 1;
  }
  fd3d_surf_precond_setup(ly, nl, hw, Es);
  x.ly = ly;
  x.nl = nl;
  x.hw = hw;
  x.Es = Es;
  x.S3 = S3;
  x.P3 = P3;
  return fd3d_gmres(3*ns, (void *)&x, surf_op, surf_pre, NULL, rhs, V3);
}
/* one fine step of a fault with the virtual surface: fault solve and preconditioned GMRES for the
   surface's zero traction, alternated to convergence; then slip, state and both histories */
int fd3d_step_surf(struct fd3d *f, const double *load)
{
  struct fd3d_layer *ly = f->layer;
  const struct fd3d_tab *t = f->t;
  int N = f->N, ns = ly->ns, nz = ly->nz, nys = ly->nys, i, l, it, inner, c, r, itot = 0, lmax = ly->L < ly->nhist + 1 ? ly->L : ly->nhist + 1;
  size_t Mh = ly->Mh, nfs = (size_t)nys*nz, m, Q = Mh*nys;
  double dt = t->dt, hw = f->nl ? 0.5 : 1.0, Es[3];
  double *Hx = calloc(N, sizeof(double)), *Hn = calloc(N, sizeof(double)), *V3 = malloc(sizeof(double)*3*ns), *Vp = malloc(sizeof(double)*N);
  double *rhs = malloc(sizeof(double)*3*ns), *tmpf = malloc(sizeof(double)*N), *tmps = malloc(sizeof(double)*3*ns);
  double _Complex *Xs = malloc(sizeof(double _Complex)*Mh*nys), *Xf = malloc(sizeof(double _Complex)*Mh*nz);
  double _Complex *Ys = malloc(sizeof(double _Complex)*3*Mh*nys), *Yf = malloc(sizeof(double _Complex)*2*Mh*nz);
  double _Complex *S3 = malloc(sizeof(double _Complex)*3*Q), *P3 = malloc(sizeof(double _Complex)*3*Q);
  double *thbuf = (f->law == 1) ? malloc(sizeof(double)*N) : NULL, *dend = malloc(sizeof(double)*N), *tnst = malloc(sizeof(double)*N);
  int slot;
  _Complex double *Yt;
  double ch;
  double vm;
  double *Hf;
  double *vms;
  double *vmf;
  Es[0] = Es[1] = 0.5*t->rho*t->cT;
  Es[2] = 0.5*t->rho*t->cL;
  fd3d_step_begin(f, load);
  memcpy(ly->Vold3, ly->V3, sizeof(double)*3*ns);
  /* ---- known parts ---- */
  memset(Ys, 0, sizeof(double _Complex)*3*Mh*nys);
  memset(Yf, 0, sizeof(double _Complex)*2*Mh*nz);
  for(c = 0; c < 3; c++)
    fd3d_layer_rows_hat(ly, ly->delta3 + (size_t)c*ns, S3 + (size_t)c*Q);
  fd3d_surf_apply_rows(ly, 1, 0, S3, 1.0, Ys);                                         /* statics */
  fd3d_fault_rows_hat(ly, f->delta, Xf);
  for(r = 0; r < 3; r++)
    fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][1], Xf, Ys + (size_t)r*Mh*nys);
  for(c = 0; c < 3; c++){
    fd3d_layer_rows_hat(ly, ly->delta3 + (size_t)c*ns, Xs);
    if(!f->static_fn)
      fd3d_lxp_apply(ly, nz, nys, ly->Tsf[0][c][1], Xs, Yf);
    if(!ly->static_n_fn)
      fd3d_lxp_apply(ly, nz, nys, ly->Tsf[1][c][1], Xs, Yf + Mh*nz);
  }
  for(l = 2; l <= lmax; l++){
    slot = (ly->hk - (l - 1) + 2*ly->L) % ly->L;
    fd3d_surf_apply_rows(ly, 0, l - 1, ly->hsx3 + (size_t)slot*3*Q, 1.0, Ys);
    for(r = 0; r < 3; r++)
      fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][0] + (size_t)(l - 1)*ly->nk*nfs, ly->hfx + (size_t)slot*Mh*nz, Ys + (size_t)r*Mh*nys);
    for(c = 0; c < 3; c++)
      for(r = 0; r < 2; r++)
        fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][0] + (size_t)(l - 1)*ly->nk*nfs, ly->hsx3 + ((size_t)slot*3 + c)*Mh*nys, Yf + (size_t)r*Mh*nz);
  }
  if(f->nl){
    Yt = malloc(sizeof(double _Complex)*3*Mh*nys);
    for(c = 0; c < 3; c++)
      fd3d_layer_rows_hat(ly, ly->Vold3 + (size_t)c*ns, S3 + (size_t)c*Q);
    fd3d_surf_apply_rows(ly, 2, 0, S3, 0.5, Ys);
    fd3d_fault_rows_hat(ly, f->Vold, Xf);
    memset(Yt, 0, sizeof(double _Complex)*3*Mh*nys);
    for(r = 0; r < 3; r++)
      fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][2], Xf, Yt + (size_t)r*Mh*nys);
    for(m = 0; m < 3*Mh*nys; m++)
      Ys[m] += 0.5*Yt[m];
    free(Yt);
    Yt = malloc(sizeof(double _Complex)*2*Mh*nz);
    memset(Yt, 0, sizeof(double _Complex)*2*Mh*nz);
    for(c = 0; c < 3; c++){
      fd3d_layer_rows_hat(ly, ly->Vold3 + (size_t)c*ns, Xs);
      for(r = 0; r < 2; r++)
        fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs, Yt + (size_t)r*Mh*nz);
    }
    for(m = 0; m < 2*Mh*nz; m++)
      Yf[m] += 0.5*Yt[m];
    free(Yt);
  }
  fd3d_surf_reduce(ly, Ys, 3*Mh*nys);
  fd3d_surf_reduce(ly, Yf, 2*Mh*nz);
  memset(ly->H3, 0, sizeof(double)*3*ns);
  for(c = 0; c < 3; c++){
    fd3d_lx_inv(ly, nys, Ys + (size_t)c*Mh*nys, ly->nxs, 1, 1.0, ly->H3 + (size_t)c*ns);
    if(f->nl)
      for(i = 0; i < ns; i++)
        ly->H3[(size_t)c*ns + i] += 0.5*Es[c]*ly->Vold3[(size_t)c*ns + i];
  }
  fd3d_lx_inv(ly, nz, Yf, ly->nx, ly->m, 1.0, Hx);
  fd3d_lx_inv(ly, nz, Yf + Mh*nz, ly->nx, ly->m, 1.0, Hn);
  /* ---- iterate fault and surface ---- */
  memcpy(V3, ly->Vold3, sizeof(double)*3*ns);
  f->thnew = thbuf;
  for(it = 0; it < 200; it++){
    ch = 0.0;
    vm = 1e-30;
    Hf = malloc(sizeof(double)*N);
    memset(Yf, 0, sizeof(double _Complex)*2*Mh*nz);
    for(c = 0; c < 3; c++){
      fd3d_layer_rows_hat(ly, V3 + (size_t)c*ns, Xs);
      for(r = 0; r < 2; r++)
        fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs, Yf + (size_t)r*Mh*nz);
    }
    fd3d_surf_reduce(ly, Yf, 2*Mh*nz);
    memcpy(Hf, Hx, sizeof(double)*N);
    fd3d_lx_inv(ly, nz, Yf, ly->nx, ly->m, hw, Hf);
    memcpy(ly->tn, Hn, sizeof(double)*N);
    fd3d_lx_inv(ly, nz, Yf + Mh*nz, ly->nx, ly->m, hw, ly->tn);
    if(ly->static_n_fn){
      /* exact static normal traction of the slip at the end of the step (current fault rates) */
      for(i = 0; i < N; i++)
        dend[i] = f->delta[i] + (f->nl ? 0.5*dt*(f->Vold[i] + f->V[i]) : dt*f->V[i]);
      ly->static_n_fn(ly->static_n_ctx, dend, tnst);
      for(i = 0; i < N; i++)
        ly->tn[i] += tnst[i];
    }
    if(ly->normal_coupling)
      for(i = 0; i < N; i++){
        f->sigma[i] = ly->sig0[i] - ly->tn[i];
        if(f->sigma[i] < 0.0)
          f->sigma[i] = 0.0;
      }
    memcpy(Vp, f->V, sizeof(double)*N);
    itot += fd3d_step_solve_g(f, Hf, it > 0 ? Vp : NULL, NULL);
    free(Hf);
    /* surface: zero traction, Jacobi with the self coefficients */
    memset(Ys, 0, sizeof(double _Complex)*3*Mh*nys);
    fd3d_fault_rows_hat(ly, f->V, Xf);
    for(r = 0; r < 3; r++)
      fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][2], Xf, Ys + (size_t)r*Mh*nys);
    fd3d_surf_reduce(ly, Ys, 3*Mh*nys);
    for(i = 0; i < 3*ns; i++)
      rhs[i] = -ly->H3[i];
    for(c = 0; c < 3; c++)
      fd3d_lx_inv(ly, nys, Ys + (size_t)c*Mh*nys, ly->nxs, 1, -hw, rhs + (size_t)c*ns);
    inner = fd3d_surf_solve(ly, f->nl, hw, Es, rhs, V3, S3, P3, tmps);
    ly->n_inner += inner;
    for(i = 0; i < 3*ns; i++){
      if(fabs(V3[i] - ly->V3[i]) > ch)
        ch = fabs(V3[i] - ly->V3[i]);
      if(fabs(V3[i]) > vm)
        vm = fabs(V3[i]);
    }
    memcpy(ly->V3, V3, sizeof(double)*3*ns);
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
  f->thnew = NULL;
  if(thbuf){
    memcpy(f->theta, thbuf, sizeof(double)*N);
    free(thbuf);
  }
  /* ---- finish ---- */
  memset(Yf, 0, sizeof(double _Complex)*2*Mh*nz);
  for(c = 0; c < 3; c++){
    fd3d_layer_rows_hat(ly, ly->V3 + (size_t)c*ns, Xs);
    for(r = 0; r < 2; r++)
      fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs, Yf + (size_t)r*Mh*nz);
  }
  fd3d_surf_reduce(ly, Yf, 2*Mh*nz);
  memset(tmpf, 0, sizeof(double)*N);
  fd3d_lx_inv(ly, nz, Yf, ly->nx, ly->m, hw, tmpf);
  for(i = 0; i < N; i++)
    f->H[i] += Hx[i] + tmpf[i];
  memcpy(ly->tn, Hn, sizeof(double)*N);
  fd3d_lx_inv(ly, nz, Yf + Mh*nz, ly->nx, ly->m, hw, ly->tn);
  {
    slot = ly->hk % ly->L;
    vms = malloc(sizeof(double)*3*ns);
    vmf = malloc(sizeof(double)*N);
    for(i = 0; i < 3*ns; i++){
      vms[i] = f->nl ? 0.5*(ly->Vold3[i] + ly->V3[i]) : ly->V3[i];
      ly->delta3[i] += vms[i]*dt;
    }
    for(i = 0; i < N; i++)
      vmf[i] = f->nl ? 0.5*(f->Vold[i] + f->V[i]) : f->V[i];
    for(c = 0; c < 3; c++)
      fd3d_layer_rows_hat(ly, vms + (size_t)c*ns, ly->hsx3 + ((size_t)slot*3 + c)*Mh*nys);
    fd3d_fault_rows_hat(ly, vmf, ly->hfx + (size_t)slot*Mh*nz);
    ly->hk = (ly->hk + 1) % ly->L;
    if(ly->nhist < ly->L)
      ly->nhist++;
    free(vms);
    free(vmf);
  }
  fd3d_step_end(f);
  if(ly->static_n_fn){
    ly->static_n_fn(ly->static_n_ctx, f->delta, tnst);
    for(i = 0; i < N; i++)
      ly->tn[i] += tnst[i];
  }
  if(ly->normal_coupling)
    for(i = 0; i < N; i++){
      f->sigma[i] = ly->sig0[i] - ly->tn[i];
      if(f->sigma[i] < 0.0)
        f->sigma[i] = 0.0;
    }
  free(Hx);
  free(Hn);
  free(V3);
  free(Vp);
  free(rhs);
  free(tmpf);
  free(tmps);
  free(Xs);
  free(Xf);
  free(Ys);
  free(Yf);
  free(S3);
  free(P3);
  free(dend);
  free(tnst);
  return itot;
}
