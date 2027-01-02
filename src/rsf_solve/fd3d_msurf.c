/* 3-D fully dynamic extension, several faults of the same strike with one virtual surface; see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- several faults with one virtual surface (fd_plan.md G3b) ----------------
   Faults sharing the strike direction x and one along-strike lattice (same nx, x0f), each with
   its own dip, top line and slip sign; one surface of graded rows. The surface tables and
   state live in the first fault's layer, each further fault has its own fault <-> surface
   tables (surface-surface tables skipped). Fault <-> fault coupling: the dense whole-space
   tables of fd3d_multi (the virtual surface supplies the free surface for them too). */
struct fd3d_msurf *fd3d_msurf_create(int nf, struct fd3d **f, const double *ytop, const double *ztop, const double *dip_deg,
    const double *fsign, int fcomp, double x0f, int m, int nxs, int nys, double xs0,
    const double *yc, const double *wy, int L)
{
  struct fd3d_msurf *s = calloc(1, sizeof(*s));
  struct fd3d_mplane g[FD3D_MULTI_MAX];
  int k, q;
  double F[3][3];
  struct fd3d_layer *ly;
  double cut;
  int nys_2;
  int nz;
  int nkk;
  int Lk;
  int q2;
  int j;
  int kk;
  int l;
  int r;
  int cc;
  int ncut;
  size_t nfs;
  double taper;
  double dd;
  double w;
  size_t efs;
  size_t esf;
  if(nf < 1 || nf > FD3D_MULTI_MAX){
    free(s);
    return NULL;
  }
  s->nf = nf;
  for(k = 0; k < nf; k++){
    s->f[k] = f[k];
    s->fsg[k] = fsign[k];
    if(f[k]->t->nx != f[0]->t->nx){
      free(s);
      return NULL;
    }        /* one along-strike lattice */
    fd3d_frame_fault(dip_deg[k], F);
    memset(&g[k], 0, sizeof(g[k]));
    g[k].dx = f[k]->t->dx;
    g[k].comp = fcomp;
    for(q = 0; q < 3; q++){
      g[k].E[0][q] = F[0][q];
      g[k].E[1][q] = F[1][q];
      g[k].E[2][q] = F[2][q];
    }
    g[k].O[0] = x0f;
    g[k].O[1] = ytop[k];
    g[k].O[2] = ztop[k];       /* cell (0, 0): top row, first column */
  }
  if(nf > 1){
    s->mx = fd3d_multi_create(nf, f, g);
    if(!s->mx){
      free(s);
      return NULL;
    }
  }
  for(k = 0; k < nf; k++){
    fd3d_g_surf_skip_T2 = (k > 0);
    s->ly[k] = fd3d_surf_create_rows(f[k], x0f, ytop[k], ztop[k], dip_deg[k], fcomp, m, nxs, nys, xs0, yc, wy, L, fsign[k]);
    fd3d_g_surf_skip_T2 = 0;
    if(!s->ly[k] || s->ly[k]->Mx != s->ly[0]->Mx){
      fd3d_msurf_free(s);
      return NULL;
    }
    f[k]->layer = s->ly[k];
    if(fd_opt.msurf_cut > 0.0){
      /* experiment (fd_plan.md H2, "local exact, far approximate"): fault k does not interact
         with surface rows farther than the cutoff from its trace (horizontal distance): their
         fault-to-surface tables (all parts) and surface-to-fault tables (dynamic parts) are
         zeroed; the statics stay exact through Is */
      ly = s->ly[k];
      cut = fd_opt.msurf_cut;
      nys_2 = ly->nys;
      nz = ly->nz;
      nkk = ly->nk;
      Lk = ly->L;
      ncut = 0;
      nfs = (size_t)nys_2*nz;
      taper = fd_opt.msurf_taper;
      for(q2 = 0; q2 < nys_2; q2++){
        /* weight 1 within the cutoff, a cosine taper over the next `taper` metres, 0 beyond */
        dd = fabs(ly->yc[q2] - ytop[k]);
        w = (dd <= cut) ? 1.0 : ((taper > 0.0 && dd < cut + taper) ? 0.5*(1.0 + cos(M_PI*(dd - cut)/taper)) : 0.0);
        if(w >= 1.0)
          continue;
        if(w == 0.0)
          ncut++;
        for(j = 0; j < nz; j++)
          for(kk = 0; kk < nkk; kk++){
            efs = (size_t)kk*nfs + (size_t)q2*nz + j;
            esf = (size_t)kk*nfs + (size_t)j*nys_2 + q2;
            for(r = 0; r < 3; r++){
              for(l = 0; l < Lk; l++)
                ly->Tfs[r][0][(size_t)l*nkk*nfs + efs] *= w;
              ly->Tfs[r][1][efs] *= w;
              ly->Tfs[r][2][efs] *= w;
            }
            for(r = 0; r < 2; r++)
              for(cc = 0; cc < 3; cc++){
                for(l = 0; l < Lk; l++)
                  ly->Tsf[r][cc][0][(size_t)l*nkk*nfs + esf] *= w;
                ly->Tsf[r][cc][2][esf] *= w;
              }
          }
      }
      fprintf(stderr, "fd3d_msurf: fault %d sees %d of %d surface rows (cutoff %g m from its trace)\n", k, nys_2 - ncut, nys_2, cut);
    }
  }
  return s;
}

/* free a several-fault system with one virtual surface */
void fd3d_msurf_free(struct fd3d_msurf *s)
{
  if(!s)
    return;
  if(s->mx)
    fd3d_multi_free(s->mx);
  free(s);
}

#define AA_M 5                                   /* earlier iterates kept by the Anderson acceleration */
/* one fine step of several faults sharing one virtual surface (G3b): fault solves and the surface's
   zero-traction GMRES alternate to convergence, as in fd3d_step_surf */
int fd3d_msurf_step(struct fd3d_msurf *s, double **load)
{
  int aa_n = 0, aa_i;                            /* Anderson acceleration of the fault-surface iteration */
  double *aa_dF[AA_M], *aa_dG[AA_M], *aa_f, *aa_g;
  struct fd3d_layer *L0 = s->ly[0];
  const struct fd3d_tab *t = s->f[0]->t;
  int nf = s->nf, ns = L0->ns, nys = L0->nys, i, l, it, inner, c, r, k, q, j, itot = 0, lmax = L0->L < L0->nhist + 1 ? L0->L : L0->nhist + 1, nl = s->f[0]->nl;
  size_t Mh = L0->Mh, m, Q = Mh*nys;
  double dt = t->dt, hw = nl ? 0.5 : 1.0, Es[3];
  double *V3 = malloc(sizeof(double)*3*ns), *rhs = malloc(sizeof(double)*3*ns), *tmps = malloc(sizeof(double)*3*ns);
  double _Complex *Xs = malloc(sizeof(double _Complex)*Mh*nys), *Ys = malloc(sizeof(double _Complex)*3*Mh*nys);
  double _Complex *S3 = malloc(sizeof(double _Complex)*3*Q), *P3 = malloc(sizeof(double _Complex)*3*Q);
  double *Hx[FD3D_MULTI_MAX], *Hn[FD3D_MULTI_MAX], *Kx[FD3D_MULTI_MAX], *Kn[FD3D_MULTI_MAX], *Vp[FD3D_MULTI_MAX], *thb[FD3D_MULTI_MAX];
  double _Complex *Xf[FD3D_MULTI_MAX], *Yf[FD3D_MULTI_MAX];
  double * dl[8];
  int N;
  int nz;
  struct fd3d_layer *ly;
  size_t nfs;
  int slot;
  _Complex double *Yt;
  _Complex double *Yt2;
  struct fd3d_mpair *cp;
  double sg;
  double sn;
  int nr;
  int nsr;
  double a;
  double b;
  double ch;
  double vm;
  struct fd3d *f;
  double *Hf;
  double *tnc;
  double * dend[8];
  double *o;
  int nq;
  double *fk;
  int aa_slot;
  double A[5][5];
  double rhsg[5];
  double gam[5];
  double sdot;
  double fct;
  int e;
  double *vms;
  double *tmpf;
  double *vmf;
  int i0;
  int i1;
  int dist;
  Es[0] = Es[1] = 0.5*t->rho*t->cT;
  Es[2] = 0.5*t->rho*t->cL;
  /* exact statics over all faults (shear), as fd3d_multi_step */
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
    N = s->f[k]->N;
    nz = s->ly[k]->nz;
    fd3d_step_begin(s->f[k], load ? load[k] : NULL);
    Hx[k] = calloc(N, sizeof(double));
    Hn[k] = calloc(N, sizeof(double));
    Kx[k] = calloc(N, sizeof(double));
    Kn[k] = calloc(N, sizeof(double));
    Vp[k] = malloc(sizeof(double)*N);
    thb[k] = (s->f[k]->law == 1) ? malloc(sizeof(double)*N) : NULL;
    Xf[k] = malloc(sizeof(double _Complex)*Mh*nz);
    Yf[k] = calloc(2*Mh*nz, sizeof(double _Complex));
  }
  memcpy(L0->Vold3, L0->V3, sizeof(double)*3*ns);
  /* ---- known parts: surface <- surface and all faults; fault k <- surface ---- */
  memset(Ys, 0, sizeof(double _Complex)*3*Mh*nys);
  for(c = 0; c < 3; c++)
    fd3d_layer_rows_hat(L0, L0->delta3 + (size_t)c*ns, S3 + (size_t)c*Q);
  fd3d_surf_apply_rows(L0, 1, 0, S3, 1.0, Ys);
  for(k = 0; k < nf; k++){
    ly = s->ly[k];
    nz = ly->nz;
    nfs = (size_t)nys*nz;
    fd3d_fault_rows_hat(ly, s->f[k]->delta, Xf[k]);
    for(r = 0; r < 3; r++)
      fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][1], Xf[k], Ys + (size_t)r*Mh*nys);
    for(c = 0; c < 3; c++){
      fd3d_layer_rows_hat(L0, L0->delta3 + (size_t)c*ns, Xs);
      if(!s->f[k]->static_fn)
        fd3d_lxp_apply(ly, nz, nys, ly->Tsf[0][c][1], Xs, Yf[k]);
      if(!ly->static_n_fn)
        fd3d_lxp_apply(ly, nz, nys, ly->Tsf[1][c][1], Xs, Yf[k] + Mh*nz);
    }
    for(l = 2; l <= lmax; l++){
      slot = (L0->hk - (l - 1) + 2*L0->L) % L0->L;
      if(k == 0)
        fd3d_surf_apply_rows(L0, 0, l - 1, L0->hsx3 + (size_t)slot*3*Q, 1.0, Ys);
      for(r = 0; r < 3; r++)
        fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][0] + (size_t)(l - 1)*ly->nk*nfs, ly->hfx + (size_t)slot*Mh*nz, Ys + (size_t)r*Mh*nys);
      for(c = 0; c < 3; c++)
        for(r = 0; r < 2; r++)
          fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][0] + (size_t)(l - 1)*ly->nk*nfs, L0->hsx3 + ((size_t)slot*3 + c)*Mh*nys, Yf[k] + (size_t)r*Mh*nz);
    }
    if(nl){
      Yt = calloc(3*Mh*nys, sizeof(double _Complex));
      Yt2 = calloc(2*Mh*nz, sizeof(double _Complex));
      fd3d_fault_rows_hat(ly, s->f[k]->Vold, Xf[k]);
      for(r = 0; r < 3; r++)
        fd3d_lxp_apply(ly, nys, nz, ly->Tfs[r][2], Xf[k], Yt + (size_t)r*Mh*nys);
      for(m = 0; m < 3*Mh*nys; m++)
        Ys[m] += 0.5*Yt[m];
      for(c = 0; c < 3; c++){
        fd3d_layer_rows_hat(L0, L0->Vold3 + (size_t)c*ns, Xs);
        for(r = 0; r < 2; r++)
          fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs, Yt2 + (size_t)r*Mh*nz);
      }
      for(m = 0; m < 2*Mh*nz; m++)
        Yf[k][m] += 0.5*Yt2[m];
      free(Yt);
      free(Yt2);
    }
    fd3d_surf_reduce(ly, Yf[k], 2*Mh*nz);
    fd3d_lx_inv(ly, nz, Yf[k], ly->nx, ly->m, 1.0, Hx[k]);
    fd3d_lx_inv(ly, nz, Yf[k] + Mh*nz, ly->nx, ly->m, 1.0, Hn[k]);
  }
  if(nl){
    for(c = 0; c < 3; c++)
      fd3d_layer_rows_hat(L0, L0->Vold3 + (size_t)c*ns, S3 + (size_t)c*Q);
    fd3d_surf_apply_rows(L0, 2, 0, S3, 0.5, Ys);
  }
  fd3d_surf_reduce(L0, Ys, 3*Mh*nys);
  memset(L0->H3, 0, sizeof(double)*3*ns);
  for(c = 0; c < 3; c++){
    fd3d_lx_inv(L0, nys, Ys + (size_t)c*Mh*nys, L0->nxs, 1, 1.0, L0->H3 + (size_t)c*ns);
    if(nl)
      for(i = 0; i < ns; i++)
        L0->H3[(size_t)c*ns + i] += 0.5*Es[c]*L0->Vold3[(size_t)c*ns + i];
  }
  /* fault <- fault (dense whole-space tables, slip signs fsg): statics (unless exact), lags >= 2, NL half */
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
            a = 0.0;
            b = 0.0;
            for(j = 0; j < nsr; j++){
              a += cp->Ks[(size_t)(i - i0)*nsr + j]*s->f[q]->delta[j];
              b += cp->Kn[(size_t)(i - i0)*nsr + j]*s->f[q]->delta[j];
            }
            Kx[k][i] += sg*a;
            Kn[k][i] += sn*b;
          }
        fd3d_mx_hist(s->mx, k, q, sg, sn, Kx[k], Kn[k]);   /* lags >= 2 (own rows; gate 2) */
        if(nl && cp->has_k1)
          for(i = i0; i < i1; i++){
            a = 0.0;
            b = 0.0;
            for(j = 0; j < nsr; j++){
              a += cp->K1s[(size_t)(i - i0)*nsr + j]*s->f[q]->Vold[j];
              b += cp->K1n[(size_t)(i - i0)*nsr + j]*s->f[q]->Vold[j];
            }
            Kx[k][i] += 0.5*sg*a;
            Kn[k][i] += 0.5*sn*b;
          }
      }
  if(s->mx)
    for(k = 0; k < nf; k++){
      fd3d_multi_gather(s->mx, k, Kx[k]);
      fd3d_multi_gather(s->mx, k, Kn[k]);
    }
  /* ---- iterate faults and surface ---- */
  memcpy(V3, L0->Vold3, sizeof(double)*3*ns);
  for(k = 0; k < nf; k++)
    s->f[k]->thnew = thb[k];
  aa_f = malloc(sizeof(double)*3*L0->ns);
  aa_g = malloc(sizeof(double)*3*L0->ns);
  for(aa_i = 0; aa_i < AA_M; aa_i++){
    aa_dF[aa_i] = calloc(3*L0->ns, sizeof(double));
    aa_dG[aa_i] = calloc(3*L0->ns, sizeof(double));
  }
  for(it = 0; it < 200; it++){
    ch = 0.0;
    vm = 1e-30;
    for(k = 0; k < nf; k++){
      f = s->f[k];
      ly = s->ly[k];
      N = f->N;
      nz = ly->nz;
      Hf = malloc(sizeof(double)*N);
      tnc = calloc(N, sizeof(double));
      memset(Yf[k], 0, sizeof(double _Complex)*2*Mh*nz);
      for(c = 0; c < 3; c++){
        fd3d_layer_rows_hat(L0, V3 + (size_t)c*ns, Xs);
        for(r = 0; r < 2; r++)
          fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs, Yf[k] + (size_t)r*Mh*nz);
      }
      fd3d_surf_reduce(ly, Yf[k], 2*Mh*nz);
      for(i = 0; i < N; i++)
        Hf[i] = Hx[k][i] + Kx[k][i];
      fd3d_lx_inv(ly, nz, Yf[k], ly->nx, ly->m, hw, Hf);
      memcpy(ly->tn, Hn[k], sizeof(double)*N);
      fd3d_lx_inv(ly, nz, Yf[k] + Mh*nz, ly->nx, ly->m, hw, ly->tn);
      for(i = 0; i < N; i++)
        ly->tn[i] += Kn[k][i];
      dist = 0;
      if(s->mx)
        for(q = 0; q < nf; q++){                 /* the current step's fault <- fault term */
          cp = &s->mx->c[q][k];
          if(q == k || !cp->has_k1)
            continue;
          fd3d_multi_rows(s->mx, k, &i0, &i1);
          dist = 1;
          for(i = i0; i < i1; i++){
            a = 0.0;
            b = 0.0;
            for(j = 0; j < cp->ns; j++){
              a += cp->K1s[(size_t)(i - i0)*cp->ns + j]*s->f[q]->V[j];
              b += cp->K1n[(size_t)(i - i0)*cp->ns + j]*s->f[q]->V[j];
            }
            Hf[i] += hw*s->fsg[k]*s->fsg[q]*a;
            tnc[i] += hw*s->fsg[q]*b;
          }
        }
      if(dist){                                  /* MPI: own rows above, gathered */
        fd3d_multi_gather(s->mx, k, Hf);
        fd3d_multi_gather(s->mx, k, tnc);
      }
      for(i = 0; i < N; i++)
        ly->tn[i] += tnc[i];
      if(s->static_n_fn){                                /* exact static normal traction at the end of the step (all faults) */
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
    }
    /* surface: zero traction, Jacobi with the self coefficients */
    memset(Ys, 0, sizeof(double _Complex)*3*Mh*nys);
    for(k = 0; k < nf; k++){
      ly = s->ly[k];
      fd3d_fault_rows_hat(ly, s->f[k]->V, Xf[k]);
      for(r = 0; r < 3; r++)
        fd3d_lxp_apply(ly, nys, ly->nz, ly->Tfs[r][2], Xf[k], Ys + (size_t)r*Mh*nys);
    }
    fd3d_surf_reduce(L0, Ys, 3*Mh*nys);
    for(i = 0; i < 3*ns; i++)
      rhs[i] = -L0->H3[i];
    for(c = 0; c < 3; c++)
      fd3d_lx_inv(L0, nys, Ys + (size_t)c*Mh*nys, L0->nxs, 1, -hw, rhs + (size_t)c*ns);
    inner = fd3d_surf_solve(L0, nl, hw, Es, rhs, V3, S3, P3, tmps);
    L0->n_inner += inner;
    if(fd_opt.surf_aa){
      /* Anderson acceleration of the fault-surface fixed point (fd_plan.md H4): x = the surface
         rates fed into the fault solves, g = the surface rates that come back; with the
         differences of the last aa_m residuals f = g - x, the next x is g - dG gamma where gamma
         minimises |f - dF gamma| (the fixed point is unchanged; -fd_surf_aa 0 turns it off) */
      int n3 = 3*ns, mm = aa_n < AA_M ? aa_n : AA_M, a2, b2;
      fk = malloc(sizeof(double)*n3);
      for(i = 0; i < n3; i++)
        fk[i] = V3[i] - L0->V3[i];
      if(aa_n > 0){
        aa_slot = (aa_n - 1) % AA_M;                      /* differences against the previous iterate */
        for(i = 0; i < n3; i++){
          aa_dF[aa_slot][i] = fk[i] - aa_f[i];
          aa_dG[aa_slot][i] = V3[i] - aa_g[i];
        }
      }
      memcpy(aa_f, fk, sizeof(double)*n3);
      memcpy(aa_g, V3, sizeof(double)*n3);
      if(mm > 0){
        for(a2 = 0; a2 < mm; a2++){
          for(b2 = 0; b2 < mm; b2++){
            sdot = 0.0;
            for(i = 0; i < n3; i++)
              sdot += aa_dF[a2][i]*aa_dF[b2][i];
            A[a2][b2] = sdot;
          }
          {
            sdot = 0.0;
            for(i = 0; i < n3; i++)
              sdot += aa_dF[a2][i]*fk[i];
            rhsg[a2] = sdot;
          }
          A[a2][a2] *= 1.0 + 1e-10;
        }
        /* small symmetric system by Gaussian elimination */
        for(a2 = 0; a2 < mm; a2++){
          for(b2 = a2 + 1; b2 < mm; b2++){
            fct = A[a2][a2] != 0.0 ? A[b2][a2]/A[a2][a2] : 0.0;
            for(e = a2; e < mm; e++)
              A[b2][e] -= fct*A[a2][e];
            rhsg[b2] -= fct*rhsg[a2];
          }
        }
        for(a2 = mm - 1; a2 >= 0; a2--){
          sdot = rhsg[a2];
          for(b2 = a2 + 1; b2 < mm; b2++)
            sdot -= A[a2][b2]*gam[b2];
          gam[a2] = A[a2][a2] != 0.0 ? sdot/A[a2][a2] : 0.0;
        }
        for(a2 = 0; a2 < mm; a2++)
          if(isfinite(gam[a2]))
            for(i = 0; i < n3; i++)
              V3[i] -= gam[a2]*aa_dG[a2][i];
      }
      aa_n++;
      free(fk);
    }
    for(i = 0; i < 3*ns; i++){
      if(fabs(V3[i] - L0->V3[i]) > ch)
        ch = fabs(V3[i] - L0->V3[i]);
      if(fabs(V3[i]) > vm)
        vm = fabs(V3[i]);
    }
    memcpy(L0->V3, V3, sizeof(double)*3*ns);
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
  for(aa_i = 0; aa_i < AA_M; aa_i++){
    free(aa_dF[aa_i]);
    free(aa_dG[aa_i]);
  }
  free(aa_f);
  free(aa_g);
  L0->n_outer += it + 1;
  L0->n_steps++;
  if(fd_opt.debug_iters && (L0->n_steps % 20 == 0))
    fprintf(stderr, "fd3d_msurf_step %i: outer iterations %d (mean %.1f), inner mean %.1f\n",
        (int)L0->n_steps, it + 1, (double)L0->n_outer/L0->n_steps, (double)L0->n_inner/L0->n_steps);
  s->last_iters = it + 1;
  for(k = 0; k < nf; k++){
    s->f[k]->thnew = NULL;
    if(thb[k]){
      memcpy(s->f[k]->theta, thb[k], sizeof(double)*s->f[k]->N);
      free(thb[k]);
    }
  }
  /* ---- finish: faults' known parts, rings, fd3d_step_end ---- */
  {
    slot = L0->hk % L0->L;
    vms = malloc(sizeof(double)*3*ns);
    for(i = 0; i < 3*ns; i++){
      vms[i] = nl ? 0.5*(L0->Vold3[i] + L0->V3[i]) : L0->V3[i];
      L0->delta3[i] += vms[i]*dt;
    }
    for(c = 0; c < 3; c++)
      fd3d_layer_rows_hat(L0, vms + (size_t)c*ns, L0->hsx3 + ((size_t)slot*3 + c)*Mh*nys);
    free(vms);
    for(k = 0; k < nf; k++){
      f = s->f[k];
      ly = s->ly[k];
      N = f->N;
      nz = ly->nz;
      tmpf = calloc(N, sizeof(double));
      vmf = malloc(sizeof(double)*N);
      memset(Yf[k], 0, sizeof(double _Complex)*2*Mh*nz);
      for(c = 0; c < 3; c++){
        fd3d_layer_rows_hat(L0, L0->V3 + (size_t)c*ns, Xs);
        for(r = 0; r < 2; r++)
          fd3d_lxp_apply(ly, nz, nys, ly->Tsf[r][c][2], Xs, Yf[k] + (size_t)r*Mh*nz);
      }
      fd3d_surf_reduce(ly, Yf[k], 2*Mh*nz);
      fd3d_lx_inv(ly, nz, Yf[k], ly->nx, ly->m, hw, tmpf);
      for(i = 0; i < N; i++)
        f->H[i] += Hx[k][i] + Kx[k][i] + tmpf[i];
      dist = 0;
      if(s->mx)
        for(q = 0; q < nf; q++){                 /* the current step's fault <- fault term, final rates */
          cp = &s->mx->c[q][k];
          if(q == k || !cp->has_k1)
            continue;
          fd3d_multi_rows(s->mx, k, &i0, &i1);
          dist = 1;
          for(i = i0; i < i1; i++){
            a = 0.0;
            for(j = 0; j < cp->ns; j++)
              a += cp->K1s[(size_t)(i - i0)*cp->ns + j]*s->f[q]->V[j];
            f->H[i] += hw*s->fsg[k]*s->fsg[q]*a;
          }
        }
      if(dist)
        fd3d_multi_gather(s->mx, k, f->H);
      for(i = 0; i < N; i++)
        vmf[i] = nl ? 0.5*(f->Vold[i] + f->V[i]) : f->V[i];
      fd3d_fault_rows_hat(ly, vmf, ly->hfx + (size_t)slot*Mh*nz);
      if(s->mx)
        memcpy(s->mx->ring[k] + (size_t)(s->mx->hk % s->mx->Lb)*N, vmf, sizeof(double)*N);
      free(tmpf);
      free(vmf);
    }
    for(k = 0; k < nf; k++){
      s->ly[k]->hk = (L0->hk + 1) % L0->L;
      if(s->ly[k]->nhist < L0->L)
        s->ly[k]->nhist = L0->nhist + (L0->nhist < L0->L ? 1 : 0);
    }
    if(s->mx)
      s->mx->hk++;
  }
  for(k = 0; k < nf; k++){
    f = s->f[k];
    ly = s->ly[k];
    fd3d_step_end(f);
    if(ly->normal_coupling){
      /* normal traction at the end of the step: tn as last computed in the iteration */
      for(i = 0; i < f->N; i++){
        f->sigma[i] = ly->sig0[i] - ly->tn[i];
        if(f->sigma[i] < 0.0)
          f->sigma[i] = 0.0;
      }
    }
    free(Hx[k]);
    free(Hn[k]);
    free(Kx[k]);
    free(Kn[k]);
    free(Vp[k]);
    free(Xf[k]);
    free(Yf[k]);
  }
  free(V3);
  free(rhs);
  free(tmps);
  free(Xs);
  free(Ys);
  free(S3);
  free(P3);
  return itot;
}
