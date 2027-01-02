/* 3-D fully dynamic extension, lag tables of one plane and their 2-D Fourier transforms; see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- 2-D FFT from the 1-D plans ---------------- */
void fd3d_fft2(const struct fd3d_tab *t, double _Complex *a, int sign)
{
  fd3d_fft2_part(t, a, sign, t->Mx, 0, t->Mz);
}

/* fd3d_fft2 restricted to what the caller has or needs: the row transforms only for rows
   0 .. nrow - 1 (the others must be zero: a field on the lattice in a zero-padded grid), the column
   transforms only for columns j0 .. j0 + nj - 1 (the others are left after the row stage: for an
   inverse transform whose output is read in those columns only). The operations on the rows and
   columns done are those of the full transform, so the values there are bit-identical */
void fd3d_fft2_part(const struct fd3d_tab *t, double _Complex *a, int sign, int nrow, int j0, int nj)
{
  int i, j, Mx = t->Mx, Mz = t->Mz;
  double _Complex *col = (double _Complex *)malloc(sizeof(double _Complex)*(Mx > Mz ? Mx : Mz));
  double _Complex *out = (double _Complex *)malloc(sizeof(double _Complex)*(Mx > Mz ? Mx : Mz));
  for(i = 0; i < nrow; i++){                     /* rows: index j contiguous */
    fd_fft_exec(sign < 0 ? t->pz : t->iz, a + (size_t)i*Mz, out);
    memcpy(a + (size_t)i*Mz, out, sizeof(double _Complex)*Mz);
  }
  for(j = j0; j < j0 + nj; j++){
    for(i = 0; i < Mx; i++)
      col[i] = a[(size_t)i*Mz + j];
    fd_fft_exec(sign < 0 ? t->px : t->ix, col, out);
    for(i = 0; i < Mx; i++)
      a[(size_t)i*Mz + j] = out[i];
  }
  free(col);
  free(out);
}

/* rebuild the full spectrum of a real field from its half (double accumulator) */
void fd3d_from_half(const struct fd3d_tab *t, double _Complex *full)
{
  int i, j, Mx = t->Mx, Mz = t->Mz;
  for(i = 0; i < Mx; i++)
    for(j = Mz/2 + 1; j < Mz; j++)
      full[(size_t)i*Mz + j] = conj(full[(size_t)((Mx - i) % Mx)*Mz + (Mz - j)]);
}

/* place a table of element offsets (2 nx - 1) x (2 nz - 1) into the zero-padded FFT grid
   Mx x Mz (negative offsets wrapped) for the circulant products */
void fd3d_put_offsets(const struct fd3d_tab *t, const double *A, double _Complex *dst)
{
  /* A: (2 nx - 1) x (2 nz - 1), offset (di, dj) at [di + nx - 1][dj + nz - 1] -> FFT order */
  int i, j, nx = t->nx, nz = t->nz;
  memset(dst, 0, sizeof(double _Complex)*(size_t)t->Mx*t->Mz);
  for(i = -(nx - 1); i <= nx - 1; i++)
    for(j = -(nz - 1); j <= nz - 1; j++)
      dst[(size_t)((i + t->Mx) % t->Mx)*t->Mz + (j + t->Mz) % t->Mz] = A[(size_t)(i + nx - 1)*(2*nz - 1) + (j + nz - 1)];
}

/* in-plane traction along the slip for slip along grid axis 1 (comp 1, s31) or axis 2 (comp 2, s32) */
static double tab_kernel(int comp, double x1, double x2, double t, double a, double cL, double cT, double rho)
{
  double s[6];
  if(comp == 1)
    return fd3d_square_ramp(x1, x2, 0.0, t, a, cL, cT, rho);
  fd3d_rect_ramp_tensor(x1, x2, 0.0, t, a, a, cL, cT, rho, 2, s);
  return s[5];
}
static int tab_comp = 1;

/* the ramp response at time t for all element offsets of the table, S[i oz + j] at offset
   (i - (nx - 1), j - (nz - 1)) elements. For slip along axis 1 (fd3d_square_ramp: four quadrant
   kernels L_31/1 at the element's corners) neighbouring offsets share corners, so L_31/1 is
   evaluated once per corner of the (ox + 1) x (oz + 1) corner lattice and combined, four times
   fewer kernel evaluations (they were most of the table set-up). The corner coordinates are
   computed as (p - (nx - 1)) dx - a instead of x1 +- a, which differs in the last bit at most.
   Slip along axis 2 (the 32 traction of fd3d_rect_ramp_tensor) is the same sum with the in-plane
   coordinates of the corner kernel swapped; offsets on the lattice never meet a cell edge line, so
   fd3d_rect_ramp_tensor's shifted average does not arise here. */
static void tab_slice(int comp, int nx, int nz, double dx, double t, double a, double cL, double cT, double rho, double *S)
{
  int ox, oz, i, j;
  double *G, mu, xc, zc;
  ox = 2*nx - 1;
  oz = 2*nz - 1;
  if(comp != 1 && comp != 2){
    for(i = 0; i < ox; i++)
      for(j = 0; j < oz; j++)
        S[(size_t)i*oz + j] = tab_kernel(comp, (i - (nx - 1))*dx, (j - (nz - 1))*dx, t, a, cL, cT, rho);
    return;
  }
  mu = rho*cT*cT;
  G = (double *)malloc(sizeof(double)*(size_t)(ox + 1)*(oz + 1));
  for(i = 0; i <= ox; i++){
    xc = (i - (nx - 1))*dx - a;
    for(j = 0; j <= oz; j++){
      zc = (j - (nz - 1))*dx - a;
      /* slip along axis 2: the 32 traction is L_31/1 with the in-plane axes swapped */
      G[(size_t)i*(oz + 1) + j] = (comp == 1) ? fd3d_L31(xc, zc, 0.0, t, cL, cT) : fd3d_L31(zc, xc, 0.0, t, cL, cT);
    }
  }
  for(i = 0; i < ox; i++)
    for(j = 0; j < oz; j++)
      S[(size_t)i*oz + j] = -mu/(2.0*cT)*(G[(size_t)(i + 1)*(oz + 1) + j + 1] - G[(size_t)i*(oz + 1) + j + 1]
                                          - G[(size_t)(i + 1)*(oz + 1) + j] + G[(size_t)i*(oz + 1) + j]);
  free(G);
}
/* fd3d_tab_create for slip along grid axis comp (1 or 2; tab_comp selects the kernel) */
struct fd3d_tab *fd3d_tab_create_c(int nx, int nz, double dx, double dt, double cL, double cT, double rho, int lmax, int comp)
{
  struct fd3d_tab *t;
  tab_comp = comp;
  t = fd3d_tab_create(nx, nz, dx, dt, cL, cT, rho, lmax);
  tab_comp = 1;
  if(t)
    t->slipcomp = comp;
  return t;
}
#ifdef FD3D_MPI
static int g_fd3d_use_mpi = 0;
static MPI_Comm g_fd3d_comm;
/* the communicator of the 3-D marchers (FD3D_MPI): rows of the lattice split over its ranks */
void fd3d_set_comm(MPI_Comm comm)
{
  g_fd3d_comm = comm;
  g_fd3d_use_mpi = 1;
}
#endif
/* row partition of the half spectra over the ranks (block rows of kx) */
static void tab_partition(struct fd3d_tab *t)
{
  int r, size = 1, rank = 0;
  int a;
  int b;
#ifdef FD3D_MPI
  if(g_fd3d_use_mpi){
    t->comm = g_fd3d_comm;
    MPI_Comm_size(t->comm, &size);
    MPI_Comm_rank(t->comm, &rank);
  } else
    t->comm = MPI_COMM_SELF;
#endif
  t->mpi_rank = rank;
  t->mpi_size = size;
  t->rcounts = (int *)malloc(sizeof(int)*size);
  t->rdispls = (int *)malloc(sizeof(int)*size);
  for(r = 0; r < size; r++){
    a = (int)(((long)t->Mx*r)/size);
    b = (int)(((long)t->Mx*(r + 1))/size);
    t->rcounts[r] = (b - a)*t->Mh;
    t->rdispls[r] = a*t->Mh;
    if(r == rank){
      t->xr0 = a;
      t->nxr = b - a;
    }
  }
}
/* gather the row blocks of a half spectrum held in place (own rows filled) on all ranks */
void fd3d_tab_allgather(const struct fd3d_tab *t, double _Complex *half)
{
#ifdef FD3D_MPI
  if(t->mpi_size > 1)
    MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, half, t->rcounts, t->rdispls, MPI_C_DOUBLE_COMPLEX, t->comm);
#else
  (void)t;
  (void)half;
#endif
}

/* the Toeplitz lag tables of an nx x nz lattice of squares (fd3d.h): static values and increments
   W_l per element offset, the window ending where they stay below the tolerance of the static
   envelope, and their 2-D spectra for the history products */
struct fd3d_tab *fd3d_tab_create(int nx, int nz, double dx, double dt, double cL, double cT, double rho, int lmax)
{
  size_t jm;
  struct fd3d_tab *t = (struct fd3d_tab *)calloc(1, sizeof(*t));
  int ox = 2*nx - 1, oz = 2*nz - 1, i, j, l, Lmax = 0;
  double a = dx/2, *S0, *S1, *A, rmax, T1, T2;
  int P;
  int r;
  int la;
  int lb;
  int nl;
  int q;
  size_t Mh;
  _Complex double *mine;
  double *Ks;
  int di;
  int dj;
  int ii;
  int jj;
  _Complex double *dst;
  int *sc;
  int *sd;
  int *rc;
  int *rd;
  _Complex double *sbuf;
  _Complex double *rbuf;
  size_t o;
  int qa;
  int qn;
  int ll;
  int ra;
  int rb;
  t->nx = nx;
  t->nz = nz;
  t->dx = dx;
  t->dt = dt;
  t->cL = cL;
  t->cT = cT;
  t->rho = rho;
  t->Mx = fd_fft_size_for(ox);
  t->Mz = fd_fft_size_for(oz);
  t->px = fd_fft_plan_create(t->Mx, FD_FFT_FORWARD);
  t->ix = fd_fft_plan_create(t->Mx, FD_FFT_BACKWARD);
  t->pz = fd_fft_plan_create(t->Mz, FD_FFT_FORWARD);
  t->iz = fd_fft_plan_create(t->Mz, FD_FFT_BACKWARD);
  t->work = (double _Complex *)malloc(sizeof(double _Complex)*(size_t)t->Mx*t->Mz);
  for(i = -(nx - 1); i <= nx - 1; i++)
    for(j = -(nz - 1); j <= nz - 1; j++){
      rmax = sqrt((fabs(i*dx) + a)*(fabs(i*dx) + a) + (fabs(j*dx) + a)*(fabs(j*dx) + a));
      l = (int)ceil(rmax/cT/dt) + 1;
      if(l > Lmax)
        Lmax = l;
    }
  t->L = Lmax + 1;
  if(lmax > 0 && t->L > lmax)
    t->L = lmax;
  S0 = (double *)calloc((size_t)ox*oz, sizeof(double));
  S1 = (double *)malloc(sizeof(double)*(size_t)ox*oz);
  A = (double *)malloc(sizeof(double)*(size_t)ox*oz);
  /* static: late-time slope */
  rmax = sqrt(2.0)*(nx > nz ? nx : nz)*dx + dx;
  T1 = 1.5*rmax/cT + 10.0*dt;
  T2 = 2.0*T1;
  tab_slice(tab_comp, nx, nz, dx, T2, a, cL, cT, rho, A);
  tab_slice(tab_comp, nx, nz, dx, T1, a, cL, cT, rho, S1);
  for(i = 0; i < ox*oz; i++)
    A[i] = (A[i] - S1[i])/(T2 - T1);
  t->ks_self = A[(size_t)(nx - 1)*oz + (nz - 1)];
  t->ks_off = (double *)malloc(sizeof(double)*(size_t)ox*oz);
  memcpy(t->ks_off, A, sizeof(double)*(size_t)ox*oz);
  t->Ks_hat = (double _Complex *)malloc(sizeof(double _Complex)*(size_t)t->Mx*t->Mz);
  fd3d_put_offsets(t, A, t->Ks_hat);
  fd3d_fft2(t, t->Ks_hat, -1);
  t->Mh = t->Mz/2 + 1;
  tab_partition(t);
  t->W_hat = (fd3d_cplx *)malloc(sizeof(fd3d_cplx)*(size_t)t->L*t->nxr*t->Mh);
  {
    /* lags in blocks over the ranks: rank r computes lags la .. lb - 1 (W[l] = S(l) - S(l - 1) -
       Ks dt, so it also evaluates S(la - 1)), transforms them and sends every rank its kx rows;
       with one rank this is the serial loop */
    P = t->mpi_size;
    Mh = (size_t)t->Mh;
    /* own lags, full half spectra: nl x Mx x Mh */
    la = 1 + (int)(((long)t->L*t->mpi_rank)/P);
    lb = 1 + (int)(((long)t->L*(t->mpi_rank + 1))/P);
    nl = lb - la;
    mine = (double _Complex *)malloc(sizeof(double _Complex)*((size_t)(nl > 0 ? nl : 1))*t->Mx*Mh);
    if(la > 1)
      tab_slice(tab_comp, nx, nz, dx, (la - 1)*dt, a, cL, cT, rho, S0);
    for(l = la; l < lb; l++){
      Ks = (double *)malloc(sizeof(double)*(size_t)ox*oz);
      memcpy(Ks, A, sizeof(double)*(size_t)ox*oz);
      tab_slice(tab_comp, nx, nz, dx, l*dt, a, cL, cT, rho, S1);
      if(l == 1){
        for(di = -1; di <= 1; di++)
          for(dj = -1; dj <= 1; dj++)
            t->k1[di + 1][dj + 1] = (nx > 1 || di == 0) && (nz > 1 || dj == 0) ? S1[(size_t)(di + nx - 1)*oz + (dj + nz - 1)] : 0.0;
      }
      for(i = 0; i < ox*oz; i++)
        Ks[i] = S1[i] - S0[i] - Ks[i]*dt;      /* W[l] */
      fd3d_put_offsets(t, Ks, t->work);
      fd3d_fft2(t, t->work, -1);
      {
        dst = mine + (size_t)(l - la)*t->Mx*Mh;
        for(ii = 0; ii < t->Mx; ii++)
          for(jj = 0; jj < t->Mh; jj++)
            dst[(size_t)ii*Mh + jj] = t->work[(size_t)ii*t->Mz + jj];
      }
      memcpy(S0, S1, sizeof(double)*(size_t)ox*oz);
      free(Ks);
    }
    if(P == 1){
      for(l = 0; l < t->L; l++)
        for(jm = 0; jm < (size_t)t->Mx*Mh; jm++)
          t->W_hat[(size_t)l*t->Mx*Mh+ jm] = (fd3d_cplx)mine[(size_t)l*t->Mx*Mh+ jm];
    }
#ifdef FD3D_MPI
    else{
      /* all-to-all: to rank q, for each own lag, q's rows; from rank s, for each of s's lags, own rows */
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
          memcpy(sbuf + o, mine + ((size_t)ll*t->Mx + qa)*Mh, sizeof(double _Complex)*qn*Mh);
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
        t->W_hat[jm] = (fd3d_cplx)rbuf[jm];   /* lags in order, own rows */
      /* the first-lag stencil comes from the rank that owns lag 1 */
      MPI_Bcast(&t->k1[0][0], 9, MPI_DOUBLE, 0, t->comm);
      free(sc);
      free(sd);
      free(rc);
      free(rd);
      free(sbuf);
      free(rbuf);
    }
#endif
    free(mine);
  }
  free(S0);
  free(S1);
  free(A);
  return t;
}

/* free a table and its FFT plans */
void fd3d_tab_free(struct fd3d_tab *t)
{
  if(!t)
    return;
  free(t->W_hat);
  free(t->Ks_hat);
  free(t->work);
  free(t->ks_off);
  free(t->rcounts);
  free(t->rdispls);
  fd_fft_plan_destroy(t->px);
  fd_fft_plan_destroy(t->ix);
  fd_fft_plan_destroy(t->pz);
  fd_fft_plan_destroy(t->iz);
  free(t);
}
