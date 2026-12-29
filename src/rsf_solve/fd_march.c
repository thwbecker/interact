/* fully dynamic marcher core, see fd_march.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd_march.h"
#include "fd_opts.h"
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
double fd_prof[8];   /* history, static, solve, push, history gather (MPI), other, prefix moments, dense products: seconds (-fd_profile) */
static double fd_now(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}


/* columns (wavenumbers) per chunk of the threaded loops over the Toeplitz history: a chunk stays in the first-level cache */
#define FD_MCHUNK 256

/* columns m0 .. m1-1 (at most FD_MCHUNK) of an in-place radix-2 FFT along the first index of a [F][M] array (rows of M
   complex values), batched over the M columns so that every butterfly is a
   contiguous, vectorisable loop; sign -1 forward, +1 backward (unnormalised) */
static void fft_rows_part(double _Complex *a, int F, int M, int m0, int m1, int sign)
{
  int i, j, bit, len, half, h, m;
  double _Complex tmp[FD_MCHUNK], w, wl;
  size_t nb = sizeof(double _Complex) * (size_t)(m1 - m0);
  _Complex double *u;
  _Complex double *v;
  _Complex double t;
  for(i = 1, j = 0; i < F; i++){                 /* bit reversal of rows */
    for(bit = F >> 1; j & bit; bit >>= 1)
      j ^= bit;
    j ^= bit;
    if(i < j){
      memcpy(tmp, a + (size_t)i * M + m0, nb);
      memcpy(a + (size_t)i * M + m0, a + (size_t)j * M + m0, nb);
      memcpy(a + (size_t)j * M + m0, tmp, nb);
    }
  }
  for(len = 2; len <= F; len <<= 1){
    half = len >> 1;
    wl = cexp(sign * 2.0 * M_PI * I / len);
    for(i = 0; i < F; i += len){
      w = 1.0;
      for(h = 0; h < half; h++){
        u = a + (size_t)(i + h) * M;
        v = a + (size_t)(i + h + half) * M;
        for(m = m0; m < m1; m++){
          t = w * v[m];
          v[m] = u[m] - t;
          u[m] = u[m] + t;
        }
        w *= wl;
      }
    }
  }
}

/* the same for all M columns, in chunks of columns shared by nthr threads (the result does not depend on nthr) */
static void fft_rows(double _Complex *a, int F, int M, int sign, int nthr)
{
  int c, nc = (M + FD_MCHUNK - 1) / FD_MCHUNK;
#pragma omp parallel for schedule(static) num_threads(nthr) if(nthr > 1)
  for(c = 0; c < nc; c++)
    fft_rows_part(a, F, M, c * FD_MCHUNK, (c + 1) * FD_MCHUNK < M ? (c + 1) * FD_MCHUNK : M, sign);
}


/* spectrum of input window j of source k (inputs (j-1)B .. (j+1)B-1), [f][m] */
static void form_window(struct fd_sys *s, int k, long j)
{
  long idx;
  int rr, sl = (int)(j % s->nslot[k]);
  double _Complex *Xs = s->X[k] + (size_t)sl * s->M * s->F;
  for(rr = 0; rr < s->F; rr++){
    idx = (j - 1) * s->B + rr;
    if(idx >= 0)
      memcpy(Xs + (size_t)rr * s->M, s->hist[k] + (size_t)(idx % s->Lbuf) * s->M, sizeof(double _Complex) * s->M);
    else
      memset(Xs + (size_t)rr * s->M, 0, sizeof(double _Complex) * s->M);
  }
  fft_rows(Xs, s->F, s->M, -1, s->nthr);
  s->Xj[k][sl] = j;
}

/* ---------------- system ---------------- */
struct fd_sys *fd_sys_create(struct fd_seglist *segs, struct fd_pair **pairs, int nsrc, const int *src_of, const int *src_rev,
    int mode, double dt, double alpha, double beta, double rho, int nsign)
{
  struct fd_sys *s = (struct fd_sys *)calloc(1, sizeof(*s));
  int k, l, i, j, ns, nr, jj;
  double *Ks, *Kn;
  int nmax;
  struct fd_pair *p;
  int r;
  int rev;
  s->segs = segs;
  s->pairs = pairs;
  s->nseg = segs->nseg;
#ifdef _OPENMP
  s->nthr = omp_get_max_threads();
#else
  s->nthr = 1;
#endif
  s->mode = mode;
  s->dt = dt;
  s->nsrc = nsrc > 0 ? nsrc : segs->nseg;
  s->src_of = (int *)malloc(sizeof(int) * (size_t)s->nsrc);
  s->src_rev = (int *)malloc(sizeof(int) * (size_t)s->nsrc);
  for(k = 0; k < s->nsrc; k++){
    s->src_of[k] = src_of ? src_of[k] : k;
    s->src_rev[k] = src_rev ? src_rev[k] : 0;
  }
  s->alpha = alpha;
  s->beta = beta;
  s->rho = rho;
  s->nsign = nsign;
  s->eta = rho * beta * beta / (2.0 * beta);
  s->has_normal = (mode == FD_MODE_INPLANE);
  s->off = (int *)malloc(sizeof(int) * (size_t)(s->nseg + 1));
  s->off[0] = 0;
  for(k = 0; k < s->nseg; k++)
    s->off[k + 1] = s->off[k] + segs->seg[k].n;
  s->N = s->off[s->nseg];
  s->M = 0;
  s->L = 0;
  s->ndense = 0;
  for(k = 0; k < s->nsrc * s->nseg; k++){
    if(pairs[k]->L > s->L)
      s->L = pairs[k]->L;
    if(pairs[k]->dense)
      s->ndense++;
    else if(pairs[k]->M > s->M)
      s->M = pairs[k]->M;      /* Toeplitz pairs share one M */
  }
  for(k = 0; k < s->nsrc * s->nseg; k++)
    if(!pairs[k]->dense && pairs[k]->M != s->M){       /* else the histories read past the shorter table (2026-12-23) */
      fprintf(stderr, "fd_sys_create: Toeplitz pairs with different FFT lengths (%d, %d): build all pairs with one M\n", pairs[k]->M, s->M);
      free(s->src_of);
      free(s->src_rev);
      free(s->off);
      free(s);
      return NULL;
    }
  if(s->M == 0){                                         /* only dense pairs: the spectral ring is still kept */
    nmax = 0;
    for(k = 0; k < s->nseg; k++)
      if(segs->seg[k].n > nmax)
        nmax = segs->seg[k].n;
    s->M = fd_fft_size_for(nmax);
  }
  s->Lbuf = s->L + 1;
  /* real-space ring of the source slices for dense (non-parallel) pairs (fd_plan.md N1) */
  s->histr = (double **)calloc((size_t)s->nsrc, sizeof(double *));
  if(s->ndense)
    for(k = 0; k < s->nsrc; k++)
      s->histr[k] = (double *)calloc((size_t)s->Lbuf * segs->seg[s->src_of[k]].n, sizeof(double));
  s->hist = (double _Complex **)malloc(sizeof(double _Complex *) * (size_t)s->nsrc);
  s->hk = (int *)calloc((size_t)s->nsrc, sizeof(int));
  s->spec = (int *)calloc((size_t)s->nsrc, sizeof(int));
  for(k = 0; k < s->nsrc; k++){
    for(l = 0; l < s->nseg; l++)
      if(!pairs[k*s->nseg + l]->dense)
        s->spec[k] = 1;
    s->hist[k] = s->spec[k] ? (double _Complex *)calloc((size_t)s->Lbuf * s->M, sizeof(double _Complex)) : NULL;
  }
  s->pf = fd_fft_plan_create(s->M, FD_FFT_FORWARD);
  s->pb = fd_fft_plan_create(s->M, FD_FFT_BACKWARD);
  s->w1 = (double _Complex *)malloc(sizeof(double _Complex) * s->M);
  s->w2 = (double _Complex *)malloc(sizeof(double _Complex) * s->M);
  s->w3 = (double _Complex *)malloc(sizeof(double _Complex) * s->M);
  /* dense static operators in segment order */
  s->Ks = (double *)calloc((size_t)s->N * s->N, sizeof(double));
  s->Kn = (double *)calloc((size_t)s->N * s->N, sizeof(double));
  for(k = 0; k < s->nsrc; k++)
    for(l = 0; l < s->nseg; l++){
      p = pairs[k * s->nseg + l];     /* source k, receiver l */
      r = s->src_of[k];
      rev = s->src_rev[k];
      ns = p->src->n;
      nr = p->rcv->n;
      Ks = (double *)malloc(sizeof(double) * ns * nr);
      Kn = (double *)malloc(sizeof(double) * ns * nr);
      fd_pair_static_dense(p, Ks, Kn);
      for(i = 0; i < nr; i++)
        for(j = 0; j < ns; j++){
          jj = rev ? ns - 1 - j : j;                 /* column of the real element feeding source element j */
          s->Ks[(size_t)(s->off[l] + i) * s->N + s->off[r] + jj] += Ks[i * ns + j];
          s->Kn[(size_t)(s->off[l] + i) * s->N + s->off[r] + jj] += Kn[i * ns + j];
        }
      free(Ks);
      free(Kn);
    }
  s->nops = 0;
  return s;
}

/* free the system: operators, pair references, histories and the convolution buffers */
void fd_sys_free(struct fd_sys *s)
{
  int k;
  int np;
  if(!s)
    return;
  free(s->ws);
  for(k = 0; k < s->nsrc; k++){
    free(s->hist[k]);
    free(s->histr[k]);
  }
  free(s->histr);
  free(s->ctP);
  free(s->ctV);
  free(s->gbuf);
  free(s->spec);
  if(s->conv){
    np = s->nsrc * s->nseg;
    for(k = 0; k < np; k++){
      free(s->Hs[k]);
      if(s->Hn)
        free(s->Hn[k]);
      free(s->Ys[k]);
      if(s->Yn)
        free(s->Yn[k]);
    }
    for(k = 0; k < s->nsrc; k++){
      free(s->X[k]);
      free(s->Xj[k]);
    }
    free(s->Xj);
    free(s->Hs);
    free(s->Hn);
    free(s->Ys);
    free(s->Yn);
    free(s->X);
    free(s->P);
    free(s->nslot);
    free(s->cblk);
    free(s->tw1);
    free(s->tw2);
    free(s->tz);
    free(s->tzn);
    fd_fft_plan_destroy(s->tf);
    fd_fft_plan_destroy(s->tb);
  }
  if(s->Kc){
    for(k = 0; k < s->nsrc * s->nseg; k++){
      free(s->Acs[k]);
      free(s->Acn[k]);
      free(s->Bcs[k]);
      free(s->Bcn[k]);
    }
    free(s->Acs);
    free(s->Acn);
    free(s->Bcs);
    free(s->Bcn);
    free(s->Jc);
  }
  free(s->hist);
  free(s->hk);
  free(s->off);
  free(s->src_of);
  free(s->src_rev);
  free(s->w1);
  free(s->w2);
  free(s->w3);
  free(s->Ks);
  free(s->Kn);
  for(k = 0; k < s->nops; k++){
    free(s->ops[k].Ks);
    free(s->ops[k].Kn);
    free(s->ops[k].ab);
    free(s->ops[k].pm);
    free(s->ops[k].ipm);
    free(s->ops[k].wx);
    free(s->ops[k].wy);
    free(s->ops[k].j0);
    free(s->ops[k].j1);
    free(s->ops[k].Cs);
    free(s->ops[k].Cn);
  }
  fd_fft_plan_destroy(s->pf);
  fd_fft_plan_destroy(s->pb);
  free(s);
}

/* zero the slip-rate history of all sources (ring buffers, the spectral windows of the partitioned
   convolution and the coarse-history marker): the start of a dynamic phase */
void fd_sys_reset_history(struct fd_sys *s)
{
  int k;
  int q;
  s->coarse_from = -1;
  for(k = 0; k < s->nsrc; k++){
    if(s->hist[k])
      memset(s->hist[k], 0, sizeof(double _Complex) * (size_t)s->Lbuf * s->M);
    s->hk[k] = 0;
    if(s->histr[k])
      memset(s->histr[k], 0, sizeof(double) * (size_t)s->Lbuf * s->segs->seg[s->src_of[k]].n);
  }
  if(s->conv){
    for(k = 0; k < s->nsrc; k++){
      memset(s->X[k], 0, sizeof(double _Complex) * (size_t)s->nslot[k] * s->M * s->F);
      for(q = 0; q < s->nslot[k]; q++)
        s->Xj[k][q] = -1;
    }
    for(k = 0; k < s->nsrc * s->nseg; k++)
      s->cblk[k] = -1;
  }
}

/* append the slip rates V of one fine substep to the history */
void fd_sys_push(struct fd_sys *s, const double *V)
{
  fd_sys_push_k(s, V, 1);
}

/* push the same slice k times (a step of k fine substeps): one spatial FFT
   per source, copied into k ring slots; windows formed at block boundaries */
void fd_sys_push_k(struct fd_sys *s, const double *V, int kk)
{
  int k, i, r, n, q;
  _Complex double *first;
  _Complex double *slot;
  double *rs;
  if(s->Kc){
    if((kk == s->Kc) && (s->hk[0] % s->Kc == 0)){
      if(s->coarse_from < 0)
        s->coarse_from = s->hk[0];
    } else
      s->coarse_from = -1;
  }
  for(k = 0; k < s->nsrc; k++){
    first = NULL;
    r = s->src_of[k];
    n = s->segs->seg[r].n;
    for(q = 0; q < kk; q++){
      if(s->histr[k]){
        rs = s->histr[k] + (size_t)(s->hk[k] % s->Lbuf) * n;
        for(i = 0; i < n; i++)
          rs[i] = V[s->off[r] + (s->src_rev[k] ? n - 1 - i : i)];
      }
      if(!s->spec[k]){                           /* dense pairs only: no spectral ring */
        s->hk[k]++;
        continue;
      }
      slot = s->hist[k] + (size_t)(s->hk[k] % s->Lbuf) * s->M;
      if(!first){
        memset(s->w1, 0, sizeof(double _Complex) * s->M);
        for(i = 0; i < n; i++)
          s->w1[i] = V[s->off[r] + (s->src_rev[k] ? n - 1 - i : i)];
        fd_fft_exec(s->pf, s->w1, slot);
        first = slot;
      }else
        memcpy(slot, first, sizeof(double _Complex) * s->M);
      s->hk[k]++;
    }
  }
}

/* append kk substep slices with the slip rate linear in time from Vold to V (second-order
   marching, fd_march.h); the coarse history is suspended for such a step */
void fd_sys_push_lin(struct fd_sys *s, const double *Vold, const double *V, int kk)
{
  int k, i, r, n, q;
  double w;
  _Complex double *slot;
  int m;
  double *rs;
  int ii;
  s->lin = 1;
  if(s->Kc){                                     /* aligned steps of Kc substeps: a block is one step */
    if((kk == s->Kc) && (s->hk[0] % s->Kc == 0)){
      if(s->coarse_from < 0)
        s->coarse_from = s->hk[0];
    } else
      s->coarse_from = -1;
  }
  for(k = 0; k < s->nsrc; k++){
    r = s->src_of[k];
    n = s->segs->seg[r].n;
    if(s->spec[k]){
      memset(s->w1, 0, sizeof(double _Complex) * s->M);
      memset(s->w3, 0, sizeof(double _Complex) * s->M);
      for(i = 0; i < n; i++){
        s->w1[i] = Vold[s->off[r] + (s->src_rev[k] ? n - 1 - i : i)];
        s->w3[i] = V[s->off[r] + (s->src_rev[k] ? n - 1 - i : i)];
      }
      fd_fft_exec(s->pf, s->w1, s->w2);          /* w2 = F(Vold) */
      fd_fft_exec(s->pf, s->w3, s->w1);          /* w1 = F(V) */
    }
    for(q = 1; q <= kk; q++){
      w = (q - 0.5) / kk;
      if(s->spec[k]){
        slot = s->hist[k] + (size_t)(s->hk[k] % s->Lbuf) * s->M;
        for(m = 0; m < s->M; m++)
          slot[m] = (1.0 - w) * s->w2[m] + w * s->w1[m];
      }
      if(s->histr[k]){
        rs = s->histr[k] + (size_t)(s->hk[k] % s->Lbuf) * n;
        for(i = 0; i < n; i++){
          ii = s->off[r] + (s->src_rev[k] ? n - 1 - i : i);
          rs[i] = (1.0 - w) * Vold[ii] + w * V[ii];
        }
      }
      s->hk[k]++;
    }
  }
}

/* coarse history (fd_march.h): sum the tables over groups of K lags so that runs of aligned steps
   of K substeps convolve on the coarse grid */
int fd_sys_set_coarse(struct fd_sys *s, int K)
{
  int np = s->nsrc * s->nseg, k, j, l, m, comp;
  struct fd_pair *p;
  const _Complex double *W;
  _Complex double *A;
  _Complex double *Bm;
  double w;
  if(K < 2)
    return 1;
  s->Kc = K;
  s->coarse_from = -1;
  s->Jc = calloc((size_t)np, sizeof(int));
  s->Acs = calloc((size_t)np, sizeof(double _Complex *));
  s->Acn = calloc((size_t)np, sizeof(double _Complex *));
  s->Bcs = calloc((size_t)np, sizeof(double _Complex *));
  s->Bcn = calloc((size_t)np, sizeof(double _Complex *));
  for(k = 0; k < np; k++){
    p = s->pairs[k];
    if(p->dense)
      continue;                         /* dense pairs: direct sum (fd_sys_history) */
    s->Jc[k] = (p->L - 1) / K;                     /* blocks j = 1..Jc with jK + 1 <= L */
    for(comp = 0; comp < (p->has_normal ? 2 : 1); comp++){
      W = comp ? p->Wn_hat : p->Ws_hat;
      A = calloc((size_t)(s->Jc[k] + 1) * p->M, sizeof(double _Complex));
      Bm = calloc((size_t)(s->Jc[k] + 1) * p->M, sizeof(double _Complex));
      for(j = 1; j <= s->Jc[k]; j++)
        for(l = j * K + 1; l <= (j + 1) * K && l <= p->L; l++){
          w = ((j + 1) * K - l + 0.5) / K;
          for(m = 0; m < p->M; m++){
            A[(size_t)j * p->M + m] += W[(size_t)(l - 1) * p->M + m];
            Bm[(size_t)j * p->M + m] += w * W[(size_t)(l - 1) * p->M + m];
          }
        }
      if(comp){
        s->Acn[k] = A;
        s->Bcn[k] = Bm;
      } else {
        s->Acs[k] = A;
        s->Bcs[k] = Bm;
      }
    }
  }
  return 0;
}

/* the memory of the history and the tables, in bytes (reported at setup) */
double fd_sys_bytes(const struct fd_sys *s)
{
  double b = 16.0 * s->nsrc * (double)s->Lbuf * s->M;
  int a, k;
  const struct fd_pair *p;
  int lt;
  for(k = 0; k < s->nsrc * s->nseg; k++){
    p = s->pairs[k];
    lt = p->L;
    if(p->dense){
      b += fd_pair_dense_bytes(p, NULL);       /* compressed (D2) or full windows */
      continue;
    }
    b += 16.0 * lt * p->M * (p->has_normal ? 2 : 1);
    if(s->conv)
      b += 16.0 * (double)s->P[k] * s->M * s->F * (p->has_normal ? 2 : 1) + 16.0 * s->M * s->B * (p->has_normal ? 2 : 1);
  }
  if(s->conv)
    for(a = 0; a < s->nsrc; a++)
      b += 16.0 * (double)s->nslot[a] * s->M * s->F;
  return b;
}

/* the hybrid partitioned convolution (fd_march.h, M6): lags 1..D summed directly, the lags beyond
   by FFT blocks of B lags for steps with 2k <= B; steps with 2k > B (where a far block would serve
   fewer than two outputs) use the direct sum, so the time-domain tables are kept (about three
   times the memory of the direct sum). B = 0: chosen by cost. The partitioned-only mode (which
   released the tables beyond D) was removed on 2026-11-21: it differed from the direct sum by 0.1
   to 1 percent for steps of several substeps and was slower. */
int fd_sys_set_conv(struct fd_sys *s, int B, int kmax)
{
  int qq;
  struct fd_pair *pr;
  int lp;
  int comp;
  const _Complex double *W;
  _Complex double *H;
  int pm;
  int np, k, p, q, a, b, best;
  double cost, cbest;
  np = s->nsrc * s->nseg;
  best = 0;
  cbest = 1e300;
  if(s->ndense)
    return 0;                          /* partitioned convolution needs Toeplitz pairs: off */
  if(s->conv)
    return 0;
  if(kmax < 1)
    kmax = 1;
  if(B <= 0){
    /* minimise direct lags D(B) + far work 2 L / B over powers of two */
    for(b = 16; b <= 4096; b *= 2){
      qq = 1 + (kmax + b - 1) / b;
      cost = (double)(qq * b - 1) + 2.0 * s->L / b + 4.0 * log2(2.0 * b);
      if(cost < cbest){
        cbest = cost;
        best = b;
      }
    }
    B = best;
  }
  if(B < 2 || (B & (B - 1)))
    return 1;
  s->B = B;
  s->F = 2 * B;
  s->kmax = kmax;
  s->q0 = 1 + (kmax + B - 1) / B;           /* (q0 - 1) B >= kmax */
  s->D = s->q0 * B - 1;
  if(s->D >= s->L)
    return 0;               /* window shorter than the direct part: nothing to gain */
  s->conv = 2;
  s->tf = fd_fft_plan_create(s->F, FD_FFT_FORWARD);
  s->tb = fd_fft_plan_create(s->F, FD_FFT_BACKWARD);
  s->tw1 = malloc(sizeof(double _Complex) * s->F);
  s->tw2 = malloc(sizeof(double _Complex) * s->F);
  s->tz = malloc(sizeof(double _Complex) * (size_t)s->M * s->F);
  s->tzn = malloc(sizeof(double _Complex) * (size_t)s->M * s->F);
  s->P = calloc((size_t)np, sizeof(int));
  s->cblk = malloc(sizeof(long) * (size_t)np);
  s->Hs = calloc((size_t)np, sizeof(double _Complex *));
  s->Hn = s->has_normal ? calloc((size_t)np, sizeof(double _Complex *)) : NULL;
  s->Ys = calloc((size_t)np, sizeof(double _Complex *));
  s->Yn = s->has_normal ? calloc((size_t)np, sizeof(double _Complex *)) : NULL;
  for(k = 0; k < np; k++){
    pr = s->pairs[k];
    s->cblk[k] = -1;
    s->P[k] = pr->L > s->D ? (pr->L - s->D + B - 1) / B : 0;
    s->Hs[k] = calloc((size_t)s->P[k] * s->M * s->F + 1, sizeof(double _Complex));
    if(s->has_normal)
      s->Hn[k] = calloc((size_t)s->P[k] * s->M * s->F + 1, sizeof(double _Complex));
    s->Ys[k] = calloc((size_t)s->M * B, sizeof(double _Complex));
    if(s->has_normal)
      s->Yn[k] = calloc((size_t)s->M * B, sizeof(double _Complex));
    for(p = 0; p < s->P[k]; p++){
      lp = s->D + 1 + p * B;
      {
        for(comp = 0; comp < (s->has_normal ? 2 : 1); comp++){
          W = comp ? pr->Wn_hat : pr->Ws_hat;
          H = (comp ? s->Hn[k] : s->Hs[k]) + (size_t)p * s->F * s->M;   /* [f][m] */
          for(q = 0; q < s->F; q++){
            if(q < B && lp + q <= pr->L)
              memcpy(H + (size_t)q * s->M, W + (size_t)(lp + q - 1) * pr->M, sizeof(double _Complex) * s->M);
            else
              memset(H + (size_t)q * s->M, 0, sizeof(double _Complex) * s->M);
          }
          fft_rows(H, s->F, s->M, -1, s->nthr);
        }
      }
    }
  }
  /* windows: per source, enough slots for the deepest partition plus slack */
  s->X = malloc(sizeof(double _Complex *) * (size_t)s->nsrc);
  s->nslot = malloc(sizeof(int) * (size_t)s->nsrc);
  s->Xj = malloc(sizeof(long *) * (size_t)s->nsrc);
  for(a = 0; a < s->nsrc; a++){
    pm = 0;
    for(b = 0; b < s->nseg; b++)
      if(s->P[a * s->nseg + b] > pm)
        pm = s->P[a * s->nseg + b];
    s->nslot[a] = pm + s->q0 + 2;
    s->X[a] = calloc((size_t)s->nslot[a] * s->M * s->F, sizeof(double _Complex));
    s->Xj[a] = malloc(sizeof(long) * (size_t)s->nslot[a]);
  }
  fd_sys_reset_history(s);
  return 0;
}

/* far part (lags > D) for output block c of pair k (source a) */
static void far_block(struct fd_sys *s, int k, int a, long c)
{
  int p, m, f, comp, nc = s->has_normal ? 2 : 1;
  _Complex double *Z;
  long j;
  const _Complex double *H;
  const _Complex double *Xw;
  _Complex double *Y;
  for(comp = 0; comp < nc; comp++){
    Z = comp ? s->tzn : s->tz;
    memset(Z, 0, sizeof(double _Complex) * (size_t)s->M * s->F);
    for(p = 0; p < s->P[k]; p++){
      j = c - s->q0 - p;

      if(j < 0)
        break;                       /* windows before the start are zero */
      H = (comp ? s->Hn[k] : s->Hs[k]) + (size_t)p * s->M * s->F;
      if(s->Xj[a][j % s->nslot[a]] != j)
        form_window(s, a, j);   /* lazy (hybrid mode) */
      Xw = s->X[a] + (size_t)(j % s->nslot[a]) * s->M * s->F;
#pragma omp parallel for schedule(static) num_threads(s->nthr) if(s->nthr > 1)
      for(m = 0; m < s->M * s->F; m++)
        Z[m] += H[m] * Xw[m];
    }
    fft_rows(Z, s->F, s->M, +1, s->nthr);
    {
      Y = comp ? s->Yn[k] : s->Ys[k];                    /* [i][m] */
      for(f = 0; f < s->B * s->M; f++)
        Y[f] = Z[(size_t)s->B * s->M + f] / s->F;
    }
  }
  s->cblk[k] = c;
}

/* the direct part of a Toeplitz pair's history, added to s->w1 (shear) and s->w2 (normal): sum over the lags l = lag0 .. lmax of
   the table's spectrum times the slice next - l of the ring; wavenumbers in chunks shared by s->nthr threads, the sum over
   the lags in the same order for any number of threads */
static void toeplitz_lags(struct fd_sys *s, const struct fd_pair *p, const double _Complex *hist, long next, int lag0, int lmax)
{
  int c, l, m, m0, m1, nc = (s->M + FD_MCHUNK - 1) / FD_MCHUNK;
  const _Complex double *Vh;
  const _Complex double *W;
#pragma omp parallel for schedule(static) private(l, m, m0, m1, Vh, W) num_threads(s->nthr) if(s->nthr > 1)
  for(c = 0; c < nc; c++){
    m0 = c * FD_MCHUNK;
    m1 = m0 + FD_MCHUNK < s->M ? m0 + FD_MCHUNK : s->M;
    for(l = lag0; l <= lmax; l++){
      Vh = hist + (size_t)((next - l) % s->Lbuf) * s->M;
      W = p->Ws_hat + (size_t)(l - 1) * s->M;
      for(m = m0; m < m1; m++)
        s->w1[m] += W[m] * Vh[m];
      if(p->has_normal){
        W = p->Wn_hat + (size_t)(l - 1) * s->M;
        for(m = m0; m < m1; m++)
          s->w2[m] += W[m] * Vh[m];
      }
    }
  }
}

/* history term at the end of a step of k = lag0 - 1 fine substeps that
   have not been pushed yet: sum_{l = lag0}^{L} W[l] V^{(next + lag0 - 1 - l)},
   i.e. lag l counted from the end of the step (the current step's own
   lags 1..k enter through the cumulative kernel K_k). Before 2026-10-19
   this used V^{(next - l)}, a misalignment by k slices (one step for
   k = 1); see fd_c_design.md section 13. The ring buffer is walked in at
   most two contiguous reversed segments. */
void fd_sys_history(struct fd_sys *s, int lag0, double *ts, double *tn)
{
  double tg;
  int a, b, l, lmax, q, i, m, hk, sh = lag0 - 1, use_far;
  struct fd_pair *p;
  int nr;
  int nsr;
  int j;
  size_t np2;
  const double *v;
  const double *Ws;
  const double *Wn;
  double acs;
  double acn;
  int kk;
  int j_2;
  const _Complex double *Vh;
  const _Complex double *As;
  const _Complex double *An;
  const _Complex double *V1;
  const _Complex double *VK;
  const _Complex double *Bs;
  double w1;
  double fac;
  const _Complex double *An_2;
  const _Complex double *Bn;
  long T;
  long cb;
  int kk_2;
  int it;
  int have_pref;
  int Lp;
  size_t need;
  memset(ts, 0, sizeof(double) * s->N);
  if(tn)
    memset(tn, 0, sizeof(double) * s->N);
  for(a = 0; a < s->nsrc; a++){          /* source */
    hk = s->hk[a];
    have_pref = 0;
    for(b = 0; b < s->nseg; b++){        /* receiver */
      p = s->pairs[a * s->nseg + b];
      if(p->dense && p->compressed){
        /* compressed dense pair (fd_plan.md D2): prefix moments of the source's history, built
           once per source and call */
        nsr = p->src->n;
        lmax = p->L < hk + sh ? p->L : hk + sh;
        if(!have_pref){
          Lp = 0;
          for(q = 0; q < s->nseg; q++)
            if(s->pairs[a*s->nseg + q]->L > Lp)
              Lp = s->pairs[a*s->nseg + q]->L;
          need = (size_t)3*(Lp + 1)*nsr;
          if(need > s->ctP_cap){
            free(s->ctP);
            s->ctP = (double *)malloc(sizeof(double)*need);
            s->ctP_cap = need;
          }
          if(Lp + 1 > s->ctV_cap){
            free(s->ctV);
            s->ctV = (const double **)malloc(sizeof(double *)*(Lp + 1));
            s->ctV_cap = Lp + 1;
          }
          tg = fd_now();
          fd_ctab_prefix(s->histr[a], s->Lbuf, (long)hk + sh, lag0, hk + sh, Lp, nsr, s->ctP, s->ctV);
          fd_prof[6] += fd_now() - tg;
          have_pref = 1;
        }
        tg = fd_now();
        fd_ctab_hist(&p->cs, p->rcv->n, nsr, s->ctP, s->ctV, lag0, lmax, Lp, ts + s->off[b]);
        if(p->has_normal && tn)
          fd_ctab_hist(&p->cn, p->rcv->n, nsr, s->ctP, s->ctV, lag0, lmax, Lp, tn + s->off[b]);
        fd_prof[7] += fd_now() - tg;
        continue;
      }
      if(p->dense){
        /* non-parallel pair: direct sum over the real-space ring, W[l] dense (receiver x source) */
        nr = p->rcv->n;
        nsr = p->src->n;
        np2 = (size_t)nr * nsr;
        lmax = p->L < hk + sh ? p->L : hk + sh;
        for(l = lag0; l <= lmax; l++){
          v = s->histr[a] + (size_t)((hk + sh - l) % s->Lbuf) * nsr;
          Ws = p->Wd_s + (size_t)(l - 1) * np2;
          Wn = p->Wd_n ? p->Wd_n + (size_t)(l - 1) * np2 : NULL;
          for(i = 0; i < nr; i++){
            acs = 0.0;
            acn = 0.0;
            for(j = 0; j < nsr; j++){
              acs += Ws[(size_t)i * nsr + j] * v[j];
              if(Wn)
                acn += Wn[(size_t)i * nsr + j] * v[j];
            }
            ts[s->off[b] + i] += acs;
            if(Wn && tn)
              tn[s->off[b] + i] += acn;
          }
        }
        continue;
      }
      if(s->Kc && (sh == s->Kc) && (s->coarse_from >= 0) && (hk % s->Kc == 0) &&
          ((long)hk - s->coarse_from >= (long)p->L - s->Kc)){
        /* coarse path: block j of Kc slices ends Kc*j slices before the end of the step */
        kk = a * s->nseg + b;
        memset(s->w1, 0, sizeof(double _Complex) * s->M);
        if(p->has_normal)
          memset(s->w2, 0, sizeof(double _Complex) * s->M);
        for(j_2 = 1; j_2 <= s->Jc[kk]; j_2++){
          Vh = s->hist[a] + (size_t)((hk - j_2 * s->Kc) % s->Lbuf) * s->M;
          As = s->Acs[kk] + (size_t)j_2 * s->M;
          for(m = 0; m < s->M; m++)
            s->w1[m] += As[m] * Vh[m];
          if(p->has_normal){
            An = s->Acn[kk] + (size_t)j_2 * s->M;
            for(m = 0; m < s->M; m++)
              s->w2[m] += An[m] * Vh[m];
          }
          if(s->lin){
            /* rate linear within the block: slices s_q = Vo + w_q (Vn - Vo), w_q = (q - 1/2)/Kc;
               sum = A s_1 + (B - w_1 A)(s_Kc - s_1) Kc/(Kc - 1) */
            V1 = Vh;
            VK = s->hist[a] + (size_t)((hk - (j_2 - 1) * s->Kc - 1) % s->Lbuf) * s->M;
            Bs = s->Bcs[kk] + (size_t)j_2 * s->M;
            w1 = 0.5 / s->Kc;
            fac = (double)s->Kc / (s->Kc - 1);
            for(m = 0; m < s->M; m++)
              s->w1[m] += (Bs[m] - w1 * As[m]) * (VK[m] - V1[m]) * fac;
            if(p->has_normal){
              An_2 = s->Acn[kk] + (size_t)j_2 * s->M;
              Bn = s->Bcn[kk] + (size_t)j_2 * s->M;
              for(m = 0; m < s->M; m++)
                s->w2[m] += (Bn[m] - w1 * An_2[m]) * (VK[m] - V1[m]) * fac;
            }
          }
        }
        fd_fft_exec(s->pb, s->w1, s->w3);
        for(i = 0; i < p->rcv->n; i++)
          ts[s->off[b] + i] += creal(s->w3[i]) / s->M;
        if(p->has_normal && tn){
          fd_fft_exec(s->pb, s->w2, s->w3);
          for(i = 0; i < p->rcv->n; i++)
            tn[s->off[b] + i] += creal(s->w3[i]) / s->M;
        }
        continue;
      }
      lmax = p->L < hk + sh ? p->L : hk + sh;
      use_far = s->conv && s->P[a * s->nseg + b] > 0 && (2 * sh <= s->B);
      if(use_far && lmax > s->D)
        lmax = s->D;
      if(lmax < lag0)
        continue;
      memset(s->w1, 0, sizeof(double _Complex) * s->M);
      if(p->has_normal)
        memset(s->w2, 0, sizeof(double _Complex) * s->M);
      toeplitz_lags(s, p, s->hist[a], (long)hk + sh, lag0, lmax);
      if(use_far){
        T = (long)hk + sh;
        cb = T / s->B;
        kk_2 = a * s->nseg + b;
        it = (int)(T - cb * s->B);
        if(s->cblk[kk_2] != cb)
          far_block(s, kk_2, a, cb);
        for(m = 0; m < s->M; m++)
          s->w1[m] += s->Ys[kk_2][(size_t)it * s->M + m];
        if(p->has_normal)
          for(m = 0; m < s->M; m++)
            s->w2[m] += s->Yn[kk_2][(size_t)it * s->M + m];
      }
      fd_fft_exec(s->pb, s->w1, s->w3);
      for(i = 0; i < p->rcv->n; i++)
        ts[s->off[b] + i] += creal(s->w3[i]) / s->M;
      if(p->has_normal && tn){
        fd_fft_exec(s->pb, s->w2, s->w3);
        for(i = 0; i < p->rcv->n; i++)
          tn[s->off[b] + i] += creal(s->w3[i]) / s->M;
      }
    }
  }
  if(s->gather){                                 /* MPI: the rows of the other ranks */
    tg = fd_now();
    if(tn){
      /* shear and normal together, one collective instead of two */
      if((size_t)2*s->N > s->gbuf_cap){
        free(s->gbuf);
        s->gbuf_cap = (size_t)2*s->N;
        s->gbuf = (double *)malloc(sizeof(double)*s->gbuf_cap);
      }
      for(i = 0; i < s->N; i++){
        s->gbuf[2*i] = ts[i];
        s->gbuf[2*i + 1] = tn[i];
      }
      s->gather(s->gather_ctx, s->gbuf, 2);
      for(i = 0; i < s->N; i++){
        ts[i] = s->gbuf[2*i];
        tn[i] = s->gbuf[2*i + 1];
      }
    }else
      s->gather(s->gather_ctx, ts, 1);
    fd_prof[4] += fd_now() - tg;                   /* waiting for the other ranks included (profile) */
  }
}

/* the static tractions ts, tn of the slip delta (the pairs' static operators): the part of the
   stress that the history tables, which hold W = K_l - K dt, leave out */
void fd_sys_static(struct fd_sys *s, const double *delta, double *ts, double *tn)
{
  int i, j;
  double a;
  double b;
  const double *rs;
  const double *rn;
#pragma omp parallel for schedule(static) private(j, a, b, rs, rn) num_threads(s->nthr) if(s->nthr > 1)
  for(i = 0; i < s->N; i++){
    a = 0.0;
    b = 0.0;
    rs = s->Ks + (size_t)i * s->N;
    if(s->has_normal){
      rn = s->Kn + (size_t)i * s->N;
      for(j = 0; j < s->N; j++){
        a += rs[j] * delta[j];
        b += rn[j] * delta[j];
      }
    }else                                          /* antiplane: no normal stress */
      for(j = 0; j < s->N; j++)
        a += rs[j] * delta[j];
    ts[i] = a;
    if(tn)
      tn[i] = b;
  }
}


/* ---------------- band reordering (fd_plan.md, 2026-11-30) ----------------
   Elements are numbered segment by segment, so on a megathrust with splays an element and its
   neighbour on another fault can be hundreds of indices apart and the band of K_k spans almost the
   whole matrix (PD13 at 250 m: half band 824 of 904). Reverse Cuthill-McKee of the pattern of K_k
   (the coupling is local in space) gives a narrow band; the band storage and its solves use that
   order, everything else the original one. -fd_reorder 0 keeps the original order. */

/* reverse Cuthill-McKee of the symmetric pattern of the dense N x N matrix A (A_ij or A_ji
   nonzero): pm[new] = old; each component from a node of least degree, neighbours by increasing
   degree */
static void rcm_order(int N, const double *A, int *pm)
{
  int *deg, *xadj, *adj, *done, *queue, *tmp;
  int i, j, k, n, head, tail, best, a, b, t;
  deg = (int *)calloc(N, sizeof(int));
  for(i = 0; i < N; i++)
    for(j = 0; j < N; j++)
      if(i != j && (A[(size_t)i*N + j] != 0.0 || A[(size_t)j*N + i] != 0.0))
        deg[i]++;
  xadj = (int *)malloc(sizeof(int)*(N + 1));
  xadj[0] = 0;
  for(i = 0; i < N; i++)
    xadj[i + 1] = xadj[i] + deg[i];
  adj = (int *)malloc(sizeof(int)*(xadj[N] > 0 ? xadj[N] : 1));
  for(i = 0; i < N; i++){
    k = xadj[i];
    for(j = 0; j < N; j++)
      if(i != j && (A[(size_t)i*N + j] != 0.0 || A[(size_t)j*N + i] != 0.0))
        adj[k++] = j;
  }
  done = (int *)calloc(N, sizeof(int));
  queue = (int *)malloc(sizeof(int)*N);
  tmp = (int *)malloc(sizeof(int)*(N > 0 ? N : 1));
  n = 0;
  while(n < N){
    best = -1;
    for(i = 0; i < N; i++)
      if(!done[i] && (best < 0 || deg[i] < deg[best]))
        best = i;
    head = n;
    tail = n;
    queue[tail++] = best;
    done[best] = 1;
    while(head < tail){
      i = queue[head++];
      /* unvisited neighbours by increasing degree (insertion sort, the lists are short) */
      k = 0;
      for(j = xadj[i]; j < xadj[i + 1]; j++)
        if(!done[adj[j]]){
          tmp[k++] = adj[j];
          done[adj[j]] = 1;
        }
      for(a = 1; a < k; a++){
        t = tmp[a];
        b = a - 1;
        while(b >= 0 && deg[tmp[b]] > deg[t]){
          tmp[b + 1] = tmp[b];
          b--;
        }
        tmp[b + 1] = t;
      }
      for(a = 0; a < k; a++)
        queue[tail++] = tmp[a];
    }
    n = tail;
  }
  for(i = 0; i < N; i++)
    pm[i] = queue[N - 1 - i];
  free(deg);
  free(xadj);
  free(adj);
  free(done);
  free(queue);
  free(tmp);
}

/* the band of op->Ks: reordered if that narrows it by at least a quarter (and -fd_reorder is not 0),
   else in the original order */
static void op_band(struct fd_sys *s, struct fd_ops *op)
{
  int N, bw0, bwp, i, j;
  int *pm;
  double *Ap;
  N = s->N;
  bw0 = fd_band_width(N, op->Ks, 0.0);
  op->pm = NULL;
  op->ipm = NULL;
  op->wx = NULL;
  op->wy = NULL;
  pm = NULL;
  Ap = NULL;
  bwp = bw0;
  if(bw0 > 8 && fd_opt.reorder){
    pm = (int *)malloc(sizeof(int)*N);
    rcm_order(N, op->Ks, pm);
    Ap = (double *)malloc(sizeof(double)*(size_t)N*N);
    for(i = 0; i < N; i++)
      for(j = 0; j < N; j++)
        Ap[(size_t)i*N + j] = op->Ks[(size_t)pm[i]*N + pm[j]];
    bwp = fd_band_width(N, Ap, 0.0);
  }
  if(pm && 4*bwp <= 3*bw0){
    op->pm = pm;
    op->ipm = (int *)malloc(sizeof(int)*N);
    for(i = 0; i < N; i++)
      op->ipm[pm[i]] = i;
    op->wx = (double *)malloc(sizeof(double)*N);
    op->wy = (double *)malloc(sizeof(double)*N);
    op->bw = bwp;
    op->ab = (double *)malloc(sizeof(double)*(size_t)(3*bwp + 1)*N);
    fd_band_from_dense(N, bwp, Ap, op->ab);
  }else{
    free(pm);
    op->bw = bw0;
    op->ab = (double *)malloc(sizeof(double)*(size_t)(3*bw0 + 1)*N);
    fd_band_from_dense(N, bw0, op->Ks, op->ab);
  }
  free(Ap);
}

/* y = K x with the band of op, x and y in the original order */
static void op_mult(struct fd_ops *op, int N, const double *x, double *y)
{
  int i;
  if(!op->pm){
    fd_band_mult(N, op->bw, op->ab, x, y);
    return;
  }
  for(i = 0; i < N; i++)
    op->wx[i] = x[op->pm[i]];
  fd_band_mult(N, op->bw, op->ab, op->wx, op->wy);
  for(i = 0; i < N; i++)
    y[op->pm[i]] = op->wy[i];
}

/* solve the band system ab (in op's order, destroyed) with rhs and x in the original order */
static int op_band_solve(struct fd_ops *op, int N, double *ab, const double *rhs, double *x)
{
  int i, info;
  if(!op->pm)
    return fd_band_solve_inplace(N, op->bw, ab, rhs, x);
  for(i = 0; i < N; i++)
    op->wx[i] = rhs[op->pm[i]];
  info = fd_band_solve_inplace(N, op->bw, ab, op->wx, op->wy);
  for(i = 0; i < N; i++)
    x[op->pm[i]] = op->wy[i];
  return info;
}

/* the first and last nonzero column of each row over the operators of op (waves reach only the neighbourhood within a step);
   dense_mult skips the zeros outside */
static void op_ranges(struct fd_ops *op, int N)
{
  int i, j, a, b, c;
  const double *A[4];
  A[0] = op->Ks;
  A[1] = op->Kn;
  A[2] = op->Cs;
  A[3] = op->Cn;
  op->j0 = (int *)malloc(sizeof(int)*N);
  op->j1 = (int *)malloc(sizeof(int)*N);
  for(i = 0; i < N; i++){
    a = N;
    b = -1;
    for(c = 0; c < 4; c++){
      if(!A[c])
        continue;
      for(j = 0; j < a; j++)
        if(A[c][(size_t)i*N + j] != 0.0)
          a = j;
      for(j = N - 1; j > b; j--)
        if(A[c][(size_t)i*N + j] != 0.0)
          b = j;
    }
    op->j0[i] = a;
    op->j1[i] = b;
  }
}

/* K_k = sum_{l<=k} W[l] + k Ks dt, dense in segment order, plus its band */
struct fd_ops *fd_sys_ops(struct fd_sys *s, int k)
{
  int q, a, b, l, i, j, ns, nr;
  double *Ws, *Wn, thr, amax = 0.0;
  struct fd_ops *op;
  struct fd_pair *p;
  int r;
  int rev;
  int jj;
  for(q = 0; q < s->nops; q++)
    if(s->ops[q].k == k && !s->ops[q].nl)
      return s->ops + q;
  if(s->nops >= 16)
    return NULL;
  op = s->ops + s->nops;
  memset(op, 0, sizeof(*op));
  op->k = k;
  op->Ks = (double *)malloc(sizeof(double) * (size_t)s->N * s->N);
  op->Kn = (double *)malloc(sizeof(double) * (size_t)s->N * s->N);
  for(i = 0; i < s->N * s->N; i++){
    op->Ks[i] = s->Ks[i] * s->dt * k;
    op->Kn[i] = s->Kn[i] * s->dt * k;
  }
  for(a = 0; a < s->nsrc; a++)
    for(b = 0; b < s->nseg; b++){
      p = s->pairs[a * s->nseg + b];
      r = s->src_of[a];
      rev = s->src_rev[a];
      ns = p->src->n;
      nr = p->rcv->n;
      Ws = (double *)malloc(sizeof(double) * ns * nr);
      Wn = (double *)malloc(sizeof(double) * ns * nr);
      for(l = 1; l <= (k < p->L ? k : p->L); l++){
        fd_pair_W_dense(p, l, Ws, Wn);
        for(i = 0; i < nr; i++)
          for(j = 0; j < ns; j++){
            jj = rev ? ns - 1 - j : j;
            op->Ks[(size_t)(s->off[b] + i) * s->N + s->off[r] + jj] += Ws[i * ns + j];
            op->Kn[(size_t)(s->off[b] + i) * s->N + s->off[r] + jj] += Wn[i * ns + j];
          }
      }
      free(Ws);
      free(Wn);
    }
  if(s->gather){                                 /* MPI: the rows of the other ranks, before the pruning */
    s->gather(s->gather_ctx, op->Ks, s->N);
    s->gather(s->gather_ctx, op->Kn, s->N);
    if(op->Cs)
      s->gather(s->gather_ctx, op->Cs, s->N);
    if(op->Cn)
      s->gather(s->gather_ctx, op->Cn, s->N);
  }
  /* prune FFT round-trip noise so that the band is the physical one */
  for(i = 0; i < s->N * s->N; i++)
    if(fabs(op->Ks[i]) > amax)
      amax = fabs(op->Ks[i]);
  thr = 1e-13 * amax;
  for(i = 0; i < s->N * s->N; i++){
    if(fabs(op->Ks[i]) <= thr)
      op->Ks[i] = 0.0;
    if(fabs(op->Kn[i]) <= thr)
      op->Kn[i] = 0.0;
  }
  op_band(s, op);
  op_ranges(op, s->N);
  s->nops++;
  return op;
}

/* B_k and C_k for second-order marching (see fd_ops): with lag l = k - j + 1 and
   w(l) = (k - l + 1/2)/k, B_k = sum_l w(l) K[l] + (w(1) - 1) eta I and
   C_k = sum_l (1 - w(l)) K[l] + (1 - w(1)) eta I, K[l] = W[l] + Ks dt; eta on the shear diagonal only */
struct fd_ops *fd_sys_ops_nl(struct fd_sys *s, int k)
{
  int q, a, b, l, i, j, ns, nr;
  double *Ws, *Wn, thr, amax = 0.0, w1 = (k - 0.5) / k;
  size_t NN = (size_t)s->N * s->N, ii;
  struct fd_ops *op;
  struct fd_pair *p;
  int r;
  int rev;
  int jj;
  double w;
  size_t idx;
  for(q = 0; q < s->nops; q++)
    if(s->ops[q].k == k && s->ops[q].nl)
      return s->ops + q;
  if(s->nops >= 16)
    return NULL;
  op = s->ops + s->nops;
  memset(op, 0, sizeof(*op));
  op->k = k;
  op->nl = 1;
  op->Ks = (double *)malloc(sizeof(double) * NN);
  op->Kn = (double *)malloc(sizeof(double) * NN);
  op->Cs = (double *)malloc(sizeof(double) * NN);
  op->Cn = (double *)malloc(sizeof(double) * NN);
  for(ii = 0; ii < NN; ii++){                     /* static part: sum_l w(l) = sum_l (1 - w(l)) = k/2 */
    op->Ks[ii] = op->Cs[ii] = s->Ks[ii] * s->dt * 0.5 * k;
    op->Kn[ii] = op->Cn[ii] = s->Kn[ii] * s->dt * 0.5 * k;
  }
  for(a = 0; a < s->nsrc; a++)
    for(b = 0; b < s->nseg; b++){
      p = s->pairs[a * s->nseg + b];
      r = s->src_of[a];
      rev = s->src_rev[a];
      ns = p->src->n;
      nr = p->rcv->n;
      Ws = (double *)malloc(sizeof(double) * ns * nr);
      Wn = (double *)malloc(sizeof(double) * ns * nr);
      for(l = 1; l <= (k < p->L ? k : p->L); l++){
        w = (k - l + 0.5) / k;
        fd_pair_W_dense(p, l, Ws, Wn);
        for(i = 0; i < nr; i++)
          for(j = 0; j < ns; j++){
            jj = rev ? ns - 1 - j : j;
            idx = (size_t)(s->off[b] + i) * s->N + s->off[r] + jj;
            op->Ks[idx] += w * Ws[i * ns + j];
            op->Cs[idx] += (1.0 - w) * Ws[i * ns + j];
            op->Kn[idx] += w * Wn[i * ns + j];
            op->Cn[idx] += (1.0 - w) * Wn[i * ns + j];
          }
      }
      free(Ws);
      free(Wn);
    }
  for(i = 0; i < s->N; i++){
    op->Ks[(size_t)i * s->N + i] += (w1 - 1.0) * s->eta;
    op->Cs[(size_t)i * s->N + i] += (1.0 - w1) * s->eta;
  }
  if(s->gather){                                 /* MPI: the rows of the other ranks, before the pruning */
    s->gather(s->gather_ctx, op->Ks, s->N);
    s->gather(s->gather_ctx, op->Kn, s->N);
    if(op->Cs)
      s->gather(s->gather_ctx, op->Cs, s->N);
    if(op->Cn)
      s->gather(s->gather_ctx, op->Cn, s->N);
  }
  for(ii = 0; ii < NN; ii++)
    if(fabs(op->Ks[ii]) > amax)
      amax = fabs(op->Ks[ii]);
  thr = 1e-13 * amax;
  for(ii = 0; ii < NN; ii++){
    if(fabs(op->Ks[ii]) <= thr)
      op->Ks[ii] = 0.0;
    if(fabs(op->Kn[ii]) <= thr)
      op->Kn[ii] = 0.0;
    if(fabs(op->Cs[ii]) <= thr)
      op->Cs[ii] = 0.0;
    if(fabs(op->Cn[ii]) <= thr)
      op->Cn[ii] = 0.0;
  }
  op_band(s, op);
  op_ranges(op, s->N);
  s->nops++;
  return op;
}

/* ---------------- slip weakening ---------------- */
/* y = A x, A one of the operators of op */
static void dense_mult(const struct fd_ops *op, int N, const double *A, const double *x, double *y)
{
  int i, j;
  double a;
  const double *r;
  for(i = 0; i < N; i++){
    a = 0.0;
    r = A + (size_t)i * N;
    for(j = op->j0[i]; j <= op->j1[i]; j++)
      a += r[j] * x[j];
    y[i] = a;
  }
}

/* exact coupled solve with an active-set loop (stepper.SlipWeakening._solve_coupled) */
int fd_slipweak_solve(struct fd_slipweak *f, struct fd_sys *s, struct fd_ops *op, const double *H, const double *Hn,
    const double *sigma0, int normal_coupling, double t, double dt, const double *delta,
    const double *Vguess, double *V, double *sigma)
{
  int N = s->N, bw = op->bw, ldab = 3 * bw + 1, i, j, it, changed, max_iter = 12;
  double *sig = (double *)malloc(sizeof(double) * N), *mu_slip = (double *)malloc(sizeof(double) * N);
  double *slope0 = (double *)malloc(sizeof(double) * N), *str0 = (double *)malloc(sizeof(double) * N);
  double *ab = (double *)malloc(sizeof(double) * (size_t)ldab * N), *rhs = (double *)calloc(N, sizeof(double));
  double *Vn = (double *)malloc(sizeof(double) * N), *tau = (double *)malloc(sizeof(double) * N), *tmp = (double *)malloc(sizeof(double) * N);
  int *active = (int *)calloc(N, sizeof(int)), *sat = (int *)calloc(N, sizeof(int));
  double muf, fr, strength0, slope;
  double r;
  int neg;
  int over;
  int cross;
  int uncross;
  int ib;
  /* normal stress with the guessed slip rate */
  if(normal_coupling){
    dense_mult(op, N, op->Kn, Vguess, tmp);
    for(i = 0; i < N; i++)
      sig[i] = sigma0[i] + s->nsign * (Hn[i] + tmp[i]);
  }else
    for(i = 0; i < N; i++)
      sig[i] = sigma0[i];
  /* no strength from a tensile normal stress (strength = cohesion + mu max(sigma, 0), as in SCEC TPV10 to 13) */
  for(i = 0; i < N; i++)
    if(sig[i] < 0.0)
      sig[i] = 0.0;
  for(i = 0; i < N; i++){
    r = delta[i] / f->d0;
    if(r > 1.0)
      r = 1.0;
    if(f->dugdale){
      mu_slip[i] = delta[i] < f->d0 ? f->mu_s[i] : f->mu_d[i];
      slope0[i] = 0.0;
    } else{
      mu_slip[i] = f->mu_s[i] - (f->mu_s[i] - f->mu_d[i]) * r;
      slope0[i] = delta[i] < f->d0 ? sig[i] * (f->mu_s[i] - f->mu_d[i]) * dt / f->d0 : 0.0;
    }
    if(f->force_time){
      fr = (t - f->force_time[i]) / (f->force_t0 > 1e-12 ? f->force_t0 : 1e-12);
      if(fr < 0.0)
        fr = 0.0;
      if(fr > 1.0)
        fr = 1.0;
      muf = f->mu_s[i] - (f->mu_s[i] - f->mu_d[i]) * fr;
      if(muf < mu_slip[i]){
        mu_slip[i] = muf;
        slope0[i] = 0.0;
      }
    }
    str0[i] = sig[i] * mu_slip[i] + (f->coh ? f->coh[i] : 0.0);
  }
  /* initial active set */
  op_mult(op, N, Vguess, tmp);
  for(i = 0; i < N; i++){
    active[i] = (H[i] + tmp[i] > str0[i]) || (Vguess[i] > 0.0);
    if(f->locked && f->locked[i])
      active[i] = 0;
  }
  for(i = 0; i < N; i++)
    V[i] = 0.0;
  for(it = 0; it < max_iter; it++){
    memcpy(ab, op->ab, sizeof(double) * (size_t)ldab * N);
    for(i = 0; i < N; i++){
      strength0 = sat[i] ? sig[i] * f->mu_d[i] + (f->coh ? f->coh[i] : 0.0) : str0[i];
      slope = sat[i] ? 0.0 : slope0[i];
      ib = op->ipm ? op->ipm[i] : i;                    /* row of element i in the band's order */
      if(active[i]){
        ab[(2 * bw) + (size_t)ib * ldab] += slope;          /* diagonal (i,i) */
        rhs[i] = strength0 - H[i];
      }else{
        for(j = (ib - bw > 0 ? ib - bw : 0); j <= (ib + bw < N - 1 ? ib + bw : N - 1); j++)
          ab[(2 * bw + ib - j) + (size_t)j * ldab] = (j == ib) ? 1.0 : 0.0;
        rhs[i] = 0.0;
      }
    }
    if(op_band_solve(op, N, ab, rhs, Vn) != 0){
      fprintf(stderr, "fd_slipweak_solve: band solve failed\n");
      break;
    }
    for(i = 0; i < N; i++)
      if(!active[i])
        Vn[i] = 0.0;
    op_mult(op, N, Vn, tmp);
    changed = 0;
    for(i = 0; i < N; i++){
      strength0 = sat[i] ? sig[i] * f->mu_d[i] + (f->coh ? f->coh[i] : 0.0) : str0[i];
      tau[i] = H[i] + tmp[i];
      neg = active[i] && Vn[i] < 0.0;
      over = (!active[i]) && tau[i] > strength0 && !(f->locked && f->locked[i]);
      cross = active[i] && !sat[i] && delta[i] < f->d0 && delta[i] + Vn[i] * dt > f->d0;
      uncross = active[i] && sat[i] && delta[i] < f->d0 && delta[i] + Vn[i] * dt < f->d0;
      if(neg || over || cross || uncross)
        changed = 1;
      V[i] = Vn[i];
      if(neg)
        active[i] = 0;
      if(over)
        active[i] = 1;
      if(cross)
        sat[i] = 1;
      if(uncross)
        sat[i] = 0;
    }
    if(!changed)
      break;
  }
  for(i = 0; i < N; i++)
    if(V[i] < 0.0)
      V[i] = 0.0;
  if(normal_coupling){
    dense_mult(op, N, op->Kn, V, tmp);
    for(i = 0; i < N; i++)
      sigma[i] = sigma0[i] + s->nsign * (Hn[i] + tmp[i]);
  }else
    for(i = 0; i < N; i++)
      sigma[i] = sigma0[i];
  free(sig);
  free(mu_slip);
  free(slope0);
  free(str0);
  free(ab);
  free(rhs);
  free(Vn);
  free(tau);
  free(tmp);
  free(active);
  free(sat);
  return it;
}

/* ---------------- state and step ---------------- */
/* the normal-stress floor of element i: -sigma_floor, or its normal stress at the start of the phase
   if that is smaller, since the floor stops a decrease and does not raise sigma (as in the QD part,
   rsf_engine.c) */
static double sigma_floor_of(const struct fd_state *st, int i)
{
  return (st->sigma0[i] > 0.0 && st->sigma0[i] < st->sigma_floor) ? st->sigma0[i] : st->sigma_floor;
}

/* the normal-stress floor of the dynamic phase (st->sigma_floor > 0): sigma below it is set to it,
   the elements at it counted (st->nfloor, the largest count in st->nfloor_max) */
static void sigma_apply_floor(struct fd_state *st)
{
  int i, n;
  double fl;
  if(st->sigma_floor <= 0.0)
    return;
  n = 0;
  st->floor_def_end = 0.0;
  for(i = 0; i < st->N; i++){
    fl = sigma_floor_of(st, i);
    if(st->sigma[i] < fl){
      if(fl - st->sigma[i] > st->floor_def_end)
        st->floor_def_end = fl - st->sigma[i];
      st->sigma[i] = fl;
      n++;
    }
  }
  st->nfloor = n;
  if(st->floor_def_end > st->floor_def)
    st->floor_def = st->floor_def_end;
  if(n > st->nfloor_max)
    st->nfloor_max = n;
}

/* the same floor on the normal stress sig that enters a friction solve: without it an element whose
   normal stress is tensile gets a strength of the wrong sign, which pushes with the slip and makes the
   slip rate flip its sign from step to step (PD07 at 250 m, top of a splay, 2026-12-23) */
static void sigma_floor_solve(const struct fd_state *st, double *sig)
{
  int i;
  double fl;
  if(st->sigma_floor <= 0.0)
    return;
  for(i = 0; i < st->N; i++){
    fl = sigma_floor_of(st, i);
    if(sig[i] < fl)
      sig[i] = fl;
  }
}

/* the marcher state of N elements, all fields zero */
struct fd_state *fd_state_create(int N)
{
  struct fd_state *st = (struct fd_state *)calloc(1, sizeof(*st));
  st->N = N;
  st->k = 1;
  st->delta = calloc(N, sizeof(double));
  st->V = calloc(N, sizeof(double));
  st->tau = calloc(N, sizeof(double));
  st->sigma = calloc(N, sizeof(double));
  st->tau0 = calloc(N, sizeof(double));
  st->taudot = calloc(N, sizeof(double));
  st->sigma0 = calloc(N, sizeof(double));
  st->Hn_dot = calloc(N, sizeof(double));
  st->psi = calloc(N, sizeof(double));
  st->H = calloc(N, sizeof(double));
  st->Hn = calloc(N, sizeof(double));
  st->hs = calloc(N, sizeof(double));
  st->hn = calloc(N, sizeof(double));
  st->work = calloc(N, sizeof(double));
  return st;
}
/* free a marcher state */
void fd_state_free(struct fd_state *st)
{
  if(!st)
    return;
  free(st->delta);
  free(st->V);
  free(st->tau);
  free(st->sigma);
  free(st->tau0);
  free(st->taudot);
  free(st->sigma0);
  free(st->Hn_dot);
  free(st->psi);
  free(st->H);
  free(st->Hn);
  free(st->hs);
  free(st->hn);
  free(st->work);
  free(st);
}



/* one second-order step of k substeps with slip weakening: the slip rate linear over the step
   (operators B_k, C_k of fd_sys_ops_nl), history pushed by fd_sys_push_lin */
static int fd_step_slipweak_nl(struct fd_sys *s, struct fd_state *st, struct fd_slipweak *f, int k)
{
  int i, N = s->N;
  double dt = s->dt * k, t1 = st->t + dt, *Vold, *d1;
  struct fd_ops *op = fd_sys_ops_nl(s, k);
  if(!op)
    return -1;
  Vold = (double *)malloc(sizeof(double) * N);
  d1 = (double *)calloc((size_t)N, sizeof(double));      /* calloc: silences -Wmaybe-uninitialized */
  memcpy(Vold, st->V, sizeof(double) * N);
  fd_sys_static(s, st->delta, st->H, st->Hn);
  fd_sys_history(s, k + 1, st->hs, st->normal_coupling ? st->hn : NULL);    /* st->hn stays 0 without coupling */
  dense_mult(op, N, op->Cs, Vold, st->work);
  for(i = 0; i < N; i++){
    st->H[i] += st->tau0[i] + st->taudot[i] * t1 + st->hs[i] + st->work[i];
    st->Hn[i] += st->Hn_dot[i] * t1 + st->hn[i];
    d1[i] = st->delta[i] + 0.5 * dt * Vold[i];     /* slip at t1 = d1 + (dt/2) V */
  }
  if(st->normal_coupling){                         /* normal stress: Hn + Cn V_old + Bn V */
    dense_mult(op, N, op->Cn, Vold, st->work);
    for(i = 0; i < N; i++)
      st->Hn[i] += st->work[i];
  }
  fd_slipweak_solve(f, s, op, st->H, st->Hn, st->sigma0, st->normal_coupling, t1, 0.5 * dt, d1, st->V, st->work, st->sigma);
  memcpy(st->V, st->work, sizeof(double) * N);
  op_mult(op, N, st->V, st->work);
  for(i = 0; i < N; i++)
    st->tau[i] = st->H[i] + st->work[i];
  fd_sys_push_lin(s, Vold, st->V, k);
  for(i = 0; i < N; i++)
    st->delta[i] += 0.5 * (Vold[i] + st->V[i]) * dt;
  st->t = t1;
  st->n++;
  st->k = k;
  free(Vold);
  free(d1);
  return 0;
}

/* one step of k substeps with slip weakening (fd_march.h): static, loading and the history beyond
   the step form H, the first-lag operator K_k couples the unknown rates, fd_slipweak_solve finds
   them; first order (rate constant over the step) unless st->nl */
int fd_step_slipweak(struct fd_sys *s, struct fd_state *st, struct fd_slipweak *f, int k)
{
  int i, N = s->N;
  double dt = s->dt * k, t1 = st->t + dt;
  struct fd_ops *op;
  if(st->nl)
    return fd_step_slipweak_nl(s, st, f, k);
  op = fd_sys_ops(s, k);
  if(!op)
    return -1;
  /* known parts: static + loading + history beyond the current step */
  fd_sys_static(s, st->delta, st->H, st->Hn);
  fd_sys_history(s, k + 1, st->hs, st->normal_coupling ? st->hn : NULL);    /* st->hn stays 0 without coupling */
  for(i = 0; i < N; i++){
    st->H[i] += st->tau0[i] + st->taudot[i] * t1 + st->hs[i];
    st->Hn[i] += st->Hn_dot[i] * t1 + st->hn[i];
  }
  fd_slipweak_solve(f, s, op, st->H, st->Hn, st->sigma0, st->normal_coupling, t1, dt, st->delta, st->V, st->work, st->sigma);
  memcpy(st->V, st->work, sizeof(double) * N);
  op_mult(op, N, st->V, st->work);
  for(i = 0; i < N; i++)
    st->tau[i] = st->H[i] + st->work[i];
  fd_sys_push_k(s, st->V, k);
  for(i = 0; i < N; i++)
    st->delta[i] += st->V[i] * dt;
  st->t = t1;
  st->n++;
  st->k = k;
  return 0;
}

/* ---------------- rate and state (aging or slip law) ---------------- */
double fd_rsf_tau(const struct fd_rsf *f, int i, double V, double psi, double sigma)
{
  return f->a[i] * sigma * asinh(V / (2.0 * f->v0) * exp(psi / f->a[i]));
}
/* d tau / d V of the regularized friction law (even in V) */
double fd_rsf_dtau(const struct fd_rsf *f, int i, double V, double psi, double sigma)
{
  double e = exp(psi / f->a[i]), z = V / (2.0 * f->v0) * e;
  return f->a[i] * sigma * e / (2.0 * f->v0) / sqrt(1.0 + z * z);
}
/* exact solution of the state evolution over dt at the mean slip rate. Aging law (Lapusta et al.
   2000): theta = dc/v0 exp((psi - f0)/b); theta' = dc/V + (theta - dc/V) exp(-V dt/dc). Slip law:
   psi' = psi_ss + (psi - psi_ss) exp(-V dt/dc), psi_ss = f0 - b ln(V/v0), with the floor
   vmin_state on V as in rsf_state_rate_bd (rsf_engine.c) */
double fd_rsf_psi_advance(const struct fd_rsf *f, int i, double psi, double Va, double Vb, double dt)
{
  double V, th, thn, x, pss;
  if(f->b[i] == 0.0)
    return psi;                                    /* no state effect: psi stays (as rsf_state_rate_bd of the QD part) */
  V = 0.5 * (fabs(Va) + fabs(Vb));
  if(f->state_law == FD_RSF_SLIP){
    if(V < f->vmin_state)
      V = f->vmin_state;
    pss = f->f0 - f->b[i] * log(V / f->v0);
    return psi - (psi - pss) * (-expm1(-V * dt / f->dc[i]));
  }
  th = f->dc[i] / f->v0 * exp((psi - f->f0) / f->b[i]);
  /* theta' = theta exp(-x) + dt (1 - exp(-x)) / x with x = V dt / dc: the same solution as
     dc/V + (theta - dc/V) exp(-x), but without the cancellation of dc/V against itself, which
     for a locked element (V = 0, floored at 1e-30) lost theta and gave theta' = 0, psi = -inf
     (PD13 at 1 km, a splay element under negative shear stress, 2026-11-16) */
  x = V * dt / f->dc[i];
  if(x < 1e-8)
    thn = th * (1.0 - x) + dt * (1.0 - 0.5 * x);
  else
    thn = th * exp(-x) - dt * expm1(-x) / x;
  return f->f0 + f->b[i] * log(f->v0 * thn / f->dc[i]);
}

/* elementwise bracketed Newton in u = ln |V| on Hloc + k11 V = tau_f(V): g is
   strictly decreasing in u since k11 < 0. The friction law is odd in V, so the slip rate has the
   sign of Hloc (the stress with the element at rest) and the solve works on |Hloc|; slip in both
   directions, as in the QD solver (formerly an element with Hloc <= 0 was held locked) */
static double rsf_local(const struct fd_rsf *f, int i, double Hloc, double k11, double sigma, double psi, double Vg)
{
  double u, lo = -700.0, hi = 50.0, g, dg, un, V, sg;
  int it;
  if(Hloc == 0.0)
    return 0.0;
  sg = (Hloc < 0.0) ? -1.0 : 1.0;
  Hloc = fabs(Hloc);
  Vg = fabs(Vg);
  u = log(Vg > 1e-300 ? Vg : 1e-300);
  if(u < -700.0)
    u = -700.0;
  if(u > 50.0)
    u = 50.0;
  for(it = 0; it < 200; it++){
    V = exp(u);
    g = Hloc + k11 * V - fd_rsf_tau(f, i, V, psi, sigma);
    if(g > 0.0){
      if(u > lo)
        lo = u;
    } else {
      if(u < hi)
        hi = u;
    }
    dg = (k11 - fd_rsf_dtau(f, i, V, psi, sigma)) * V;
    un = (dg != 0.0 && isfinite(dg)) ? u - g / dg : 0.5 * (lo + hi);
    if(!isfinite(un) || un <= lo || un >= hi)
      un = 0.5 * (lo + hi);
    if(fabs(un - u) < f->tol){
      u = un;
      break;
    }
    u = un;
  }
  return sg * exp(u);
}

/* the sign of each element's slip rate: that of its stress with the element at rest and the others
   at V (H + K V - K_ii V_i), since the friction law is odd in V (0 counts as positive) */
static void rsf_signs(const struct fd_sys *s, struct fd_ops *op, const double *H, const double *V,
                      double *tmp, double *sg)
{
  int i, N;
  double r;
  N = s->N;
  op_mult(op, N, V, tmp);
  for(i = 0; i < N; i++){
    r = H[i] + tmp[i] - op->Ks[(size_t)i * N + i] * V[i];
    sg[i] = (r < 0.0) ? -1.0 : 1.0;
  }
}

/* Newton on the banded system in u = ln |V|, V = sg exp(u), with the signs sg held fixed:
   returns 1 if converged (V set), 0 otherwise (u left at the last iterate) */
static int rsf_newton(const struct fd_rsf *f, struct fd_sys *s, struct fd_ops *op, const double *H, const double *sigma,
    const double *psi, const double *sg, double *u, double *V, double *g, double *du, double *ab, double *tmp, int *nit)
{
  int N, bw, ldab, i, j, it, oi, oj;
  double dmax, d;
  N = s->N;
  bw = op->bw;
  ldab = 3 * bw + 1;
  for(it = 0; it < f->max_iter; it++){
    for(i = 0; i < N; i++)
      V[i] = sg[i] * exp(u[i]);
    op_mult(op, N, V, tmp);
    for(i = 0; i < N; i++)
      g[i] = H[i] + tmp[i] - fd_rsf_tau(f, i, V[i], psi[i], sigma[i]);
    /* Jacobian in u: (K - diag(dtau/dV)) diag(V), band storage: column j scaled by V_j (dtau/dV
       is even in V, V carries the sign) */
    /* the band in op's order: row and column b are element pm[b] (the identity without pm) */
    for(j = 0; j < N; j++){
      oj = op->pm ? op->pm[j] : j;
      for(i = (j - bw > 0 ? j - bw : 0); i <= (j + bw < N - 1 ? j + bw : N - 1); i++)
        ab[(2 * bw + i - j) + (size_t)j * ldab] = op->ab[(2 * bw + i - j) + (size_t)j * ldab] * V[oj];
    }
    for(i = 0; i < N; i++){
      oi = op->pm ? op->pm[i] : i;
      ab[(2 * bw) + (size_t)i * ldab] -= fd_rsf_dtau(f, oi, V[oi], psi[oi], sigma[oi]) * V[oi];
    }
    for(i = 0; i < N; i++){
      if(!isfinite(g[i]) || !isfinite(ab[(2 * bw) + (size_t)i * ldab]))
        break;
    }
    if(i < N)
      break;
    if(op_band_solve(op, N, ab, g, du) != 0)
      break;
    dmax = 0.0;
    for(i = 0; i < N; i++){
      d = -du[i];
      if(!isfinite(d)){
        dmax = INFINITY;
        break;
      }
      if(d > 2.0)
        d = 2.0;
      if(d < -2.0)
        d = -2.0;
      u[i] += d;
      if(u[i] < -70.0)
        u[i] = -70.0;
      if(u[i] > 10.0)
        u[i] = 10.0;
      if(fabs(d) > dmax)
        dmax = fabs(d);
    }
    if(!isfinite(dmax))
      break;
    if(dmax < f->tol){
      for(i = 0; i < N; i++)
        V[i] = sg[i] * exp(u[i]);
      *nit = it;
      return 1;
    }
  }
  *nit = it;
  return 0;
}

/* the coupled solve of one step (fd_march.h): signs, Newton (rsf_newton) with sign check and
   restarts of flipped elements, else the elementwise fixed point */
int fd_rsf_solve(const struct fd_rsf *f, struct fd_sys *s, struct fd_ops *op, const double *H, const double *sigma,
    const double *psi, const double *Vg, double *V)
{
  int N, i, it, round, flips, ok, nit;
  double *u, *g, *du, *ab, *tmp, *k11, *sg, *sg2;
  double dmax, Vi, d0;
  size_t need;
  N = s->N;
  /* the workspace of the system, grown on demand (8 vectors and the band) */
  need = (size_t)8 * N + (size_t)(3 * op->bw + 1) * N;
  if(need > s->ws_n){
    free(s->ws);
    s->ws = (double *)malloc(sizeof(double) * need);
    s->ws_n = need;
  }
  u = s->ws;
  g = u + N;
  du = g + N;
  tmp = du + N;
  k11 = tmp + N;
  sg = k11 + N;
  sg2 = sg + N;
  ab = sg2 + N;
  for(i = 0; i < N; i++){
    u[i] = log(fabs(Vg[i]) > 1e-30 ? fabs(Vg[i]) : 1e-30);
    if(u[i] < -70.0)
      u[i] = -70.0;
    if(u[i] > 10.0)
      u[i] = 10.0;
  }
  /* the signs from the guess; after convergence they must agree with the stress at rest of each
     element, else the disagreeing ones are flipped and Newton runs again (a few rounds) */
  rsf_signs(s, op, H, Vg, tmp, sg);
  ok = 0;
  it = 0;
  for(round = 0; round < 4; round++){
    ok = rsf_newton(f, s, op, H, sigma, psi, sg, u, V, g, du, ab, tmp, &nit);
    it += nit;
    if(!ok)
      break;
    rsf_signs(s, op, H, V, tmp, sg2);
    flips = 0;
    for(i = 0; i < N; i++)
      if(sg2[i] != sg[i]){
        sg[i] = sg2[i];
        u[i] = -70.0;                            /* restart that element from rest */
        flips++;
      }
    if(flips == 0)
      break;
    ok = 0;
  }
  if(ok){
    return it;
  }
  /* fallback: fixed point of the elementwise solve with lagged neighbours (signed) */
  for(i = 0; i < N; i++){
    k11[i] = op->Ks[(size_t)i * N + i];
    V[i] = sg[i] * exp(u[i]);
  }
  for(it = 0; it < 60; it++){
    op_mult(op, N, V, tmp);
    dmax = 0.0;
    for(i = 0; i < N; i++){
      Vi = rsf_local(f, i, H[i] + tmp[i] - k11[i] * V[i], k11[i], sigma[i], psi[i], V[i]);
      d0 = fabs(V[i]) > 1e-30 ? fabs(V[i]) : 1e-30;
      if(fabs(Vi - V[i]) / d0 > dmax)
        dmax = fabs(Vi - V[i]) / d0;
      g[i] = Vi;
    }
    memcpy(V, g, sizeof(double) * N);
    if(dmax < f->tol)
      break;
  }
  return -(it + 1);
}

/* the corrector of a step: normal stress and state from the latest rates Vs, then the coupled solve for st->V. With normal stress coupling the solve is
   repeated until the normal stress it used agrees with the one its rates produce (relative change below FD_SIG_TOL, at most -fd_sig_maxit solves): with one solve the friction law was violated by up to 0.9 MPa where a front reaches the free surface of a dipping
   fault (2026-12-23). Vold: rates at the start of the step; Vs is overwritten */
#define FD_SIG_TOL 1e-4
static void rsf_correct(struct fd_sys *s, struct fd_state *st, const struct fd_rsf *f, struct fd_ops *op, const double *Vold, double dt,
                        double *sig, double *psi_s, double *Vs)
{
  int i, it, N = s->N, maxit;
  double *sn, ch, d;
  maxit = fd_opt.sig_maxit > 1 ? fd_opt.sig_maxit : 1;
  sn = st->normal_coupling ? (double *)malloc(sizeof(double) * N) : NULL;
  if(sn){
    dense_mult(op, N, op->Kn, Vs, sn);
    for(i = 0; i < N; i++)
      sig[i] = st->sigma0[i] + s->nsign * (st->Hn[i] + sn[i]);
    sigma_floor_solve(st, sig);
  }
  for(it = 0; it < maxit; it++){
    for(i = 0; i < N; i++)
      psi_s[i] = fd_rsf_psi_advance(f, i, st->psi[i], Vold[i], Vs[i], dt);
    if(fd_rsf_solve(f, s, op, st->H, sig, psi_s, Vs, st->V) < 0)
      st->nfallback++;
    if(!sn)
      break;
    dense_mult(op, N, op->Kn, st->V, sn);
    for(i = 0; i < N; i++)
      sn[i] = st->sigma0[i] + s->nsign * (st->Hn[i] + sn[i]);
    sigma_floor_solve(st, sn);
    ch = 0.0;
    for(i = 0; i < N; i++){
      d = fabs(sn[i] - sig[i]) / (fabs(sn[i]) + 1.0);
      if(d > ch)
        ch = d;
    }
    st->nsigit++;
    if(ch < FD_SIG_TOL || it == maxit - 1){
      if(ch > st->sigres)
        st->sigres = ch;                           /* the largest mismatch a step was left with */
      break;
    }
    memcpy(sig, sn, sizeof(double) * N);
    memcpy(Vs, st->V, sizeof(double) * N);
  }
  free(sn);
}

/* one step of k dt_min: predictor-corrector in psi (exact state update at the
   mean slip rate), coupled solve for V twice (stepper.RateState.solve) */
/* one second-order step of k substeps with rate and state (as fd_step_slipweak_nl) */
static int fd_step_rsf_nl(struct fd_sys *s, struct fd_state *st, const struct fd_rsf *f, int k)
{
  int i, N = s->N;
  double dt = s->dt * k, t1 = st->t + dt, *psi_s = st->work, *Vs, *sig, *Vold;
  struct fd_ops *op = fd_sys_ops_nl(s, k);
  double tp0 = fd_now(), tp1;
  if(!op)
    return -1;
  Vs = (double *)calloc((size_t)N, sizeof(double));
  sig = (double *)calloc((size_t)N, sizeof(double));
  Vold = (double *)malloc(sizeof(double) * N);
  memcpy(Vold, st->V, sizeof(double) * N);
  for(i = 0; i < N; i++)
    sig[i] = st->sigma0[i];
  fd_sys_static(s, st->delta, st->H, st->Hn);
  tp1 = fd_now();
  fd_prof[1] += tp1 - tp0;
  tp0 = tp1;
  fd_sys_history(s, k + 1, st->hs, st->normal_coupling ? st->hn : NULL);    /* st->hn stays 0 without coupling */
  tp1 = fd_now();
  fd_prof[0] += tp1 - tp0;
  tp0 = tp1;
  dense_mult(op, N, op->Cs, Vold, Vs);
  for(i = 0; i < N; i++){
    st->H[i] += st->tau0[i] + st->taudot[i] * t1 + st->hs[i] + Vs[i];
    st->Hn[i] += st->Hn_dot[i] * t1 + st->hn[i];
  }
  if(st->normal_coupling){                         /* normal stress: Hn + Cn V_old + Bn V */
    dense_mult(op, N, op->Cn, Vold, Vs);
    for(i = 0; i < N; i++)
      st->Hn[i] += Vs[i];
    dense_mult(op, N, op->Kn, Vold, sig);
    for(i = 0; i < N; i++)
      sig[i] = st->sigma0[i] + s->nsign * (st->Hn[i] + sig[i]);
    sigma_floor_solve(st, sig);
  }
  /* predictor, corrector: state over the step at the mean rate */
  for(i = 0; i < N; i++)
    psi_s[i] = fd_rsf_psi_advance(f, i, st->psi[i], Vold[i], Vold[i], dt);
  fd_rsf_solve(f, s, op, st->H, sig, psi_s, Vold, Vs);
  rsf_correct(s, st, f, op, Vold, dt, sig, psi_s, Vs);
  tp1 = fd_now();
  fd_prof[2] += tp1 - tp0;
  tp0 = tp1;
  memcpy(st->psi, psi_s, sizeof(double) * N);
  op_mult(op, N, st->V, Vs);
  for(i = 0; i < N; i++)
    st->tau[i] = st->H[i] + Vs[i];
  if(st->normal_coupling){
    dense_mult(op, N, op->Kn, st->V, sig);
    for(i = 0; i < N; i++)
      st->sigma[i] = st->sigma0[i] + s->nsign * (st->Hn[i] + sig[i]);
  } else
    for(i = 0; i < N; i++)
      st->sigma[i] = st->sigma0[i];
  sigma_apply_floor(st);
  fd_sys_push_lin(s, Vold, st->V, k);
  tp1 = fd_now();
  fd_prof[3] += tp1 - tp0;
  tp0 = tp1;
  for(i = 0; i < N; i++)
    st->delta[i] += 0.5 * (Vold[i] + st->V[i]) * dt;
  st->t = t1;
  st->n++;
  st->k = k;
  free(Vs);
  free(sig);
  free(Vold);
  return 0;
}

/* one step of k substeps with rate and state (fd_march.h): H as for slip weakening, the coupled
   solve fd_rsf_solve (signed rates), the state advanced exactly over the step
   (fd_rsf_psi_advance with the rates at both ends); first order unless st->nl */
int fd_step_rsf(struct fd_sys *s, struct fd_state *st, const struct fd_rsf *f, int k)
{
  int i, N = s->N;
  double dt = s->dt * k, t1 = st->t + dt, *psi_s = st->work, *Vs, *sig, *V0;
  double tp0, tp1;
  struct fd_ops *op;
  if(st->nl)
    return fd_step_rsf_nl(s, st, f, k);
  op = fd_sys_ops(s, k);
  if(!op)
    return -1;
  tp0 = fd_now();
  Vs = (double *)calloc((size_t)N, sizeof(double));
  sig = (double *)calloc((size_t)N, sizeof(double));
  V0 = (double *)malloc(sizeof(double) * N);
  memcpy(V0, st->V, sizeof(double) * N);
  for(i = 0; i < N; i++)
    sig[i] = st->sigma0[i];
  fd_sys_static(s, st->delta, st->H, st->Hn);
  tp1 = fd_now();
  fd_prof[1] += tp1 - tp0;
  tp0 = tp1;
  fd_sys_history(s, k + 1, st->hs, st->normal_coupling ? st->hn : NULL);    /* st->hn stays 0 without coupling */
  tp1 = fd_now();
  fd_prof[0] += tp1 - tp0;
  tp0 = tp1;
  for(i = 0; i < N; i++){
    st->H[i] += st->tau0[i] + st->taudot[i] * t1 + st->hs[i];
    st->Hn[i] += st->Hn_dot[i] * t1 + st->hn[i];
  }
  /* predictor */
  if(st->normal_coupling){
    dense_mult(op, N, op->Kn, st->V, sig);
    for(i = 0; i < N; i++)
      sig[i] = st->sigma0[i] + s->nsign * (st->Hn[i] + sig[i]);
    sigma_floor_solve(st, sig);
  } else
    for(i = 0; i < N; i++)
      sig[i] = st->sigma0[i];
  for(i = 0; i < N; i++)
    psi_s[i] = fd_rsf_psi_advance(f, i, st->psi[i], st->V[i], st->V[i], dt);
  fd_rsf_solve(f, s, op, st->H, sig, psi_s, st->V, Vs);
  /* corrector */
  rsf_correct(s, st, f, op, V0, dt, sig, psi_s, Vs);
  tp1 = fd_now();
  fd_prof[2] += tp1 - tp0;
  tp0 = tp1;
  memcpy(st->psi, psi_s, sizeof(double) * N);
  op_mult(op, N, st->V, Vs);
  for(i = 0; i < N; i++)
    st->tau[i] = st->H[i] + Vs[i];
  if(st->normal_coupling){
    dense_mult(op, N, op->Kn, st->V, sig);
    for(i = 0; i < N; i++)
      st->sigma[i] = st->sigma0[i] + s->nsign * (st->Hn[i] + sig[i]);
  } else
    for(i = 0; i < N; i++)
      st->sigma[i] = st->sigma0[i];
  sigma_apply_floor(st);
  tp1 = fd_now();
  fd_prof[5] += tp1 - tp0;
  tp0 = tp1;
  fd_sys_push_k(s, st->V, k);
  tp1 = fd_now();
  fd_prof[3] += tp1 - tp0;
  tp0 = tp1;
  for(i = 0; i < N; i++)
    st->delta[i] += st->V[i] * dt;
  st->t = t1;
  st->n++;
  st->k = k;
  free(Vs);
  free(sig);
  free(V0);
  return 0;
}
