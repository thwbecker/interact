/*
  Thomas, Lapusta, Noda and Avouac (2014, JGR 119, 1986-2004), standard rate and state case, with THEIR method: spectral boundary
  integral, antiplane, periodic, waves always on (or never: QD), as described by Lapusta, Rice, Ben-Zion and Zheng (2000, JGR 105,
  23765-23789), sections 2 to 6. An independent reference for run_thomas2014.sh; it shares no code with rsf_solve.

  - velocity form, eqs. (4) to (6) of Thomas et al.: F_n = -mu|k|/2 D_n + mu|k|/2 int_0^Tw W(|k| cs t') dD_n/dt(t - t') dt'
  - windows by mode, K(n) = |k_n| cs Tw(n): qw > 0: from K(1) = 2 pi etaw linearly to qw K(1) at the highest mode (Lapusta et al., 2000);
    qw < 0: Tw = etaw 480 km/cs, but K at most rc = -qw (Lapusta and Liu, 2009, eq. 7; they find rc of at least 100 necessary)
  - time step max(dtmin, min(xi L/V)), whole multiples of dtmin = gam dx/cs, at most 0.2 yr; xi from their stability condition
  - two-stage update; the state with constant slip rate is integrated exactly (Lapusta and Liu, 2009, appendix B)
  - period 480 km, friction on 0 to 240 km, slip rate Vpl on the rest (Kaneko et al., 2010, supplement S2.1)

  - in-plane (mode II) instead of antiplane with a last argument cp > 0: kernel C(T) = J1(T)/T + 4 T [w(T cp/cs) - w(T)] - 4 (cs/cp) J0(T cp/cs) + 3 J0(T),
    w(x) = 1 - int_0^x J1(y)/y dy (Geubelle and Rice, 1995), static stiffness mu |k| (1 - cs^2/cp^2); its Laplace transform was checked against the elastodynamic
    response of a slipping plane to 4e-7 (2026-12-23). The windows are tapered over their second half and need rc >= 400
    with gam <= 0.25: a freely slipping plane has nearly undamped Rayleigh-type modes, and with rc = 100 they grow (mode analysis: 0.007 to 0.02 per unit k cs t; a run
    reached 134 m/s), with rc = 400 and the taper they decay. Constant normal stress, which is exact for a planar fault in the whole plane

  usage: sbi_thomas2014 out N mu cs etaw qw gam abmid theta0 tend_yr [cp]
     N     cells in 480 km (theirs 16384: 29.3 m);  etaw 0: QD;  gam: theirs 0.5
  output: out.hist: t[yr] log10(max V) mean shear stress 40 to 200 km [MPa], x of max V [km]
          out.ev:   one block per event (max V above 1 mm/s; arrest below 0.1 mm/s): onset, end, peak V, start; then the slip profile
  build: gcc -O3 -march=native -ffast-math -fopenmp -o bin/sbi_thomas2014 fully_dynamic/benchmarks/sbi_thomas2014.c -lfftw3 -lm
*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <fftw3.h>
#define YR 3.15576e7
#ifndef PER
#define PER 480e3                      /* period; -DPER=960e3 at build time and twice N: the effect of the neighbours */
#endif
#define FRIC 240e3

/* W(p) = int_p^inf J1(x)/x dx, tabulated */
static double *wtab, wdp = 1e-3, wstat = 1.0;   /* wstat = W(0), the static limit: 1 antiplane, 2 (1 - cs^2/cp^2) in-plane */
static int nwt;
static double wker(double p)
{
  double q; int i;
  q = p/wdp; i = (int)q;
  if(i >= nwt - 1) return 0.0;
  return wtab[i] + (q - i)*(wtab[i+1] - wtab[i]);
}

/* int_0^x J1(y)/y dy on a grid of spacing wdp, then the in-plane kernel C(T) from it */
static double *jtab;
static double j1x(double x){ return (x > 0) ? j1(x)/x : 0.5; }
static double jint(double x)
{
  double q; int i;
  q = x/wdp; i = (int)q;
  return jtab[i] + (q - i)*(jtab[i+1] - jtab[i]);
}
static double cker2(double T, double r)
{
  return j1x(T) + 4*T*(jint(T) - jint(T/r)) - 4*r*j0(T/r) + 3*j0(T);
}

int main(int argc, char **argv)
{
  int N, nf, nk, i, j, n, m, mm, *Nw, *pos, inev, stage;
  long step, nout, nbad = 0;
  double cp, rcp, mu, cs, etaw, qw, gam, abmid, th0, tend, dx, dtmin, dt, t, vpl, sig, L, f0, v0, a, eta, x, kcell, X, fac;
  double *b, *tau0, *V, *V1, *Vav, *th, *th1, *d, *tau, *xi, *f, *k, *slip0, s, re, im, r1, r2, c1, c2;
  double vmax, tav, g, gp, T, e, q, dtev, peak, ton, xon, lastout, vout, xmax, p, pmax, h, K1, K2;
  double **w, **cw, **Hr, **Hi;
  fftw_complex *Vk, *Vk1, *Dk, *Fk, *Ck;
  fftw_plan pv, pv1, pf;
  FILE *fh, *fe; char nm[500];

  if(argc != 11 && argc != 12){ fprintf(stderr, "usage: %s out N mu cs etaw qw gam abmid theta0 tend_yr [cp]\n", argv[0]); return 1; }
  N = atoi(argv[2]); mu = atof(argv[3]); cs = atof(argv[4]); etaw = atof(argv[5]); qw = atof(argv[6]); gam = atof(argv[7]);
  abmid = atof(argv[8]); th0 = atof(argv[9]); tend = atof(argv[10])*YR; cp = (argc > 11) ? atof(argv[11]) : 0; rcp = (cp > 0) ? cs/cp : 0;
  if(cp > 0) wstat = 2*(1 - rcp*rcp);
  vpl = 0.05/YR; sig = 50e6; L = 0.008; f0 = 0.6; v0 = 1e-6; a = 0.01; eta = mu/(2*cs);
  dx = PER/N; dtmin = gam*dx/cs; nk = N/2 + 1;
  nf = (int)floor(FRIC/dx + 0.5);
#define DV(n) (double *)fftw_malloc(sizeof(double)*(n))
  b = DV(N); tau0 = DV(N); V = DV(N); V1 = DV(N); Vav = DV(N); th = DV(N); th1 = DV(N); d = DV(N); tau = DV(N); xi = DV(N); f = DV(N);
  k = DV(nk); slip0 = DV(N);
  Vk = fftw_malloc(sizeof(fftw_complex)*nk); Vk1 = fftw_malloc(sizeof(fftw_complex)*nk); Dk = fftw_malloc(sizeof(fftw_complex)*nk);
  Fk = fftw_malloc(sizeof(fftw_complex)*nk); Ck = fftw_malloc(sizeof(fftw_complex)*nk);
  pv = fftw_plan_dft_r2c_1d(N, V, Vk, FFTW_MEASURE); pv1 = fftw_plan_dft_r2c_1d(N, V1, Vk1, FFTW_MEASURE); pf = fftw_plan_dft_c2r_1d(N, Fk, f, FFTW_MEASURE);
  memset(d, 0, sizeof(double)*N); memset(Dk, 0, sizeof(fftw_complex)*nk);
  for(i=0;i<nk;i++) k[i] = 2*M_PI*i/PER;
  /* friction, initial state */
  kcell = M_PI/4*mu*wstat/dx;
  for(i=0;i<N;i++){
    x = (i + 0.5)*dx; V[i] = V1[i] = Vav[i] = vpl; th[i] = th1[i] = th0; tau0[i] = 0; b[i] = a; tau[i] = 0;
    if(i >= nf) continue;
    if(x < 40e3 || x > 200e3){ b[i] = a - 0.020; tau0[i] = 26.1e6; }
    else if(x >= 112.5e3 && x <= 127.5e3){ b[i] = a - abmid; tau0[i] = 28.2e6; }
    else { b[i] = 0.015; tau0[i] = (x < 112.5e3) ? 28.5e6 : 28.8e6; }
    V[i] = 2*v0*sinh(tau0[i]/(a*sig))*exp(-(f0 + b[i]*log(v0*th0/L))/a); tau[i] = tau0[i];
    q = kcell*L/(a*sig); e = (b[i] - a)/a; X = 0.25*(q - e)*(q - e) - q;
    xi[i] = (X > 0) ? 1.0/(q - e) : 1.0 - e/q;
    if(xi[i] > 0.5) xi[i] = 0.5;
  }
  /* kernel windows */
  Nw = calloc(nk, sizeof(int)); pos = calloc(nk, sizeof(int)); w = calloc(nk, sizeof(double *)); cw = calloc(nk, sizeof(double *));
  Hr = calloc(nk, sizeof(double *)); Hi = calloc(nk, sizeof(double *));
  if(etaw > 0){
    pmax = (qw > 0) ? 2*M_PI*etaw*(qw > 1 ? qw : 1) + 1 : -qw + 1; nwt = (int)(pmax/wdp) + 2; wtab = DV(nwt); wtab[0] = 1.0;
    for(i=1;i<nwt;i++){                                    /* Simpson on J1(x)/x */
      h = wdp; p = (i - 1)*h;
      c1 = (p > 0) ? j1(p)/p : 0.5; c2 = j1(p + h/2)/(p + h/2); wtab[i] = wtab[i-1] - h/6*(c1 + 4*c2 + j1(p + h)/(p + h));
    }
    if(cp > 0){                                            /* in-plane: W(p) = wstat - int_0^p C */
      m = (int)(pmax/rcp/wdp) + 4; jtab = DV(m); jtab[0] = 0;
      for(i=1;i<m;i++){ p = (i - 1)*wdp; jtab[i] = jtab[i-1] + wdp/6*(j1x(p) + 4*j1x(p + wdp/2) + j1x(p + wdp)); }
      wtab[0] = wstat;
      for(i=1;i<nwt;i++){ p = (i - 1)*wdp; wtab[i] = wtab[i-1] - wdp/6*(cker2(p, rcp) + 4*cker2(p + wdp/2, rcp) + cker2(p + wdp, rcp)); }
      fprintf(stderr, "in-plane, cp %g: W at the end of the longest window %.2e of W(0) %.4f\n", cp, wtab[nwt-1], wstat);
    }
    K1 = 2*M_PI*etaw; K2 = qw*K1; n = 0;
    for(i=1;i<nk;i++){
      p = (qw > 0) ? K1 + (K2 - K1)*(i - 1)/(double)(nk - 2) : fmin(K1*i, -qw);
      Nw[i] = (int)ceil(p/(k[i]*cs*dtmin)); if(Nw[i] < 1) Nw[i] = 1;
      w[i] = DV(Nw[i]); cw[i] = DV(Nw[i] + 1); Hr[i] = DV(2*Nw[i]); Hi[i] = DV(2*Nw[i]); cw[i][0] = 0;
      for(j=0;j<Nw[i];j++){
        w[i][j] = wker(k[i]*cs*(j + 0.5)*dtmin)*dtmin;
        if(cp > 0 && j > Nw[i]/2){ c1 = cos(M_PI/2*(2.0*(j + 0.5)/Nw[i] - 1)); w[i][j] *= c1*c1; }   /* in-plane: taper, see above */
        cw[i][j+1] = cw[i][j] + w[i][j]; }
      memset(Hr[i], 0, sizeof(double)*2*Nw[i]); memset(Hi[i], 0, sizeof(double)*2*Nw[i]); n += Nw[i];
    }
    fprintf(stderr, "window of mode 1 %.1f s, of the highest %.3f s, %d lags in all\n", Nw[1]*dtmin, Nw[nk-1]*dtmin, n);
  }
  fprintf(stderr, "N %d dx %.3f m dtmin %.5f s mu %g cs %g xi weakening %.4f %s\n", N, dx, dtmin, mu, cs, xi[(int)(60e3/dx)], etaw > 0 ? "FD" : "QD");
  sprintf(nm, "%s.hist", argv[1]); fh = fopen(nm, "w"); sprintf(nm, "%s.ev", argv[1]); fe = fopen(nm, "w");
  t = 0; step = nout = 0; inev = 0; peak = ton = xon = 0; lastout = -1e30; vout = 1e-30;
  while(t < tend){
    /* time step */
    dtev = 0.2*YR; vmax = 0; xmax = 0;
    for(i=0;i<nf;i++){ q = xi[i]*L/V[i]; if(q < dtev) dtev = q; if(V[i] > vmax){ vmax = V[i]; xmax = (i + 0.5)*dx; } }
    /* output and events */
    if(!inev && vmax >= 1e-3){ inev = 1; ton = t; xon = xmax/1e3; peak = 0; memcpy(slip0, d, sizeof(double)*N); }
    if(inev && vmax > peak) peak = vmax;
    if(inev && vmax < 1e-4){
      inev = 0; fprintf(fe, "# %.8f %.8f %.3f %.2f\n", ton/YR, t/YR, peak, xon);
      for(i=(int)(1000.0/dx/2);i<nf;i+=(int)(1000.0/dx)) fprintf(fe, "%.2f %.4f\n", (i + 0.5)*dx/1e3, d[i] - slip0[i]);
      fprintf(fe, "\n"); fflush(fe);
    }
    if(t - lastout > 0.5*YR || fabs(log10(vmax/vout)) > 0.1){
      tav = 0; n = 0; for(i=0;i<nf;i++){ x = (i + 0.5)*dx; if(x > 40e3 && x < 200e3){ tav += tau[i]; n++; } }
      fprintf(fh, "%.9f %.3f %.5f %.2f\n", t/YR, log10(vmax), tav/n/1e6, xmax/1e3); lastout = t; vout = vmax; if(++nout%50 == 0) fflush(fh);
    }
    mm = 1; if(dtev > dtmin) mm = (dtev/dtmin < 2e9) ? (int)(dtev/dtmin) : 2000000000;
    dt = mm*dtmin;
    /* known part of the convolution: lags beyond this step */
    fftw_execute(pv);
#pragma omp parallel for private(j,m,re,im) schedule(dynamic,64)
    for(i=1;i<nk;i++){
      if(etaw <= 0) continue;
      re = im = 0; m = Nw[i] - mm;
      if(m > 0){ double *wp = w[i] + mm, *hr = Hr[i] + pos[i], *hi = Hi[i] + pos[i]; for(j=0;j<m;j++){ re += wp[j]*hr[j]; im += wp[j]*hi[j]; } }
      Ck[i][0] = re; Ck[i][1] = im;
    }
    for(stage=0;stage<2;stage++){
      double *vu = stage ? Vav : V; fftw_complex *vk = Vk;
      if(stage){ for(i=0;i<nf;i++) Vav[i] = 0.5*(V[i] + V1[i]); fftw_execute(pv1); for(i=0;i<nk;i++){ Vk[i][0] = 0.5*(Vk[i][0] + Vk1[i][0]); Vk[i][1] = 0.5*(Vk[i][1] + Vk1[i][1]); } }
      for(i=0;i<nf;i++){ q = vu[i]*dt/L; e = L/vu[i]; th1[i] = (q < 1e-6) ? th[i] + dt*(1 - th[i]/e) : e + (th[i] - e)*exp(-q); }
      Fk[0][0] = Fk[0][1] = 0;
      for(i=1;i<nk;i++){
        g = etaw > 0 ? cw[i][mm < Nw[i] ? mm : Nw[i]] : 0; fac = mu*k[i]/2/N;
        r1 = etaw > 0 ? Ck[i][0] : 0; r2 = etaw > 0 ? Ck[i][1] : 0;
        Fk[i][0] = fac*(-wstat*(Dk[i][0] + dt*vk[i][0]) + g*vk[i][0] + r1); Fk[i][1] = fac*(-wstat*(Dk[i][1] + dt*vk[i][1]) + g*vk[i][1] + r2);
      }
      fftw_execute(pf);
      for(i=0;i<nf;i++){
        T = tau0[i] + f[i]; c1 = 2*v0*exp(-(f0 + b[i]*log(v0*th1[i]/L))/a); 
        q = T/eta/c1; s = (q > 1e-6) ? a*sig*log(q + sqrt(q*q + 1)) : T;       /* upper bound of the root: V <= T/eta */
        if(s > T) s = T;
        for(j=0;j<100;j++){                                /* g(s) = s + eta V(s) - T, increasing and convex for s > 0: Newton from above */
          e = exp(s/(a*sig)); q = c1*0.5*(e - 1/e); gp = 1 + eta*c1*0.5*(e + 1/e)/(a*sig); g = s + eta*q - T; s -= g/gp;
          if(fabs(g/gp) < 1e-3) break;
        }
        if(j == 100) nbad++;
        tau[i] = s; e = exp(s/(a*sig)); V1[i] = c1*0.5*(e - 1/e); if(V1[i] < 1e-30) V1[i] = 1e-30;
      }
    }
    /* accept: slip, state, history (Vk now holds the mean rate of the step) */
    for(i=0;i<nf;i++){ d[i] += dt*Vav[i]; th[i] = th1[i]; V[i] = V1[i]; }
    for(i=0;i<nk;i++){ Dk[i][0] += dt*Vk[i][0]; Dk[i][1] += dt*Vk[i][1]; }
#pragma omp parallel for private(j,m) schedule(static)
    for(i=1;i<nk;i++){
      if(etaw <= 0) continue;
      m = mm < Nw[i] ? mm : Nw[i];
      for(j=0;j<m;j++){ pos[i] = (pos[i] == 0) ? Nw[i] - 1 : pos[i] - 1; Hr[i][pos[i]] = Hr[i][pos[i] + Nw[i]] = Vk[i][0]; Hi[i][pos[i]] = Hi[i][pos[i] + Nw[i]] = Vk[i][1]; }
    }
    t += dt; step++;
  }
  fprintf(stderr, "done: %ld steps, %ld friction solutions not converged\n", step, nbad);
  fclose(fh); fclose(fe);
  return 0;
}
