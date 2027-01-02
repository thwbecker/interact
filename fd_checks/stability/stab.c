/* Linear response of steady sliding on a rate-and-state fault with elastodynamics (Rice, Lapusta and Ranjith, 2001, JMPS 49, 1865-1898), the C marcher against the exact solution:
   a straight fault of N elements in a whole space slides uniformly at V0 from t = 0 on, stress tau_ss(V0) + mu V0 / (2 cs); the state is perturbed by eps cos(k x) at t = 0. Writes the amplitude of
   (V - V0)/(V0 eps) on cos(k x), projected on the middle wavelength, until waves from the fault's ends arrive; stab_exact.py has the exact one.
   usage: stab mode(2|3) V0 lambda_over_lcr dx cfl k_step(>=1) nl(0|1) T_over_growth_max [a b] > file */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd_opts.h"
#include "fd_march.h"
#include "fd_segments.h"
int main(int argc, char **argv)
{
  double mu = 3.0e10, cs = 3300.0, cp, rho, nu = 0.25, sig = 50e6, L = 0.008, a = 0.010, b = 0.015, V0, lam, lcr, dx, cfl, dt, T, x, k, eps = 1e-4, A, vm, s, Lw;
  int mode, md, kst, nl, N, n, i, nw, i0, *gidx, nsteps; char err[256];
  struct fd_segment seg; struct fd_seglist segs; struct fd_pair *pair; struct fd_sys *sy; struct fd_state *st; struct fd_rsf f;
  argc = fd_opts_args(argc, argv);
  mode = atoi(argv[1]); V0 = atof(argv[2]); dx = atof(argv[4]); cfl = atof(argv[5]); kst = atoi(argv[6]); nl = atoi(argv[7]); T = atof(argv[8]);
  if(argc > 10){ a = atof(argv[9]); b = atof(argv[10]); }
  cp = cs*sqrt(3.0); rho = mu/cs/cs;
  lcr = M_PI*mu*L/((b - a)*sig)/((mode == 2) ? 1.0 - nu : 1.0);         /* quasi-static critical wavelength */
  lam = atof(argv[3])*lcr; nw = (int)floor(lam/dx + 0.5); lam = nw*dx; k = 2.0*M_PI/lam;
  Lw = 2.0*(T*((mode == 2) ? cp : cs) + 0.5*lam) + 60.0*dx;
  N = (int)ceil(Lw/dx); if((N - nw) % 2) N++;
  dt = cfl*dx/cs; nsteps = (int)floor(T/(dt*kst));
  memset(&seg, 0, sizeof(seg)); seg.kind = FD_SEG_FAULT; seg.n = N; seg.dx = dx; seg.a = 0.5*dx; seg.s[0] = 1.0; seg.s[1] = 0.0; seg.X0[0] = 0.5*dx; seg.X0[1] = 0.0;
  gidx = malloc(sizeof(int)*N); for(i = 0; i < N; i++) gidx[i] = i;
  segs.nseg = 1; segs.seg = &seg; segs.gidx = &gidx;
  md = (mode == 2) ? FD_MODE_INPLANE : FD_MODE_ANTIPLANE;
  fd_tables_set_halfplane(0);
  pair = fd_pair_build(&seg, &seg, md, dt, 1.0, cp, cs, rho, 1e-12, nsteps*kst + 2, 1, 0, err);
  if(!pair){ fprintf(stderr, "%s\n", err); return 1; }
  sy = fd_sys_create(&segs, &pair, 1, NULL, NULL, md, dt, cp, cs, rho, -1);
  if(!sy) return 1;
  st = fd_state_create(N); st->nl = nl; st->normal_coupling = 0; st->k = kst;
  memset(&f, 0, sizeof(f)); f.N = N; f.v0 = 1e-6; f.f0 = 0.6; f.tol = 1e-13; f.max_iter = 200;
  f.a = malloc(sizeof(double)*N); f.b = malloc(sizeof(double)*N); f.dc = malloc(sizeof(double)*N);
  i0 = (N - nw)/2;
  for(i = 0; i < N; i++){
    f.a[i] = a; f.b[i] = b; f.dc[i] = L; x = (i - i0 + 0.5)*dx;
    s = f.f0 + b*log(f.v0/V0) ;                                       /* psi = f0 + b ln(v0 theta / L) */
    st->sigma0[i] = sig; st->psi[i] = s + b*eps*cos(k*x);             /* first order in eps */
    st->V[i] = V0; st->tau0[i] = sig*a*asinh(V0/(2.0*f.v0)*exp(s/a)) + 0.5*mu/cs*V0;
  }
  /* slip rate at t = 0: friction with the perturbed state and radiation damping */
  for(i = 0; i < N; i++){ vm = V0; for(n = 0; n < 60; n++){ s = sig*a*asinh(vm/(2.0*f.v0)*exp(st->psi[i]/a)) + 0.5*mu/cs*vm - st->tau0[i]; vm -= s/(sig*a/vm + 0.5*mu/cs); } st->V[i] = vm; }
  printf("# mode %d V0 %g lambda %g (lcr_qs %g, %d cells) dx %g cfl %g kstep %d nl %d N %d dt %g mu %g cs %g cp %g sig %g a %g b %g L %g\n", mode, V0, lam, lcr, nw, dx, cfl, kst, nl, N, dt, mu, cs, cp, sig, a, b, L);
  for(n = 0; n <= nsteps; n++){
    if(n && fd_step_rsf(sy, st, &f, kst)) return 1;
    A = 0.0; for(i = i0; i < i0 + nw; i++) A += st->V[i]*cos(k*(i - i0 + 0.5)*dx);
    s = 0.0; for(i = i0; i < i0 + nw; i++) s += st->V[i]; s /= nw;
    vm = 0.0; for(i = i0; i < i0 + nw; i++){ x = st->V[i] - s - 2.0*A/nw*cos(k*(i - i0 + 0.5)*dx); vm += x*x; }
    printf("%.9e %.9e %.4e %.4e\n", st->t, 2.0*A/nw/(V0*eps), s/V0 - 1.0, sqrt(vm/nw)/(V0*eps));
  }
  return 0;
}
