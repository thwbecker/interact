/* Exact check of the FD marcher with rate-and-state friction: the linear response of steady sliding with full elastodynamics (Rice, Lapusta and Ranjith, 2001, JMPS 49, 1865-1898).
   A straight fault in a whole space slides uniformly at V0 from t = 0 on under the stress tau_ss(V0) + mu V0 / (2 cs); at t = 0 the state is perturbed by eps cos(k x). Prints time and the
   amplitude of (V - V0)/(V0 eps) on cos(k x) over the middle wavelength, the mean change of V and the part of other shape (grid noise), up to the arrival of waves from the fault's ends.
   The exact amplitude is in stab_exact.py. Uses fd_march.c, fd_tables.c as rsf_solve does; build and run: run_stab.py
   usage: stab mode(2|3) V0 lambda_over_lambda_cr dx cfl k_step nl(0|1) T [law 1|2] [a b]
          mode 2 in-plane, 3 antiplane; V0 m/s; wavelength in units of the quasi-static critical one; dx m; cfl = cs dt / dx; k_step substeps per step; nl 1 second order; T s;
          law 1 aging, 2 slip law (the same linear response) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd_opts.h"
#include "fd_march.h"
#include "fd_segments.h"

int main(int argc, char **argv)
{
  double mu, cs, cp, rho, nu, sig, L, a, b, V0, lam, lcr, dx, cfl, dt, T, x, k, eps, A, v, s, len;
  int mode, md, kst, nl, law, N, n, i, nw, i0, nsteps;
  int *gidx;
  char err[256];
  struct fd_segment seg;
  struct fd_seglist segs;
  struct fd_pair *pair;
  struct fd_sys *sy;
  struct fd_state *st;
  struct fd_rsf f;
  argc = fd_opts_args(argc, argv);
  if(argc < 9){
    fprintf(stderr, "usage: stab mode V0 lambda_over_lambda_cr dx cfl k_step nl T [law] [a b]\n");
    return 2;
  }
  mu = 3.0e10;
  cs = 3300.0;
  nu = 0.25;
  sig = 50e6;
  L = 0.008;
  eps = 1e-4;
  mode = atoi(argv[1]);
  V0 = atof(argv[2]);
  dx = atof(argv[4]);
  cfl = atof(argv[5]);
  kst = atoi(argv[6]);
  nl = atoi(argv[7]);
  T = atof(argv[8]);
  law = argc > 9 && atoi(argv[9]) == 2 ? FD_RSF_SLIP : FD_RSF_AGING;
  a = argc > 11 ? atof(argv[10]) : 0.010;
  b = argc > 11 ? atof(argv[11]) : 0.015;
  cp = cs*sqrt(3.0);
  rho = mu/cs/cs;
  lcr = M_PI*mu*L/((b - a)*sig)/((mode == 2) ? 1.0 - nu : 1.0);
  nw = (int)floor(atof(argv[3])*lcr/dx + 0.5);
  lam = nw*dx;
  k = 2.0*M_PI/lam;
  len = 2.0*(T*((mode == 2) ? cp : cs) + 0.5*lam) + 60.0*dx;
  N = (int)ceil(len/dx);
  if((N - nw) % 2)
    N++;
  i0 = (N - nw)/2;
  dt = cfl*dx/cs;
  nsteps = (int)floor(T/(dt*kst));
  memset(&seg, 0, sizeof(seg));
  seg.kind = FD_SEG_FAULT;
  seg.n = N;
  seg.dx = dx;
  seg.a = 0.5*dx;
  seg.s[0] = 1.0;
  seg.X0[0] = 0.5*dx;
  gidx = malloc(sizeof(int)*N);
  for(i = 0; i < N; i++)
    gidx[i] = i;
  segs.nseg = 1;
  segs.seg = &seg;
  segs.gidx = &gidx;
  md = (mode == 2) ? FD_MODE_INPLANE : FD_MODE_ANTIPLANE;
  fd_tables_set_halfplane(0);
  pair = fd_pair_build(&seg, &seg, md, dt, 1.0, cp, cs, rho, 1e-12, nsteps*kst + 2, 1, 0, err);
  if(!pair){
    fprintf(stderr, "table build failed: %s\n", err);
    return 1;
  }
  sy = fd_sys_create(&segs, &pair, 1, NULL, NULL, md, dt, cp, cs, rho, -1);
  if(!sy)
    return 1;
  st = fd_state_create(N);
  st->nl = nl;
  st->normal_coupling = 0;
  st->k = kst;
  memset(&f, 0, sizeof(f));
  f.state_law = law;
  f.N = N;
  f.v0 = 1e-6;
  f.f0 = 0.6;
  f.tol = 1e-13;
  f.max_iter = 200;
  f.a = malloc(sizeof(double)*N);
  f.b = malloc(sizeof(double)*N);
  f.dc = malloc(sizeof(double)*N);
  f.vmin_state = 1e-20;
  s = f.f0 + b*log(f.v0/V0);                     /* psi = f0 + b ln(v0 theta / L) at steady state */
  for(i = 0; i < N; i++){
    f.a[i] = a;
    f.b[i] = b;
    f.dc[i] = L;
    x = (i - i0 + 0.5)*dx;
    st->sigma0[i] = sig;
    st->psi[i] = s + b*eps*cos(k*x);
    st->tau0[i] = sig*a*asinh(V0/(2.0*f.v0)*exp(s/a)) + 0.5*mu/cs*V0;
    v = V0;                                      /* slip rate at t = 0: friction with radiation damping */
    for(n = 0; n < 60; n++)
      v -= (sig*a*asinh(v/(2.0*f.v0)*exp(st->psi[i]/a)) + 0.5*mu/cs*v - st->tau0[i])/(sig*a/v + 0.5*mu/cs);
    st->V[i] = v;
  }
  printf("# lambda %.10g cells %d N %d dt %g cp %.10g a %g b %g\n", lam, nw, N, dt, cp, a, b);
  for(n = 0; n <= nsteps; n++){
    if(n && fd_step_rsf(sy, st, &f, kst))
      return 1;
    A = 0.0;
    s = 0.0;
    for(i = i0; i < i0 + nw; i++){
      A += 2.0/nw*st->V[i]*cos(k*(i - i0 + 0.5)*dx);
      s += st->V[i]/nw;
    }
    v = 0.0;
    for(i = i0; i < i0 + nw; i++){
      x = st->V[i] - s - A*cos(k*(i - i0 + 0.5)*dx);
      v += x*x;
    }
    printf("%.9e %.9e %.4e %.4e\n", st->t, A/(V0*eps), s/V0 - 1.0, sqrt(v/nw)/(V0*eps));
  }
  return 0;
}
