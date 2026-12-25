/* Exact check of the reflected half-plane response of the Cagniard-de Hoop tables (fd_hpcdh.c), any pair of elements: the Laplace transform of the time-domain
   series against the wavenumber integral at one real s on the contour q = i y, far from saddle and branch points; shear and normal stress on the receiver.
   Finds a missing arrival (2026-12-23: the S-P-S head wave beyond the critical angle, X/H > 0.71, up to 380 percent of the stress for a splay and a deep element).
   usage: test_fd_hplap            built-in pairs: before and beyond the critical angle, parallel and not; fails above 1e-3
          test_fd_hplap stdin      pairs from fully_dynamic/benchmarks/hp_laplace_pairs.py (receiver, source, their faults, x z of both, source tangent and half length,
                                   receiver tangent), prints the error of each, 5 to 10 s per pair
          -fd_hpcdh_nohead 1       without the head wave (must fail) */
#include <stdio.h>
#include <string.h>
#include "../../rsf_solve/fd_hpcdh.c"

#define NY 20000                 /* points of the exact integral, more for grazing incidence */
#define NT 10000                 /* time steps per S travel time */

struct hplap_pair {
  double xr, zr, xs, zs, tx, tz, a, rx, rz;
};

static void hplap_project(const double *q, double rx, double rz, double *o)
{
  o[0] = (q[2] - q[0])*rx*rz + q[1]*(rx*rx - rz*rz);
  o[1] = q[0]*rz*rz - 2.0*q[1]*rx*rz + q[2]*rx*rx;
}

/* relative error of (shear, normal) for one pair, *inc the angle of incidence in degrees */
static double hplap_error(const struct cdh_med *m, const struct hplap_pair *p, double *inc)
{
  struct cdh_geo e;
  struct cdh_ws w;
  double ex[3] = {0.0, 0.0, 0.0}, lt[3] = {0.0, 0.0, 0.0}, r[3], se[2], sl[2];
  double ts, s, ta, wt, X, zs, y0, u, y, dy, t, dt, g;
  double complex sg[3], q, E;
  int i, j, n, a, b, ny;
  e.xr = p->xr; e.zr = p->zr; e.xs = p->xs; e.zs = p->zs;
  e.tx = p->tx; e.tz = p->tz; e.a = p->a;
  ts = hypot(e.xr - e.xs, e.zr + e.zs)/m->beta;
  s = 6.0/ts;
  y0 = 2.0/m->beta;
  X = fabs(e.xr - e.xs)/(e.zr + e.zs);
  ny = (X > 5.0) ? (int)(NY*X/5.0) : NY;
  for(j = 0; j < CDH_NQ; j++){
    ta = e.a*cdh_gx[j];
    wt = e.a*cdh_gw[j];
    X = e.xr - (e.xs + ta*e.tx);
    zs = e.zs + ta*e.tz;
    for(n = 0; n < ny; n++){
      u = 0.5*M_PI*(n + 0.5)/ny;
      y = y0*tan(u);
      dy = y0/(cos(u)*cos(u))*0.5*M_PI/ny;
      q = I*y;
      for(a = 0; a < 2; a++)
        for(b = 0; b < 2; b++){
          E = cexp(-s*cdh_tau(q, X, zs, a ? m->beta : m->alpha, e.zr, b ? m->beta : m->alpha));
          cdh_ray(m, q, a, b, e.tx, e.tz, sg);
          for(i = 0; i < 3; i++)
            ex[i] += wt*dy*cimag(sg[i]*E*I)/M_PI;
        }
    }
  }
  cdh_ws_init(m, &e, &w);
  dt = ts/NT;
  for(n = 1; n < 7*NT; n++){
    t = (n - 0.5)*dt;
    cdh_seg_total(m, &e, &w, t, r);
    g = exp(-s*t)*dt;
    for(i = 0; i < 3; i++)
      lt[i] += g*r[i];
  }
  hplap_project(ex, p->rx, p->rz, se);
  hplap_project(lt, p->rx, p->rz, sl);
  *inc = 180.0/M_PI*atan(fabs(e.xr - e.xs)/(e.zr + e.zs));
  return hypot(sl[0] - se[0], sl[1] - se[1])/hypot(se[0], se[1]);
}

int main(int argc, char **argv)
{
  /* distances and depths of element pairs of the Cascadia sections and of planar thrusts */
  static const double c[][7] = {
    /* xr, zr, xs, zs, dip of the source, half length, dip of the receiver (km, degrees) */
    {0.0, 0.6, 0.5, 0.9, 15.0, 0.125, 15.0},
    {0.0, 0.3, 2.0, 0.5, 15.0, 0.125, 15.0},
    {0.0, 0.5, -3.0, 0.8, 30.0, 0.125, 30.0},
    {0.0, 0.93, 60.0, 7.14, 9.0, 0.25, 55.0},
    {150.0, 35.5, 0.0, 3.5, -40.0, 0.25, 15.0},
    {0.0, 2.6, 3.35, 2.6, -41.0, 0.25, -43.0}
  };
  struct cdh_med m;
  struct hplap_pair p;
  double err, inc, worst;
  int k, use_stdin, ir, is, gr, gs;
  argc = fd_opts_args(argc, argv);
  use_stdin = (argc > 1 && !strcmp(argv[1], "stdin"));
  m.alpha = 6000.0;
  m.beta = 3464.0;
  m.rho = 2670.0;
  m.mu = m.rho*m.beta*m.beta;
  m.lam = m.rho*(m.alpha*m.alpha - 2.0*m.beta*m.beta);
  worst = 0.0;
  if(use_stdin){
    while(scanf("%d %d %d %d %lf %lf %lf %lf %lf %lf %lf %lf %lf", &ir, &is, &gr, &gs, &p.xr, &p.zr, &p.xs, &p.zs, &p.tx, &p.tz, &p.a, &p.rx, &p.rz) == 13){
      err = hplap_error(&m, &p, &inc);
      printf("%d %d %d %d %.3f %.3f %.1f %.2e\n", ir, is, gr, gs, p.zr/1e3, p.zs/1e3, inc, err);
      fflush(stdout);
      if(!(err <= worst))
        worst = err;
    }
  }else{
    for(k = 0; k < (int)(sizeof(c)/sizeof(c[0])); k++){
      p.xr = 1e3*c[k][0]; p.zr = 1e3*c[k][1]; p.xs = 1e3*c[k][2]; p.zs = 1e3*c[k][3];
      p.tx = cos(c[k][4]*M_PI/180.0); p.tz = sin(c[k][4]*M_PI/180.0); p.a = 1e3*c[k][5];
      p.rx = cos(c[k][6]*M_PI/180.0); p.rz = sin(c[k][6]*M_PI/180.0);
      err = hplap_error(&m, &p, &inc);
      printf("pair %d, incidence %.1f degrees: relative error %.2e\n", k + 1, inc, err);
      if(!(err <= worst))
        worst = err;
    }
  }
  printf("test_fd_hplap: %s (largest error of the reflected stress against the exact Laplace integral %.2e)\n", worst < 1e-3 ? "PASS" : "FAIL", worst);
  return !(worst < 1e-3);
}
