/*
  fd_dynamic: standalone single-rupture driver for the fully dynamic
  marcher (slip-weakening friction), for the benchmarks that the
  rate-and-state framework of rsf_solve cannot express.

  usage: fd_dynamic tpv205 [dx] [tend] [ref_file]
         fd_dynamic hd W_m [dx] [tend] [ref_file]
    TPV205-2D (SCEC; 2-D slice of TPV5): 30 km fault, dx (default 50 m),
    mu_s 0.677, mu_d 0.525, d0 0.4 m, sigma 120 MPa, tau0 70 MPa with the
    81.6 MPa nucleation patch (|x| < 1.5 km), 78 MPa (-9 < x < -6 km) and
    62 MPa (6 < x < 9 km) patches; stations at -4.5, -7.5 and +12 km.
    Writes st-045.dat, st-075.dat, st120.dat (t, slip, slip rate, shear
    stress) and tpv205_final_slip.dat. With ref_file (prototype dump:
    lines "station t slip V tau"), prints the maximum differences and
    PASS/FAIL at 1e-8 relative.
  hd: Harris and Day (1993) case D (mu_s 0.75, mu_d 0.51, d0 0.1 m, tau0 20
    MPa, sigma0 33.3 MPa), two 28 km segments with 5 km overlap, step W (m;
    prototype right-lateral convention, +W compressional), forced nucleation
    over 2.5 km at 0.5 c_s, normal-stress coupling (prototype sign
    convention, nsign = -1). Writes hd_trace.dat (t, slip, slip rate and
    normal stress at four points); with ref_file (fully_dynamic/proto/dump_hd.py)
    compares every step at 1e-8 relative. This exercises the cross-segment
    tables and the normal coupling at roundoff level.
  fsrup sense halfplane [Lf] [hf] [top] [T] [dip]: one in-plane fault in a half
    plane (halfplane 1) or whole plane (0), sense -1 thrust / 1 normal, length
    Lf (3 km), elements hf (200 m), top at depth top (400 m), T s (3), dip
    (30 degrees); slip weakening as tpv205 with a 81.6 MPa nucleation zone over
    the deepest 1.2 km. Prints |slip| at the top, middle and bottom. Options:
    -fd_fsrup_tol <f> window tolerance (1e-12: every lag), -fd_fsrup_first
    first-order marching, -fd_fsrup_nonormal no normal-stress coupling,
    -fd_fsrup_out <prefix> station series and final slip profile for
    fully_dynamic/benchmarks/sem2dpack_rupture/cmp_fsrup.py, -fd_fsrup_second <m>
    a second parallel fault that far into the hanging wall, -fd_fsrup_nuc <m>
    length of the nucleation zone (1200; it starts only just above strength,
    use 2000 or more where faults interact); any -fd_* setting
    of fd_opts (e.g. -fd_tail 0, -fd_hp_method dwn).
*/
static int run_hd(int argc, char **argv);
static int run_fsrup(int argc, char **argv);
static int run_branch(int argc, char **argv);
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd_opts.h"
#include "fd_march.h"
#include <time.h>

extern double fd_prof[8];   /* fd_march.c: wall seconds of the marcher parts */

/* wall clock in s (fsrup timings) */
static double fsrup_now(void)
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

int main(int argc, char **argv)
{
  double AL = 6000.0, BE = 3464.0, RHO = 2670.0, dx = 50.0, tend = 12.0, L = 30e3, dt;
  int n, i, k, nsteps, nst = 3, ist[3], j;
  const char *stname[3] = {"st-045", "st-075", "st120"};
  double stx[3] = {-4.5e3, -7.5e3, 12.0e3};
  struct fd_segment seg;
  struct fd_seglist segs;
  struct fd_pair *pair;
  struct fd_sys *s;
  struct fd_state *st;
  struct fd_slipweak fr;
  char err[256];
  FILE *fo[3];
  int *gidx;
  const char *reffile = NULL;
  int e;
  double x;
  double best;
  double x_2;
  char fn[64];
  double vmax;
  int nr;
  FILE *ff;
  FILE *fr_;
  char name[32];
  double t;
  double d;
  double v;
  double tau;
  double md;
  double mv;
  double mt;
  double sd;
  double sv;
  double stau;
  int cnt;
  int fail;
  double **rec;
  int *nrec;
  FILE *fi;
  char fn_2[64];
  argc = fd_opts_args(argc, argv);                 /* -fd_* settings (fd_opts.h) */
  if(argc >= 2 && !strcmp(argv[1], "hd"))
    return run_hd(argc, argv);
  if(argc >= 2 && !strcmp(argv[1], "fsrup"))
    return run_fsrup(argc, argv);
  if(argc >= 3 && !strcmp(argv[1], "branch"))
    return run_branch(argc, argv);
  if(argc < 2 || strcmp(argv[1], "tpv205")){
    fprintf(stderr, "usage: %s tpv205 [dx] [tend] [ref_file] | hd W_m [dx] [tend] [ref_file] | fsrup sense halfplane [Lf] [hf] [top] [T] [dip]\n", argv[0]);
    return 2;
  }
  if(argc > 2)
    dx = atof(argv[2]);
  if(argc > 3)
    tend = atof(argv[3]);
  if(argc > 4)
    reffile = argv[4];
  n = (int)(L / dx);
  dt = 0.5 * dx / BE;
  nsteps = (int)floor(tend / dt + 0.5);
  seg.n = n;
  seg.kind = FD_SEG_FAULT;
  seg.pc = NULL;
  seg.pt = NULL;
  seg.pa = NULL;
  seg.dx = dx;
  seg.a = dx / 2;
  seg.s[0] = 1.0;
  seg.s[1] = 0.0;
  seg.X0[0] = -L / 2 + dx / 2;
  seg.X0[1] = 0.0;
  fail = 0;
  gidx = malloc(sizeof(int) * n);
  for(i = 0; i < n; i++)
    gidx[i] = i;
  segs.nseg = 1;
  segs.seg = &seg;
  segs.gidx = &gidx;
  pair = fd_pair_build(&seg, &seg, FD_MODE_INPLANE, dt, 1.0, AL, BE, RHO, 1e-2, nsteps + 2, 1, 0, err);
  if(!pair){
    fprintf(stderr, "table build failed: %s\n", err);
    return 1;
  }
  s = fd_sys_create(&segs, &pair, 1, NULL, NULL, FD_MODE_INPLANE, dt, AL, BE, RHO, -1);
  if(fd_arg("-fd_conv_b") && fd_arg("-fd_conv_b")[0]){
    e = fd_sys_set_conv(s, atoi(fd_arg("-fd_conv_b")), 1);
    fprintf(stderr, "partitioned convolution: %s, B %d, D %d\n", e ? "failed" : (s->conv ? "on" : "not needed"), s->B, s->D);
  }
  st = fd_state_create(n);
  st->normal_coupling = 0;
  st->nl = (fd_arg("-fd_nl") && fd_arg("-fd_nl")[0]) ? 1 : 0;       /* second-order marching */
  fr.N = n;
  fr.dugdale = 0;
  fr.d0 = 0.40;
  fr.force_time = NULL;
  fr.force_t0 = 0.0;
  fr.locked = NULL;
  fr.coh = NULL;
  fr.mu_s = malloc(sizeof(double) * n);
  fr.mu_d = malloc(sizeof(double) * n);
  for(i = 0; i < n; i++){
    x = seg.X0[0] + i * dx;
    fr.mu_s[i] = 0.677;
    fr.mu_d[i] = 0.525;
    st->sigma0[i] = 120e6;
    st->tau0[i] = 70e6;
    if(fabs(x) < 1.5e3)
      st->tau0[i] = 81.6e6;
    if(x > -9e3 && x < -6e3)
      st->tau0[i] = 78e6;
    if(x > 6e3 && x < 9e3)
      st->tau0[i] = 62e6;
  }
  for(k = 0; k < nst; k++){
    best = 1e30;
    ist[k] = 0;
    for(i = 0; i < n; i++){
      x_2 = seg.X0[0] + i * dx;
      if(fabs(x_2 - stx[k]) < best){
        best = fabs(x_2 - stx[k]);
        ist[k] = i;
      }
    }
    fo[k] = fopen(stname[k], "w");
    if(!fo[k]) {
      sprintf(fn, "%s.dat", stname[k]);
      fo[k] = fopen(fn, "w");
    }
  }
  fprintf(stderr, "fd_dynamic tpv205: dx %g n %d dt %.3f ms steps %d window %d (%.1f s) M %d\n", dx, n, dt * 1e3, nsteps, pair->L, pair->L * dt, pair->M);
  for(k = 0; k < nsteps; k++){
    fd_step_slipweak(s, st, &fr, 1);
    for(j = 0; j < nst; j++)
      fprintf(fo[j], "%.10e %.10e %.10e %.10e\n", st->t, st->delta[ist[j]], st->V[ist[j]], st->tau[ist[j]]);
    if(k % 400 == 0){
      vmax = 0;
      nr = 0;
      for(i = 0; i < n; i++){
        if(st->V[i] > vmax)
          vmax = st->V[i];
        if(st->delta[i] > 0.01)
          nr++;
      }
      fprintf(stderr, "  t=%5.2f s  max V=%.3f m/s  ruptured %.1f km\n", st->t, vmax, nr * dx / 1e3);
    }
  }
  for(j = 0; j < nst; j++)
    fclose(fo[j]);
  {
    ff = fopen("tpv205_final_slip.dat", "w");
    for(i = 0; i < n; i++)
      fprintf(ff, "%.6e %.10e\n", seg.X0[0] + i * dx, st->delta[i]);
    fclose(ff);
  }
  if(reffile){
    /* reference lines: station t slip V tau; compare at matching step index */
    fr_ = fopen(reffile, "r");
    md = 0;
    mv = 0;
    mt = 0;
    sd = 0;
    sv = 0;
    stau = 0;
    cnt = 0;
    fail = 0;
    rec = malloc(sizeof(double *) * nst);
    nrec = calloc(nst, sizeof(int));
    for(j = 0; j < nst; j++){
      rec[j] = malloc(sizeof(double) * 4 * nsteps);
      fi = fopen(stname[j], "r");
      if(!fi){
        sprintf(fn_2, "%s.dat", stname[j]);
        fi = fopen(fn_2, "r");
      }
      while(nrec[j] < nsteps && fscanf(fi, "%lf %lf %lf %lf", rec[j] + 4 * nrec[j], rec[j] + 4 * nrec[j] + 1, rec[j] + 4 * nrec[j] + 2, rec[j] + 4 * nrec[j] + 3) == 4)
        nrec[j]++;
      fclose(fi);
    }
    if(!fr_){
      fprintf(stderr, "cannot open %s\n", reffile);
      return 1;
    }
    while(fscanf(fr_, "%31s %lf %lf %lf %lf", name, &t, &d, &v, &tau) == 5){
      for(j = 0; j < nst; j++)
        if(!strcmp(name, stname[j]))
          break;
      if(j == nst)
        continue;
      i = (int)floor(t / dt + 0.5) - 1;
      if(i < 0 || i >= nrec[j])
        continue;
      if(fabs(rec[j][4 * i + 1] - d) > md)
        md = fabs(rec[j][4 * i + 1] - d);
      if(fabs(rec[j][4 * i + 2] - v) > mv)
        mv = fabs(rec[j][4 * i + 2] - v);
      if(fabs(rec[j][4 * i + 3] - tau) > mt)
        mt = fabs(rec[j][4 * i + 3] - tau);
      if(fabs(d) > sd)
        sd = fabs(d);
      if(fabs(v) > sv)
        sv = fabs(v);
      if(fabs(tau) > stau)
        stau = fabs(tau);
      cnt++;
    }
    fclose(fr_);
    printf("fd_dynamic tpv205 dx %g vs %s: %d samples; max |diff| slip %.2e (of %.2f), slip rate %.2e (of %.2f), stress %.2e (of %.2e)\n",
        dx, reffile, cnt, md, sd, mv, sv, mt, stau);
    if(cnt == 0 || md > 1e-8 * sd || mv > 1e-8 * sv || mt > 1e-8 * stau)
      fail = 1;
    printf("fd_dynamic tpv205: %s\n", fail ? "FAIL" : "PASS");
    for(j = 0; j < nst; j++)
      free(rec[j]);
    free(rec);
    free(nrec);
  }
  /* free everything (valgrind --leak-check=full clean) */
  fd_state_free(st);
  fd_sys_free(s);
  fd_pair_free(pair);
  free(gidx);
  free(fr.mu_s);
  free(fr.mu_d);
  return fail;
}

static int run_hd(int argc, char **argv)
{
  double AL = 6000.0, BE = 3464.0, RHO = 2700.0, W, dx = 100.0, tend = 8.0, L = 28e3, ov = 5e3, dt;
  int n, N, i, k, nsteps, pts[4], j, fail = 0, cnt = 0;
  struct fd_segment seg[2];
  struct fd_seglist segs;
  struct fd_pair *pairs[4];
  struct fd_sys *s;
  struct fd_state *st;
  struct fd_slipweak fr;
  char err[256];
  int *gidx[2];
  FILE *fo, *fr_;
  const char *reffile = NULL;
  double emax[3] = {0, 0, 0}, smax[3] = {0, 0, 0};
  int e;
  double x;
  char line[4096];
  double r[13];
  double c[13];
  int q;
  double d;
  double m2;
  double t_end1, t_trig2, x_trig2, len2;
  if(argc < 3){
    fprintf(stderr, "usage: fd_dynamic hd W_m [dx] [tend] [ref_file]\n");
    return 2;
  }
  W = atof(argv[2]);
  if(argc > 3)
    dx = atof(argv[3]);
  if(argc > 4)
    tend = atof(argv[4]);
  if(argc > 5)
    reffile = argv[5];
  n = (int)(L / dx);
  N = 2 * n;
  dt = 0.5 * dx / BE;
  nsteps = (int)floor(tend / dt + 0.5);
  for(j = 0; j < 2; j++){
    seg[j].n = n;
    seg[j].kind = FD_SEG_FAULT;
    seg[j].pc = NULL;
    seg[j].pt = NULL;
    seg[j].pa = NULL;
    seg[j].dx = dx;
    seg[j].a = dx / 2;
    seg[j].s[0] = 1.0;
    seg[j].s[1] = 0.0;
    gidx[j] = malloc(sizeof(int) * (size_t)n);
    for(i = 0; i < n; i++)
      gidx[j][i] = j * n + i;
  }
  seg[0].X0[0] = -L / 2 + dx / 2;
  seg[0].X0[1] = 0.0;
  seg[1].X0[0] = L / 2 - ov + dx / 2;
  seg[1].X0[1] = W;
  segs.nseg = 2;
  segs.seg = seg;
  segs.gidx = gidx;
  for(k = 0; k < 2; k++)
    for(j = 0; j < 2; j++){
      pairs[k * 2 + j] = fd_pair_build(seg + k, seg + j, FD_MODE_INPLANE, dt, 1.0, AL, BE, RHO, 1e-2, nsteps + 2, 1, 0, err);
      if(!pairs[k * 2 + j]){
        fprintf(stderr, "table build failed: %s\n", err);
        return 1;
      }
    }
  s = fd_sys_create(&segs, pairs, 2, NULL, NULL, FD_MODE_INPLANE, dt, AL, BE, RHO, -1);
  if(fd_arg("-fd_conv_b") && fd_arg("-fd_conv_b")[0]){
    e = fd_sys_set_conv(s, atoi(fd_arg("-fd_conv_b")), 1);
    fprintf(stderr, "partitioned convolution: %s, B %d, D %d\n", e ? "failed" : (s->conv ? "on" : "not needed"), s->B, s->D);
  }
  st = fd_state_create(N);
  st->normal_coupling = fd_arg("-fd_nocoup") ? 0 : 1;
  st->nl = (fd_arg("-fd_nl") && fd_arg("-fd_nl")[0]) ? 1 : 0;
  fr.N = N;
  fr.dugdale = 0;
  fr.d0 = 0.10;
  fr.force_t0 = 0.2;
  fr.locked = NULL;
  fr.coh = NULL;
  fr.mu_s = malloc(sizeof(double) * (size_t)N);
  fr.mu_d = malloc(sizeof(double) * (size_t)N);
  fr.force_time = malloc(sizeof(double) * (size_t)N);
  for(i = 0; i < N; i++){
    x = (i < n) ? seg[0].X0[0] + i * dx : seg[1].X0[0] + (i - n) * dx;
    fr.mu_s[i] = 0.75;
    fr.mu_d[i] = 0.51;
    st->sigma0[i] = 33.3e6;
    st->tau0[i] = 20e6;
    fr.force_time[i] = (i < n && fabs(x) < 2.5e3) ? fabs(x) / (0.5 * BE) : INFINITY;
  }
  pts[0] = n - 1;
  pts[1] = n / 2 + 50;
  pts[2] = n + (int)(5.5e3 / dx);
  pts[3] = n + (int)(1e3 / dx);
  fo = fopen("hd_trace.dat", "w");
  fr_ = reffile ? fopen(reffile, "r") : NULL;
  if(reffile && !fr_){
    fprintf(stderr, "cannot open %s\n", reffile);
    return 1;
  }
  if(fr_){
    if(!fgets(line, sizeof(line), fr_))
      return 1;
  }   /* header */
  fprintf(stderr, "fd_dynamic hd: W %g m, dx %g, N %d, steps %d, window %d\n", W, dx, N, nsteps, s->L);
  t_end1 = -1.0;
  t_trig2 = -1.0;
  x_trig2 = 0.0;
  for(k = 0; k < nsteps; k++){
    fd_step_slipweak(s, st, &fr, 1);
    /* as the prototype's run_hd.py: fault 1's end reached (last element slipped 1 cm), fault 2
       triggered (first slip rate above 1 mm/s) and where */
    if((t_end1 < 0.0) && (st->delta[n - 1] > 1e-2))
      t_end1 = st->t;
    if(t_trig2 < 0.0)
      for(i = n; i < N; i++)
        if(st->V[i] > 1e-3){
          t_trig2 = st->t;
          x_trig2 = L/2.0 - ov + (i - n + 0.5)*dx;
          break;
        }
    c[0] = st->t;
    for(j = 0; j < 4; j++){
      c[1 + j] = st->delta[pts[j]];
      c[5 + j] = st->V[pts[j]];
      c[9 + j] = st->sigma[pts[j]];
    }
    for(j = 0; j < 13; j++)
      fprintf(fo, "%.10e%c", c[j], j == 12 ? '\n' : ' ');
    if(fr_){
      for(j = 0; j < 13; j++)
        if(fscanf(fr_, "%lf", r + j) != 1){
          fprintf(stderr, "reference too short\n");
          return 1;
        }
      for(j = 0; j < 4; j++){
        for(q = 0; q < 3; q++){
          d = fabs(c[1 + 4 * q + j] - r[1 + 4 * q + j]);
          if(d > emax[q])
            emax[q] = d;
          if(fabs(r[1 + 4 * q + j]) > smax[q])
            smax[q] = fabs(r[1 + 4 * q + j]);
        }
      }
      cnt++;
    }
  }
  fclose(fo);
  {
    m2 = 0;
    for(i = n; i < N; i++)
      if(st->delta[i] > m2)
        m2 = st->delta[i];
    fprintf(stderr, "fd_dynamic hd: final max slip on segment 2 %.6f m\n", m2);
    len2 = 0.0;
    for(i = n; i < N; i++)
      if(st->delta[i] > 1e-2)
        len2 += dx/1e3;
    printf("fd_dynamic hd W %g dx %g: fault 1 end at %.4f s, fault 2 triggered at %.4f s at x %.2f km (%.4f s later), fault 2 ruptured %.2f km\n",
           W, dx, t_end1, t_trig2, x_trig2/1e3, (t_trig2 >= 0.0 && t_end1 >= 0.0) ? t_trig2 - t_end1 : -1.0, len2);
  }
  if(fr_){
    fclose(fr_);
    printf("fd_dynamic hd W %g dx %g vs %s: %d steps; max |diff| slip %.2e (of %.3f), slip rate %.2e (of %.3f), normal stress %.2e (of %.3e)\n",
        W, dx, reffile, cnt, emax[0], smax[0], emax[1], smax[1], emax[2], smax[2]);
    if(cnt == 0 || emax[0] > 1e-8 * smax[0] || emax[1] > 1e-8 * smax[1] || emax[2] > 1e-8 * smax[2])
      fail = 1;
    printf("fd_dynamic hd: %s\n", fail ? "FAIL" : "PASS");
  }
  /* free everything (valgrind --leak-check=full clean) */
  fd_state_free(st);
  fd_sys_free(s);
  for(k = 0; k < 4; k++)
    fd_pair_free(pairs[k]);
  for(j = 0; j < 2; j++)
    free(gidx[j]);
  free(fr.mu_s);
  free(fr.mu_d);
  free(fr.force_time);
  return fail;
}

/* 2-D in-plane half plane (fd_plan.md M10): spontaneous rupture (slip weakening, normal-stress
   coupling, second-order marching) on a fault of Lf dipping dip degrees with its top at depth
   top, nucleation by overstress in the bottom 1.2 km (the setup of the earlier prototype's
   inplane_rupture), in a half plane with exact kernels (halfplane 1) or a full plane (0).
   sense -1: thrust, 1: normal. FD_FSRUP_TOL window tolerance (default 1e-12), FD_FSRUP_NONORMAL
   without normal coupling, FD_FSRUP_FIRST first-order marching.
   -fd_fsrup_case tpv210 | tpv12: medium, friction and stresses of the SCEC benchmarks TPV210-2D and TPV12-2D (normal fault, 60 degrees, 15 km from
   the surface, normal stress growing with depth, cohesion); run as fsrup 1 1 15000 hf 0 T 60, stations in prefix_scec.dat; fully_dynamic/benchmarks/tpv_dip2d.py
   compares with the public series.
   usage: fd_dynamic fsrup sense halfplane(0|1) [Lf] [hf] [top] [T] [dip] */
static int run_fsrup(int argc, char **argv)
{
  double AL, BE, RHO, sense, Lf, hf, top, T, dip, dt, ang, sd[2], tol, tt, vpk, rt_top, along;
  double tb0, tb1, tm0, tm1;          /* wall clock: table build, marching */
  int hp, nf, N, i, nsteps, n, ntop, nbot;
  struct fd_segment seg[2];
  struct fd_seglist segs;
  struct fd_pair *pairs[4];
  struct fd_sys *s;
  struct fd_state *st;
  struct fd_slipweak fr;
  int *gidx[2];
  int nfl, j, m;                      /* faults (2 with -fd_fsrup_second), their indices */
  double nuc;                         /* nucleation zone at the bottom, length along dip (-fd_fsrup_nuc, 1.2 km) */
  double off;                         /* horizontal offset of the second fault into the hanging wall */
  char err[256];
  const char *outp;
  char fn[512];
  FILE *fst[2];                       /* station series, one file per fault */
  FILE *fsl;
  double *trup;
  int ist[4];
  int k;
  const char *tcase;                  /* -fd_fsrup_case tpv210 or tpv12: SCEC benchmark, see above */
  static const double tst[6] = {0.0, 1500.0, 3000.0, 4500.0, 7500.0, 12000.0};
  FILE *fts;
  int i0, nd;
  double w, u, sgr;
  AL = 6000.0;
  BE = 3464.0;
  RHO = 2670.0;
  if(argc < 4){
    fprintf(stderr, "usage: fd_dynamic fsrup sense halfplane [Lf] [hf] [top] [T] [dip]\n");
    return 2;
  }
  tcase = fd_arg("-fd_fsrup_case");
  if(tcase){
    if(strcmp(tcase, "tpv210") && strcmp(tcase, "tpv12")){
      fprintf(stderr, "-fd_fsrup_case: tpv210 or tpv12\n");
      return 2;
    }
    AL = 5716.0;
    BE = 3300.0;
    RHO = 2700.0;
  }
  if(fd_arg("-duan")){                           /* Duan and Oglesby (2005), Table 1 */
    AL = 5480.0;
    BE = 3160.0;
    RHO = 3000.0;
  }
  fts = NULL;
  sense = atof(argv[2]);
  hp = atoi(argv[3]);
  Lf = argc > 4 ? atof(argv[4]) : 3e3;
  hf = argc > 5 ? atof(argv[5]) : 200.0;
  top = argc > 6 ? atof(argv[6]) : 400.0;
  T = argc > 7 ? atof(argv[7]) : 3.0;
  dip = argc > 8 ? atof(argv[8]) : 30.0;
  dt = 0.52*hf/BE;
  nsteps = (int)floor(T/dt + 0.5);
  ang = -dip*M_PI/180.0;
  nf = (int)floor(Lf/hf + 0.5);
  /* the marcher's slip weakening slips in the positive direction only. Positive slip on a fault
     dipping towards +x with a down-dip tangent is normal faulting; a thrust is the same fault
     mirrored at x = 0 with positive slip (the mirror reverses the sense, since the normal is
     rot90 of the tangent). Element 0 is at the top in both. */
  sd[0] = cos(ang);
  sd[1] = sin(ang);
  if(sense < 0.0)
    sd[0] = -sd[0];
  seg[0].kind = FD_SEG_FAULT;
  seg[0].pc = NULL;
  seg[0].pt = NULL;
  seg[0].pa = NULL;
  seg[0].n = nf;
  seg[0].dx = hf;
  seg[0].a = 0.5*hf;
  seg[0].s[0] = sd[0];
  seg[0].s[1] = sd[1];
  seg[0].X0[0] = 0.5*hf*sd[0];
  seg[0].X0[1] = -top + 0.5*hf*sd[1];
  /* -fd_fsrup_second d: a second, parallel fault with the same elements, stresses and nucleation,
     d m further into the hanging wall (the side the fault dips to); tests the cross-fault tables;
     with -fd_fsrup_dip2 it dips at that angle (non-parallel pairs in the half plane, against
     fully_dynamic/benchmarks/sem2dpack_rupture/sem_fsrup_dip.py, last argument) */
  nuc = fd_arg("-fd_fsrup_nuc") ? atof(fd_arg("-fd_fsrup_nuc")) : 1.2e3;
  nfl = 1;
  off = 0.0;
  if(fd_arg("-fd_fsrup_second")){
    nfl = 2;
    off = atof(fd_arg("-fd_fsrup_second"));
    seg[1] = seg[0];
    seg[1].X0[0] += (sd[0] < 0.0) ? -off : off;
    if(fd_arg("-fd_fsrup_dip2")){                /* its own dip: a splay, elements still counted from the top */
      ang = -atof(fd_arg("-fd_fsrup_dip2"))*M_PI/180.0;
      seg[1].s[0] = (sense < 0.0) ? -cos(ang) : cos(ang);
      seg[1].s[1] = sin(ang);
      seg[1].X0[0] += 0.5*hf*(seg[1].s[0] - sd[0]);
      seg[1].X0[1] += 0.5*hf*(seg[1].s[1] - sd[1]);
    }
  }
  N = nfl*nf;
  for(j = 0; j < nfl; j++){
    gidx[j] = malloc(sizeof(int)*nf);
    for(i = 0; i < nf; i++)
      gidx[j][i] = j*nf + i;
  }
  segs.nseg = nfl;
  segs.seg = seg;
  segs.gidx = gidx;
  fd_tables_set_halfplane(hp ? 1 : 0);
  tol = fd_arg("-fd_fsrup_tol") ? atof(fd_arg("-fd_fsrup_tol")) : 1e-12;
  tb0 = fsrup_now();
  for(k = 0; k < nfl; k++)
    for(j = 0; j < nfl; j++){
      pairs[k*nfl + j] = fd_pair_build(seg + k, seg + j, FD_MODE_INPLANE, dt, 1.0, AL, BE, RHO, tol, nsteps + 2, 1, 0, err);
      if(!pairs[k*nfl + j]){
        fprintf(stderr, "table build failed: %s\n", err);
        return 1;
      }
    }
  tb1 = fsrup_now();
  s = fd_sys_create(&segs, pairs, nfl, NULL, NULL, FD_MODE_INPLANE, dt, AL, BE, RHO, -1);
  if(!s){
    fprintf(stderr, "fd_sys_create failed\n");
    return 1;
  }
  st = fd_state_create(N);
  st->nl = fd_arg("-fd_fsrup_first") ? 0 : 1;
  st->normal_coupling = fd_arg("-fd_fsrup_nonormal") ? 0 : 1;
  fr.N = N;
  fr.dugdale = 0;
  fr.d0 = 0.40;
  fr.force_time = NULL;
  fr.force_t0 = 0.0;
  fr.locked = NULL;
  fr.coh = NULL;
  fr.mu_s = malloc(sizeof(double)*N);
  fr.mu_d = malloc(sizeof(double)*N);
  for(i = 0; i < N; i++){
    fr.mu_s[i] = 0.677;
    fr.mu_d[i] = 0.525;
    st->sigma0[i] = 120e6;
    along = (i % nf + 0.5)*hf;                   /* distance from the top along dip */
    st->tau0[i] = (along > Lf - nuc) ? 81.6e6 : 70e6;
  }
  if(fd_arg("-duan")){                           /* file: tau0 sigma0 (Pa) from the top; -duan_d0 */
    FILE *fd0 = fopen(fd_arg("-duan"), "r");
    fr.d0 = atof(fd_arg("-duan_d0"));
    for(i = 0; i < N; i++){
      fr.mu_s[i] = 0.70;
      fr.mu_d[i] = 0.55;
      if(fscanf(fd0, "%lf %lf", &st->tau0[i], &st->sigma0[i]) != 2)
        return 1;
    }
    fclose(fd0);
  }
  if(tcase){                                     /* stresses proportional to the distance down dip, cohesion 0.2 MPa */
    fr.d0 = 0.50;
    fr.coh = malloc(sizeof(double)*N);
    for(i = 0; i < N; i++){
      along = top + (i % nf + 0.5)*hf;
      nd = (along > 10.5e3 && along < 13.5e3);   /* nucleation */
      fr.coh[i] = 0.2e6;
      if(!strcmp(tcase, "tpv210")){
        fr.mu_s[i] = 0.760;
        fr.mu_d[i] = 0.448;
        st->sigma0[i] = 7378.0*along;
        st->tau0[i] = nd ? 0.2e6 + (0.760 + 0.0057)*st->sigma0[i] : 0.55*st->sigma0[i];
      } else{
        fr.mu_s[i] = nd ? 0.54 : 0.70;
        fr.mu_d[i] = 0.10;
        sgr = 7390.01*along;
        st->sigma0[i] = (along < 13.8e3) ? sgr : 14427.98*along;
        st->tau0[i] = (along < 13.8e3) ? 0.549847*sgr : 0.0;
      }
    }
  }
  ntop = 0;
  nbot = nf - 1;
  vpk = 0.0;
  rt_top = -1.0;
  /* -fd_fsrup_out prefix: prefix_st.dat (t, then slip, slip rate, shear and normal stress at the
     elements nearest to 0, 1/4, 1/2 and 3/4 of the fault length from the top) and prefix_slip.dat
     (distance from the top along dip, final slip, rupture time at 0.1 m/s, -1 if not reached) */
  outp = fd_arg("-fd_fsrup_out");
  fst[0] = NULL;
  fst[1] = NULL;
  trup = malloc(sizeof(double)*N);
  for(i = 0; i < N; i++)
    trup[i] = -1.0;
  for(k = 0; k < 4; k++){
    ist[k] = (int)floor(k*0.25*nf);
    if(ist[k] > nf - 1)
      ist[k] = nf - 1;
  }
  for(j = 0; outp && j < nfl; j++){             /* the second fault's files: prefix_2_st.dat, prefix_2_slip.dat */
    sprintf(fn, "%s%s_st.dat", outp, j ? "_2" : "");
    fst[j] = fopen(fn, "w");
    if(!fst[j]){
      fprintf(stderr, "cannot write %s\n", fn);
      return 1;
    }
    fprintf(fst[j], "# t; slip, V, tau, sigma at along-dip distances");
    for(k = 0; k < 4; k++)
      fprintf(fst[j], " %g", (ist[k] + 0.5)*hf);
    fprintf(fst[j], " m\n");
  }
  if(tcase && outp){                             /* prefix_scec.dat: t, then slip, V, tau, sigma at the benchmark's stations, linear between element centres */
    sprintf(fn, "%s_scec.dat", outp);
    fts = fopen(fn, "w");
    if(!fts){
      fprintf(stderr, "cannot write %s\n", fn);
      return 1;
    }
    fprintf(fts, "# t; slip, V, tau, sigma at 0 1500 3000 4500 7500 12000 m down dip\n");
  }
  for(i = 0; i < 8; i++)
    fd_prof[i] = 0.0;
  tm0 = fsrup_now();
  for(n = 0; n < nsteps; n++){
    if(fd_step_slipweak(s, st, &fr, 1)){
      fprintf(stderr, "step %d failed\n", n);
      return 1;
    }
    tt = (n + 1)*dt;
    for(i = 0; i < N; i++){
      if(fabs(st->V[i]) > vpk)
        vpk = fabs(st->V[i]);
      if(trup[i] < 0.0 && fabs(st->V[i]) > 0.1)
        trup[i] = tt;
    }
    if(rt_top < 0.0 && fabs(st->V[ntop]) > 0.1)
      rt_top = tt;
    if(fts){
      fprintf(fts, "%.6e", tt);
      for(k = 0; k < 6; k++){
        u = tst[k]/hf - 0.5;
        i0 = (u < 0.0) ? 0 : (int)floor(u + 1e-9);
        if(i0 > nf - 2)
          i0 = nf - 2;
        w = (u < 0.0) ? 0.0 : u - i0;
        fprintf(fts, " %.8e %.8e %.8e %.8e", (1.0 - w)*st->delta[i0] + w*st->delta[i0+1], (1.0 - w)*st->V[i0] + w*st->V[i0+1],
                (1.0 - w)*st->tau[i0] + w*st->tau[i0+1], (1.0 - w)*st->sigma[i0] + w*st->sigma[i0+1]);
      }
      fprintf(fts, "\n");
    }
    for(j = 0; outp && j < nfl; j++){
      fprintf(fst[j], "%.8e", tt);
      for(k = 0; k < 4; k++){
        m = j*nf + ist[k];
        fprintf(fst[j], " %.8e %.8e %.8e %.8e", st->delta[m], st->V[m], st->tau[m], st->sigma[m]);
      }
      fprintf(fst[j], "\n");
    }
  }
  if(fts)
    fclose(fts);
  tm1 = fsrup_now();
  for(j = 0; outp && j < nfl; j++){
    fclose(fst[j]);
    sprintf(fn, "%s%s_slip.dat", outp, j ? "_2" : "");
    fsl = fopen(fn, "w");
    if(!fsl){
      fprintf(stderr, "cannot write %s\n", fn);
      return 1;
    }
    for(i = 0; i < nf; i++)
      fprintf(fsl, "%.6e %.10e %.6e\n", (i + 0.5)*hf, st->delta[j*nf + i], trup[j*nf + i]);
    fclose(fsl);
  }
  free(trup);
  printf("fd_dynamic fsrup %s %s: dip %g, fault %g km / %g m, top %g m, %d steps: |slip| top / middle / bottom %.3f / %.3f / %.3f m; arrival at the top %.3f s; peak slip rate %.2f m/s\n",
         sense < 0.0 ? "thrust" : "normal", hp ? "half plane" : "full plane", dip, Lf/1e3, hf, top, nsteps,
         fabs(st->delta[ntop]), fabs(st->delta[nf/2]), fabs(st->delta[nbot]), rt_top, vpk);
  if(nfl > 1)
    printf("fd_dynamic fsrup second fault, %g m into the hanging wall: |slip| top / middle / bottom %.3f / %.3f / %.3f m\n",
           off, fabs(st->delta[nf + ntop]), fabs(st->delta[nf + nf/2]), fabs(st->delta[nf + nbot]));
  /* wall times: the table build, and the marching split as fd_march.c counts it (history sums,
     static part, local solve, push of the new step, other); for the speed comparisons */
  printf("fd_dynamic fsrup timing: tables %.2f s, marching %.2f s (history %.2f, static %.2f, solve %.2f, push %.2f, other %.2f, dense products %.2f s)\n",
         tb1 - tb0, tm1 - tm0, fd_prof[0], fd_prof[1], fd_prof[2], fd_prof[3], fd_prof[5], fd_prof[7]);
  return 0;
}

/* SCEC TPV14-2D (case 14, right-lateral) and TPV15-2D (15, left-lateral): a main fault of 28 km along x, junction at x = 0, 16 km to the left and 12 km to the
   right, and a branch of 12 km that leaves at 30 degrees to the right and starts gap m from the junction (the benchmark: one element, 100 m); whole plane, slip
   weakening, normal stress coupled. The marcher slips in the positive direction only (right-lateral for a tangent along +x), so case 15 is run mirrored at y = 0.
   Output prefix_scec.dat: t, then slip, V, tau, sigma at x = -2, 2, 5, 9 km of the main fault and 2, 5, 9 km along the branch;
   fully_dynamic/benchmarks/tpv_branch2d.py compares with the public series.
   usage: fd_dynamic branch 14|15 h T prefix [gap_m] [-fd_branch_tol tol] [-fd_branch_first] */
static int run_branch(int argc, char **argv)
{
  double AL = 6000.0, BE = 3464.0, RHO = 2670.0, h, T, gap, ang, dt, tol, x, u, w, tb0, tb1, tm1, vpk;
  static const double tst[7] = {-2e3, 2e3, 5e3, 9e3, 2e3, 5e3, 9e3};
  int icase, n[2], N, nsteps, i, j, k, it, i0, o;
  struct fd_segment seg[2];
  struct fd_seglist segs;
  struct fd_pair *pairs[4];
  struct fd_sys *s;
  struct fd_state *st;
  struct fd_slipweak fr;
  int *gidx[2];
  char err[256], fn[512];
  FILE *fo;
  if(argc < 6){
    fprintf(stderr, "usage: fd_dynamic branch 14|15 h T prefix [gap_m]\n");
    return 2;
  }
  icase = atoi(argv[2]);
  h = atof(argv[3]);
  T = atof(argv[4]);
  gap = (argc > 6) ? atof(argv[6]) : 100.0;
  if(icase != 14 && icase != 15){
    fprintf(stderr, "fd_dynamic branch: case 14 or 15\n");
    return 2;
  }
  dt = 0.5*h/BE;
  nsteps = (int)floor(T/dt + 0.5);
  ang = ((icase == 14) ? -30.0 : 30.0)*M_PI/180.0;
  n[0] = (int)floor(28e3/h + 0.5);
  n[1] = (int)floor((12e3 - gap)/h + 0.5);
  N = n[0] + n[1];
  for(j = 0; j < 2; j++){
    seg[j].kind = FD_SEG_FAULT;
    seg[j].pc = NULL;
    seg[j].pt = NULL;
    seg[j].pa = NULL;
    seg[j].n = n[j];
    seg[j].dx = h;
    seg[j].a = 0.5*h;
    seg[j].s[0] = j ? cos(ang) : 1.0;
    seg[j].s[1] = j ? sin(ang) : 0.0;
    seg[j].X0[0] = j ? (gap + 0.5*h)*cos(ang) : -16e3 + 0.5*h;
    seg[j].X0[1] = j ? (gap + 0.5*h)*sin(ang) : 0.0;
    gidx[j] = malloc(sizeof(int)*n[j]);
    for(i = 0; i < n[j]; i++)
      gidx[j][i] = j*n[0] + i;
  }
  segs.nseg = 2;
  segs.seg = seg;
  segs.gidx = gidx;
  fd_tables_set_halfplane(0);
  tol = fd_arg("-fd_branch_tol") ? atof(fd_arg("-fd_branch_tol")) : 1e-4;
  tb0 = fsrup_now();
  for(k = 0; k < 2; k++)
    for(j = 0; j < 2; j++){
      pairs[k*2 + j] = fd_pair_build(seg + k, seg + j, FD_MODE_INPLANE, dt, 1.0, AL, BE, RHO, tol, nsteps + 2, 1, fd_fft_size_for(2*n[0] - 1), err);   /* one FFT length for all pairs */
      if(!pairs[k*2 + j]){
        fprintf(stderr, "table build failed: %s\n", err);
        return 1;
      }
    }
  tb1 = fsrup_now();
  s = fd_sys_create(&segs, pairs, 2, NULL, NULL, FD_MODE_INPLANE, dt, AL, BE, RHO, -1);
  if(!s){
    fprintf(stderr, "fd_sys_create failed\n");
    return 1;
  }
  st = fd_state_create(N);
  st->nl = fd_arg("-fd_branch_first") ? 0 : 1;
  st->normal_coupling = 1;
  fr.N = N;
  fr.dugdale = 0;
  fr.d0 = 0.40;
  fr.force_time = NULL;
  fr.force_t0 = 0.0;
  fr.locked = NULL;
  fr.coh = NULL;
  fr.mu_s = malloc(sizeof(double)*N);
  fr.mu_d = malloc(sizeof(double)*N);
  for(i = 0; i < N; i++){
    fr.mu_s[i] = 0.677;
    fr.mu_d[i] = 0.525;
    st->sigma0[i] = 120e6;
    x = -16e3 + (i + 0.5)*h;
    if(i < n[0])
      st->tau0[i] = (fabs(x + 8e3) < 1.5e3) ? 81.6e6 : 70e6;
    else
      st->tau0[i] = (icase == 14) ? 70e6 : 78e6;
  }
  sprintf(fn, "%s_scec.dat", argv[5]);
  fo = fopen(fn, "w");
  if(!fo){
    fprintf(stderr, "cannot write %s\n", fn);
    return 1;
  }
  fprintf(fo, "# t; slip, V, tau, sigma at main -2 2 5 9 km, branch 2 5 9 km\n");
  vpk = 0.0;
  for(it = 0; it < nsteps; it++){
    if(fd_step_slipweak(s, st, &fr, 1)){
      fprintf(stderr, "step %d failed\n", it);
      return 1;
    }
    for(i = 0; i < N; i++)
      if(st->V[i] > vpk)
        vpk = st->V[i];
    fprintf(fo, "%.6e", (it + 1)*dt);
    for(k = 0; k < 7; k++){
      j = (k > 3);
      o = j*n[0];
      u = (tst[k] - (j ? gap : -16e3))/h - 0.5;
      i0 = (int)floor(u + 1e-9);
      if(i0 < 0)
        i0 = 0;
      if(i0 > n[j] - 2)
        i0 = n[j] - 2;
      w = u - i0;
      fprintf(fo, " %.8e %.8e %.8e %.8e", (1.0 - w)*st->delta[o+i0] + w*st->delta[o+i0+1], (1.0 - w)*st->V[o+i0] + w*st->V[o+i0+1],
              (1.0 - w)*st->tau[o+i0] + w*st->tau[o+i0+1], (1.0 - w)*st->sigma[o+i0] + w*st->sigma[o+i0+1]);
    }
    fprintf(fo, "\n");
  }
  fclose(fo);
  tm1 = fsrup_now();
  printf("fd_dynamic branch TPV%d-2D: h %g m, gap %g m, tol %g, %d steps, peak slip rate %.2f m/s, tables %.1f s, marching %.1f s\n", icase, h, gap, tol, nsteps, vpk, tb1 - tb0, tm1 - tb1);
  return 0;
}
