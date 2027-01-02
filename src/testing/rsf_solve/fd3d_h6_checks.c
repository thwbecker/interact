/* 3-D fully dynamic extension, checks of the surface strips for bin/fd3d_test (h6frame, h6strips, h6step, h6strike); see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* largest |K2 - K1| and |K1| over nr rows of L lags, accumulated into worst and scale */
static void compare_resp(const double *K1, const double *K2, int nr, int L, double *worst, double *scale)
{
  int r, l;
  size_t e;
  for(r = 0; r < nr; r++)
    for(l = 0; l < L; l++){
      e = (size_t)r*L + l;
      *worst = fmax(*worst, fabs(K2[e] - K1[e]));
      *scale = fmax(*scale, fabs(K1[e]));
    }
}

/* frame check (fd3d_test h6frames): the responses of the one-fault surface code (fd3d_surf_resp, in
   the fault's local frame x along strike, y horizontal towards the up-dip side, z up) against
   fd3d_elem_resp with everything rotated about z by `strike` degrees and shifted, for fault ->
   surface, surface -> fault and surface -> surface pairs; returns the largest relative
   difference. fd3d_surf_resp applies no slip sign to a fault source (the tables do it afterwards). */
double fd3d_h6_frame_check(const struct fd3d_tab *t, double dip_deg, int fcomp, double fsign, double strike_deg, double hs)
{
  double F[3][3], sdir[3], Rz[3][3], RF[3][3], RS[3][3], dirs3[3][3], dirs2[2][3], nrm[3];
  double Ide[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, sh[3] = {1234.5, -987.6, 0.0}, nz[3] = {0, 0, 1};
  double fc[3], sc[3], sc2[3], gfc[3], gsc[3], gsc2[3], ks1[3], ks2[3];
  double worst, scale, a, th, *K1, *K2;
  int L, ip, r, c, u;

  L = 30;
  a = 0.5*t->dx;
  worst = scale = 0.0;
  K1 = malloc(sizeof(double)*3*L);
  K2 = malloc(sizeof(double)*3*L);
  /* local -> global: rotation about z by th, then the shift; frames: rows rotated */
  th = strike_deg*M_PI/180.0;
  Rz[0][0] = cos(th);
  Rz[0][1] = -sin(th);
  Rz[0][2] = 0;
  Rz[1][0] = sin(th);
  Rz[1][1] = cos(th);
  Rz[1][2] = 0;
  Rz[2][0] = 0;
  Rz[2][1] = 0;
  Rz[2][2] = 1;
  fd3d_frame_fault(dip_deg, F);
  for(c = 0; c < 3; c++)
    sdir[c] = fsign*F[fcomp - 1][c];
  for(r = 0; r < 3; r++){
    fd3d_rot_vec(Rz, F[r], RF[r]);
    fd3d_rot_vec(Rz, Ide[r], RS[r]);
  }
  for(r = 0; r < 3; r++)
    for(u = 0; u < 3; u++)
      dirs3[r][u] = RS[r][u];
  fd3d_rot_vec(Rz, sdir, dirs2[0]);
  fd3d_rot_vec(Rz, F[2], dirs2[1]);
  fd3d_rot_vec(Rz, F[2], nrm);
  for(ip = 0; ip < 3; ip++){
    /* a few source / receiver pairs in the local frame, and their global positions */
    fc[0] = 300.0*ip;
    fc[1] = -400.0 - 200.0*ip;
    fc[2] = -700.0 - 100.0*ip;
    sc[0] = -250.0 + 500.0*ip;
    sc[1] = 600.0 - 300.0*ip;
    sc[2] = 0.0;
    sc2[0] = sc[0] + 1500.0;
    sc2[1] = sc[1] - 750.0;
    sc2[2] = 0.0;
    for(u = 0; u < 3; u++){
      gfc[u] = sh[u];
      gsc[u] = sh[u];
      gsc2[u] = sh[u];
      for(r = 0; r < 3; r++){
        gfc[u] += Rz[u][r]*fc[r];
        gsc[u] += Rz[u][r]*sc[r];
        gsc2[u] += Rz[u][r]*sc2[r];
      }
    }
    /* fault -> surface (traction sxz, syz, szz in the local frame = projections on the rotated axes) */
    fd3d_surf_resp(t, F, 1, fcomp, fc, a, a, sc, 0, sdir, L, K1, ks1);
    fd3d_elem_resp(t, gfc, RF, fcomp, a, a, gsc, nz, 3, dirs3, L, K2, ks2);
    compare_resp(K1, K2, 3, L, &worst, &scale);
    /* surface -> fault (shear along sdir, normal on F[2]) and surface -> surface, each component */
    for(c = 1; c <= 3; c++){
      fd3d_surf_resp(t, F, 0, c, sc, 0.5*hs, 0.5*hs, fc, 1, sdir, L, K1, ks1);
      fd3d_elem_resp(t, gsc, RS, c, 0.5*hs, 0.5*hs, gfc, nrm, 2, dirs2, L, K2, ks2);
      compare_resp(K1, K2, 2, L, &worst, &scale);
      fd3d_surf_resp(t, F, 0, c, sc, 0.5*hs, 0.5*hs, sc2, 0, sdir, L, K1, ks1);
      fd3d_elem_resp(t, gsc, RS, c, 0.5*hs, 0.5*hs, gsc2, nz, 3, dirs3, L, K2, ks2);
      compare_resp(K1, K2, 3, L, &worst, &scale);
    }
  }
  free(K1);
  free(K2);
  return scale > 0.0 ? worst/scale : -1.0;
}

/* step-2 check (fd3d_test h6strips): two faults; (a) the active cells of all strips cover each
   global cell position once; (b) shared strike: the dense strip-to-strip and fault-to-strip
   entries equal fd3d_surf_resp evaluated in the common local frame; (c) a rigid rotation of the
   whole configuration leaves every dense table unchanged. Returns 0 if all pass. */
int fd3d_h6_strips_check(int verbose)
{
  double wa, wb;
  double cL = 6000, cT = 3464, rho = 2670, dx = 1000.0, dt = 0.5*dx/cT;
  int nx = 4, nz = 2, m = 4, L = 12, k, i, fail = 0, nxs[2] = {24, 24}, nys[2] = {16, 16};
  double th[2] = {0.0, 0.0}, O[2][3] = {{0, 0, 0}, {0, 0, 0}}, x0f[2] = {0.0, 0.0}, ytop[2] = {0.0, -3000.0}, ztop[2] = {0.0, 0.0}, dip[2] = {60.0, 75.0}, fs[2] = {1.0, -1.0};
  double xs0[2] = {-2000.0, -2000.0}, *yc[2], *wy[2], hs = dx/m;
  struct fd3d_tab *tb = fd3d_tab_create_c(nx, nz, dx, dt, cL, cT, rho, 0, 2);
  struct fd3d *f[2], *g[2];
  struct fd3d_strips *s1, *s2;
  double worst_b = 0.0, scale_b = 0.0, worst_c = 0.0, scale_c = 0.0;
  int ns;
  int cnt;
  int dup;
  int a0;
  int a1;
  double d;
  double F1[3][3];
  double F0[3][3];
  double sd0[3];
  double *K;
  double ks[3];
  int j;
  int r;
  int l;
  int cc;
  double ours;
  double th2[2];
  double O2[2][3];
  struct fd3d_dtab * a[3];
  struct fd3d_dtab * b[3];
  int u;
  size_t e;
  size_t n;
  for(k = 0; k < 2; k++){
    yc[k] = malloc(sizeof(double)*nys[k]);
    wy[k] = malloc(sizeof(double)*nys[k]);
    for(i = 0; i < nys[k]; i++){
      yc[k][i] = -5000.0 + (i + 0.5)*hs + 1000.0*0;
      wy[k][i] = hs;
    }
    f[k] = fd3d_create(tb);
    g[k] = fd3d_create(tb);
  }
  /* both strips on the same lattice y in [-5000, -1000] in the shared frame */
  s1 = fd3d_strips_create(2, f, th, (const double (*)[3])O, x0f, ytop, ztop, dip, fs, 2, m, nxs, nys, xs0, (const double **)yc, (const double **)wy, L);
  if(!s1)
    return 1;
  /* (a) partition: every lattice position active in exactly one strip */
  {
    ns = s1->ly[0]->ns;
    cnt = 0;
    dup = 0;
    for(i = 0; i < ns; i++){
      a0 = s1->active[0][i];
      a1 = s1->active[1][i];
      d = fabs(s1->xg[0][3*i] - s1->xg[1][3*i]) + fabs(s1->xg[0][3*i + 1] - s1->xg[1][3*i + 1]);
      if(d > 1e-6)
        dup++;
      if(a0 + a1 == 1)
        cnt++;
    }
    if(cnt != ns || dup)
      fail = 1;
    if(verbose)
      printf("h6strips (a): %d of %d lattice cells active in exactly one strip, %d position mismatches\n", cnt, ns, dup);
  }
  /* (b) shared strike: entries against fd3d_surf_resp in the local frame */
  {
    K = malloc(sizeof(double)*3*L);
    ns = s1->ly[0]->ns;
    fd3d_frame_fault(dip[1], F1);
    fd3d_frame_fault(dip[0], F0);
    for(i = 0; i < 3; i++)
      sd0[i] = fs[0]*F0[1][i];
    for(j = 0; j < ns; j += 37)
      for(i = 3; i < ns; i += 41){
        for(cc = 1; cc <= 3; cc++){
          fd3d_surf_resp(tb, F1, 0, cc, s1->xg[1] + 3*j, 0.5*hs, 0.5*hs, s1->xg[0] + 3*i, 0, sd0, L, K, ks);
          for(r = 0; r < 3; r++)
            for(l = 0; l < L; l++){
              ours = fd3d_dtab_value(&s1->ss[1][0], r*ns + i, (cc - 1)*ns + j, l + 1, dt);
              if(isnan(ours))
                continue;                     /* masked cell: not stored */
              worst_b = fmax(worst_b, fabs(ours - K[(size_t)r*L + l]));
              scale_b = fmax(scale_b, fabs(K[(size_t)r*L + l]));
            }
        }
      }
    for(j = 0; j < f[1]->N; j++)
      for(i = 1; i < ns; i += 53){
        fd3d_surf_resp(tb, F1, 1, 2, s1->fg[1] + 3*j, 0.5*dx, 0.5*dx, s1->xg[0] + 3*i, 0, sd0, L, K, ks);
        for(r = 0; r < 3; r++)
          for(l = 0; l < L; l++){
            ours = fd3d_dtab_value(&s1->fs[1][0], r*ns + i, j, l + 1, dt);
            if(isnan(ours))
              continue;
            worst_b = fmax(worst_b, fabs(ours - fs[1]*K[(size_t)r*L + l]));
            scale_b = fmax(scale_b, fabs(K[(size_t)r*L + l]));
          }
      }
    free(K);
    if(!(worst_b <= 1e-10*scale_b))
      fail = 1;
    if(verbose)
      printf("h6strips (b): dense entries against fd3d_surf_resp in the shared frame: %.2e of %.2e\n", worst_b, scale_b);
  }
  /* (c) rigid rotation by 37 degrees about z (and a shift) of everything */
  {
    th2[0] = 37.0;
    th2[1] = 37.0;
    O2[0][0] = 1500.0;
    O2[0][1] = -700.0;
    O2[0][2] = 0.0;
    O2[1][0] = 1500.0;
    O2[1][1] = -700.0;
    O2[1][2] = 0.0;
    s2 = fd3d_strips_create(2, g, th2, (const double (*)[3])O2, x0f, ytop, ztop, dip, fs, 2, m, nxs, nys, xs0, (const double **)yc, (const double **)wy, L);
    if(!s2)
      return 1;
    {
      a[0] = &s1->fs[1][0];
      a[1] = &s1->sf[1][0];
      a[2] = &s1->ss[0][1];
      b[0] = &s2->fs[1][0];
      b[1] = &s2->sf[1][0];
      b[2] = &s2->ss[0][1];

      for(u = 0; u < 3; u++){
        if(a[u]->nrl != b[u]->nrl || a[u]->nc != b[u]->nc){
          worst_c = 1e300;
          continue;
        }
        n = (size_t)a[u]->nrl*a[u]->nc;
        for(e = 0; e < n; e++){
          worst_c = fmax(worst_c, fabs(a[u]->Ks[e] - b[u]->Ks[e])*dt);
          worst_c = fmax(worst_c, fabs(a[u]->K1[e] - b[u]->K1[e]));
          for(l = 1; l <= a[u]->L; l++){
            wa = fd3d_dtab_lagval(a[u], e, l);
            wb = fd3d_dtab_lagval(b[u], e, l);
            worst_c = fmax(worst_c, fabs(wa - wb));
            scale_c = fmax(scale_c, fabs(wa));
          }
        }
      }
      for(k = 0; k < 2; k++)
        for(i = 0; i < s1->ly[k]->ns; i++)
          if(s1->active[k][i] != s2->active[k][i])
            worst_c = 1e300;
    }
    if(!(worst_c <= 1e-8*scale_c))
      fail = 1;     /* rotation round-off near the trace: 1.3e-9 measured */
    if(verbose)
      printf("h6strips (c): rigid rotation by 37 degrees: dense tables and masks change by %.2e of %.2e\n", worst_c, scale_c);
    fd3d_strips_free(s2);
  }
  fd3d_strips_free(s1);
  for(k = 0; k < 2; k++){
    fd3d_free(f[k]);
    fd3d_free(g[k]);
    free(yc[k]);
    free(wy[k]);
  }
  fd3d_tab_free(tb);
  return fail;
}

/* check (1) of H6 (fd3d_test h6step): two faults sharing a strike, with strips on the common
   lattice (partitioned) against the several-fault surface (G3b) on the same cells: prescribed
   slip rates (first `kin` steps 1 m/s on both faults, then free with slip weakening if sw) and
   the fault tractions and surface rates compared over nsteps; returns the largest relative
   difference of the fault shear tractions */
double fd3d_h6_step_check(int nsteps, int sw, double th_deg, int verbose)
{
  double cL = 6000, cT = 3464, rho = 2670, dx = 1000.0, dt = 0.5*dx/cT, hs = 250.0;
  int nx = 4, nz = 2, m = 4, L = 20, k, i, n, nxs = 24, nys = 16, ny2[2] = {16, 16}, nx2[2] = {24, 24};   /* small: dense strip tables are (3 ns)^2 L */
  double ytop[2] = {0.0, -3000.0}, ztop[2] = {0.0, 0.0}, dip[2] = {60.0, 75.0}, fs[2] = {1.0, -1.0}, x0f = 0.0, xs0 = -2000.0;
  double x0f2[2] = {0.0, 0.0}, xs02[2] = {-2000.0, -2000.0}, th[2] = {th_deg, th_deg}, O[2][3] = {{0, 0, 0}, {0, 0, 0}};
  double *yc = malloc(sizeof(double)*nys), *wy = malloc(sizeof(double)*nys);
  const double *ycp[2] = {yc, yc}, *wyp[2] = {wy, wy};
  struct fd3d_tab *tb = fd3d_tab_create_c(nx, nz, dx, dt, cL, cT, rho, 0, 2);
  struct fd3d *fa[2], *fb[2];
  struct fd3d_msurf *ms;
  struct fd3d_strips *st;
  double worst = 0.0, scale = 0.0, wv = 0.0, sv = 0.0;
  double *vp[2];
  struct fd3d * ff[2];
  int u;
  int kin;
  for(i = 0; i < nys; i++){
    yc[i] = -4500.0 + (i + 0.5)*hs;
    wy[i] = hs;
  }
  for(k = 0; k < 2; k++){
    fa[k] = fd3d_create(tb);
    fb[k] = fd3d_create(tb);
    vp[k] = malloc(sizeof(double)*fa[k]->N);
    if(sw){
      ff[0] = fa[k];
      ff[1] = fb[k];
      for(u = 0; u < 2; u++){
        ff[u]->law = 0;
        ff[u]->mu_s = 0.677;
        ff[u]->mu_d = 0.525;
        ff[u]->d0 = 0.4;
        for(i = 0; i < ff[u]->N; i++){
          ff[u]->sigma[i] = 120e6;
          ff[u]->tau0[i] = (k == 0 && i < 4) ? 82e6 : 70e6;
        }
      }
    }
  }
  ms = fd3d_msurf_create(2, fa, ytop, ztop, dip, fs, 2, x0f, m, nxs, nys, xs0, yc, wy, L);
  st = fd3d_strips_create(2, fb, th, (const double (*)[3])O, x0f2, ytop, ztop, dip, fs, 2, m, nx2, ny2, xs02, ycp, wyp, L);
  if(!ms || !st){
    fprintf(stderr, "h6step: setup failed (%p %p)\n", (void *)ms, (void *)st);
    return 1e300;
  }
  for(n = 0; n < nsteps; n++){
    kin = (n < 5);
    for(k = 0; k < 2; k++){
      for(i = 0; i < fa[k]->N; i++)
        vp[k][i] = kin ? 1.0 : 0.0;
      if(!sw || kin){
        fa[k]->vpres = vp[k];
        fb[k]->vpres = vp[k];
      } else {
        fa[k]->vpres = NULL;
        fb[k]->vpres = NULL;
      }
    }
    fd3d_msurf_step(ms, NULL);
    fd3d_strips_step(st, NULL);
    for(k = 0; k < 2; k++)
      for(i = 0; i < fa[k]->N; i++){
        worst = fmax(worst, fabs(fa[k]->tau[i] - fb[k]->tau[i]));
        scale = fmax(scale, fabs(fa[k]->tau[i] - fa[k]->tau0[i]));
        wv = fmax(wv, fabs(fa[k]->V[i] - fb[k]->V[i]));
        sv = fmax(sv, fabs(fa[k]->V[i]));
      }
  }
  if(fd_opt.fd3d_dump[0]){
    fd3d_dump_state(fd_opt.fd3d_dump, "w", 2, fa);
    fd3d_dump_state(fd_opt.fd3d_dump, "a", 2, fb);
    fd3d_dump_vec(fd_opt.fd3d_dump, "msurf", 3*ms->ly[0]->ns, ms->ly[0]->V3);
    for(k = 0; k < 2; k++)
      fd3d_dump_vec(fd_opt.fd3d_dump, k ? "strip1" : "strip0", 3*st->ly[k]->ns, st->ly[k]->V3);
  }
  if(verbose)
    printf("h6step: %d steps (%s), strike %g: max |tau(strips) - tau(G3b)| %.3e of %.3e (traction change), max |V diff| %.3e of %.3e; outer iterations %.1f, GMRES %.1f per step\n",
        nsteps, sw ? "slip weakening after 5 prescribed steps" : "prescribed slip", th_deg, worst, scale, wv, sv, (double)st->n_outer/st->n_steps, (double)st->n_inner/st->n_steps);
  fd3d_strips_free(st);
  fd3d_msurf_free(ms);
  for(k = 0; k < 2; k++){
    fa[k]->layer = NULL;
    fb[k]->layer = NULL;
    fd3d_free(fa[k]);
    fd3d_free(fb[k]);
    free(vp[k]);
  }
  fd3d_tab_free(tb);
  free(yc);
  free(wy);
  return scale > 0.0 ? worst/scale : -1.0;
}

/* smallest distance between the centres of cells of two different faults of the strips */
static double strips_min_fault_distance(const struct fd3d_strips *s)
{
  double dmin, d, *a, *b;
  int k, q, i, j;
  dmin = 1e300;
  for(k = 0; k < s->nf; k++)
    for(q = k + 1; q < s->nf; q++)
      for(i = 0; i < s->f[k]->N; i++)
        for(j = 0; j < s->f[q]->N; j++){
          a = s->fg[k] + 3*(size_t)i;
          b = s->fg[q] + 3*(size_t)j;
          d = sqrt((a[0] - b[0])*(a[0] - b[0]) + (a[1] - b[1])*(a[1] - b[1]) + (a[2] - b[2])*(a[2] - b[2]));
          if(d < dmin)
            dmin = d;
        }
  return dmin;
}

/* H6 step 4 (fd3d_test h6strike): two faults whose strikes differ by `ang` degrees, each with
   a strip of cells dx/m aligned with its own trace (rows +-2.5 km, columns 1.5 km beyond the
   trace ends), partitioned by the nearest trace. Fault 0 along x from the origin, dipping 60
   degrees (dip slip); fault 1 starting 3 km away at (0, -3 km), turned by ang, dipping 75
   degrees. Both slip at 1 m/s for 5 steps, then stop; the fault shear and normal tractions of
   nsteps steps are written to tau (2 x 2 N per step). Returns 0 on success. */
int fd3d_h6_strike_run(double ang, int m, int nsteps, double *tau, int verbose)
{
  double cL = 6000, cT = 3464, rho = 2670, dx = 1000.0, dt = 0.5*dx/cT, hs = dx/m;
  int nx = 4, nz = 2, L = 20, k, i, n, nxs[2], nys[2];
  double th[2] = {0.0, ang}, O[2][3] = {{0, 0, 0}, {0, -3000.0, 0}}, x0f[2] = {0.0, 0.0}, ytop[2] = {0.0, 0.0}, ztop[2] = {0.0, 0.0};
  int junction;
  double gap;
  double dip[2] = {60.0, 75.0}, fs[2] = {1.0, 1.0}, xs0[2] = {-1500.0, -1500.0}, *yc[2], *wy[2];
  struct fd3d_tab *tb = fd3d_tab_create_c(nx, nz, dx, dt, cL, cT, rho, 0, 2);
  struct fd3d *f[2];
  struct fd3d_strips *s;
  double *vp = malloc(sizeof(double)*nx*nz);
  int nb;
  int nc;
  double dmin;
  int a0;
  int a1;
  /* H9: -fd3d_h6_junction 1 starts fault 1 at the end of fault 0's trace (x = 4 km), so the two
     faults meet at a corner (a bend in map view) instead of being 3 km apart; =2 starts it at
     the middle of fault 0's trace (x = 2 km), a branch */
  junction = fd_opt.fd3d_h6_junction;
  if(junction){
    O[1][0] = junction == 2 ? 0.5*nx*dx : nx*dx;
    O[1][1] = 0.0;
    /* -fd3d_h6_gap <m>: fault 1 starts that far along its strike from the junction (the gap rule
       of the branch benchmarks) */
    gap = fd_opt.fd3d_h6_gap;
    O[1][0] += gap*cos(ang*M_PI/180.0);
    O[1][1] += gap*sin(ang*M_PI/180.0);
  }
  {
    /* cell boundaries on the trace and on the fault ends: margins that are multiples of hs */
    nb = (int)ceil(2500.0/hs - 1e-9);
    nc = (int)ceil(1500.0/hs - 1e-9);
    for(k = 0; k < 2; k++){
      xs0[k] = -nc*hs;
      nxs[k] = (int)floor(nx*dx/hs + 0.5) + 2*nc;
      nys[k] = 2*nb;
      yc[k] = malloc(sizeof(double)*nys[k]);
      wy[k] = malloc(sizeof(double)*nys[k]);
      for(i = 0; i < nys[k]; i++){
        yc[k][i] = -nb*hs + (i + 0.5)*hs;
        wy[k][i] = hs;
      }
      f[k] = fd3d_create(tb);
    }
  }
  s = fd3d_strips_create(2, f, th, (const double (*)[3])O, x0f, ytop, ztop, dip, fs, 2, m, nxs, nys, xs0, (const double **)yc, (const double **)wy, L);
  if(!s){
    fprintf(stderr, "h6strike: setup failed\n");
    return 1;
  }
  /* the study is about strips meeting at an angle, not about faults that touch or cross: refuse
     configurations whose fault cells come closer than 1.5 cells (a +60 degree turn crosses the
     first fault's trace) */
  dmin = strips_min_fault_distance(s);
  if(dmin < 1.5*dx && !junction){
    fprintf(stderr, "h6strike: turn %g deg: the faults come within %g m of each other (cells of %g m); choose a turn away from fault 0 (negative angles)\n", ang, dmin, dx);
    fd3d_strips_free(s);
    return 2;
  }
  if(verbose){
    fprintf(stderr, "h6strike: smallest distance between cells of the two faults %g m\n", dmin);
    a0 = 0;
    a1 = 0;
    for(i = 0; i < s->ly[0]->ns; i++)
      a0 += s->active[0][i];
    for(i = 0; i < s->ly[1]->ns; i++)
      a1 += s->active[1][i];
    fprintf(stderr, "h6strike: turn %g deg, cells %g m: strips %d x %d, active %d and %d\n", ang, hs, nxs[0], nys[0], a0, a1);
  }
  for(n = 0; n < nsteps; n++){
    for(i = 0; i < nx*nz; i++)
      vp[i] = (n < 5) ? 1.0 : 0.0;
    for(k = 0; k < 2; k++)
      f[k]->vpres = vp;
    fd3d_strips_step(s, NULL);
    for(k = 0; k < 2; k++)
      for(i = 0; i < f[k]->N; i++){
        tau[((size_t)n*2 + k)*2*f[k]->N + i] = f[k]->tau[i];
        tau[((size_t)n*2 + k)*2*f[k]->N + f[k]->N + i] = s->ly[k]->tn[i];
      }
  }
  if(verbose)
    fprintf(stderr, "h6strike: outer %.1f, GMRES %.1f per step\n", (double)s->n_outer/s->n_steps, (double)s->n_inner/s->n_steps);
  fd3d_strips_free(s);
  for(k = 0; k < 2; k++){
    f[k]->layer = NULL;
    f[k]->vpres = NULL;
    fd3d_free(f[k]);
    free(yc[k]);
    free(wy[k]);
  }
  fd3d_tab_free(tb);
  free(vp);
  return 0;
}
