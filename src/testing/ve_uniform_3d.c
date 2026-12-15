/*

  ve_uniform_3d: surface (or interior) displacements and stresses
  through time for prescribed uniform slip on a 3-D fault in a
  UNIFORM Maxwell half-space (Maxwell in shear, elastic in bulk),
  evaluated with the exact three-pole Prony kernels of
  src/relax/prony_kernel.c.  Written as the interact side of the 3-D
  uniform-Maxwell benchmark against PSGRN/PSCMP,
  visco_elastic/ve3d_uniform.  Note that rsf_solve does not use this 3-D
  representation yet: its -ve_mode 1 is the single-pole 2-D antiplane
  special case, and 3-D cycles would go through -ve_mode 3 with a
  kernel file (see the README of the benchmark).

  every patch of the geometry file carries the same slip (slip
  component mode, amount slip, in geometry length units), applied as
  a step at t = 0.  With t_rise > 0 the output reproduces what PSGRN
  computes when its low-pass is active: the coseismic (elastic) jump
  as a step, and the postseismic part, u(t) - u(0+), convolved with
  the wavelet w(s) = (1/t_rise)(1 - cos(2 pi s/t_rise)) on
  [0, t_rise] (PSGRN's "square half-sine", psgspec.f, swavelet.f; see
  visco_elastic/ve3d_uniform/README_ve3d_uniform.md).  For every
  station and output time

     u(x, t)     = sum_terms D_term(x) basis_term(t)
     sigma(x, t) = sum_terms S_term(x) basis_term(t)

  with the per-term amplitudes D, S from the correspondence-principle
  samples of the elastic Green's functions (Okada for rectangles)

  built-in checks (exit nonzero if any exceeds tol):
   (1) t = 0: the term sum equals a direct elastic evaluation
   (2) held-out Laplace samples: the pole set is complete
   (3) relaxed stress (constant term) vanishes
   (4) relaxed displacement (constant term) equals a direct
       evaluation extrapolated to s -> 0 (effectively nu = 1/2)

  usage: ve_uniform_3d [geom, geom.in] [stations, sta.in]
                       [times, times.in] [mode, 0] [slip, 1]
                       [shear modulus, 3e10] [nu, 0.25] [t_M, 1]
                       [out prefix, ve3d] [tol, 1e-8] [t_rise, 0]

     stations: x y z per line (z <= 0, z = 0 at the free surface)
     times:    one time per line, same units as t_M
     mode:     0 strike slip, 1 dip slip (interact conventions)
     t_rise:   duration of the postseismic smoothing wavelet, same
               units as t_M (0: none, exact step response); the
               checks (1) to (4) concern the amplitudes and do not
               depend on it

  output:
     <out>_disp.dat    t x y z ux uy uz
     <out>_stress.dat  t x y z sxx sxy sxz syy syz szz
     <out>_relaxed.dat x y z ux uy uz (t -> infinity)
  coordinates x east, y north, z up; stress in units of the shear
  modulus times slip / length unit, tension positive

  part of interact; this program only ADDS a binary

*/
#include "interact.h"
#include "properties.h"
#include "prony_kernel.h"

#define VEU_MAX_LINE 1024
#define VEU_NSIMP 4000		/* Simpson intervals for the
				   smoothing convolution */
/*
  time basis of term iterm at time t with the postseismic part
  smoothed by w(s) = (1/tr)(1 - cos(2 pi s/tr)) on [0, tr]:

     1 + int_0^min(t,tr) w(s) [basis_step(t - s) - 1] ds

  (the step basis is 1 at t = 0+, so the elastic jump is kept exact),
  by composite Simpson (smooth integrand, 4000 intervals: roundoff
  level); tr <= 0 gives the step basis
*/
static COMP_PRECISION basis_stf(struct prony_spec *spec, int iterm,
				COMP_PRECISION t, COMP_PRECISION tr)
{
  COMP_PRECISION a,h,sum,sv,w;
  int i;
  if(tr <= 0.0)
    return ve_basis_time_step(spec,iterm,t);
  if(t <= 0.0)
    return 1.0;
  a = (t < tr)?(t):(tr);
  h = a/(COMP_PRECISION)VEU_NSIMP;
  sum = 0.0;
  for(i=0;i <= VEU_NSIMP;i++){
    sv = h*(COMP_PRECISION)i;
    w = (1.0 - cos(TWOPI*sv/tr))/tr * (ve_basis_time_step(spec,iterm,t - sv) - 1.0);
    if((i == 0)||(i == VEU_NSIMP))
      sum += w;
    else
      sum += ((i%2)?(4.0):(2.0))*w;
  }
  return 1.0 + sum*h/3.0;
}

static int read_columns(char *fname, int ncol, COMP_PRECISION **data)
{
  FILE *in;
  char line[VEU_MAX_LINE];
  COMP_PRECISION v[3];
  int n = 0, nr;
  *data = NULL;
  in = myopen(fname,"r");
  while(fgets(line,VEU_MAX_LINE,in)){
    if(line[0] == '#')
      continue;
    if(ncol == 3)
      nr = sscanf(line,THREE_CP_FORMAT,v,v+1,v+2);
    else
      nr = sscanf(line,ONE_CP_FORMAT,v);
    if(nr != ncol)
      continue;
    *data = (COMP_PRECISION *)realloc(*data,(n+1)*ncol*sizeof(COMP_PRECISION));
    if(!(*data))MEMERROR("ve_uniform_3d");
    memcpy(*data+n*ncol,v,ncol*sizeof(COMP_PRECISION));
    n++;
  }
  fclose(in);
  return n;
}
/*
  stress amplitudes at an arbitrary point, the point analogue of
  ve_prony_amplitudes_stress; returns the worst held-out residual
*/
static COMP_PRECISION amp_stress_point(struct prony_spec *spec,
				       struct med *medium,
				       struct flt *fault,
				       COMP_PRECISION *x, int isrc,
				       COMP_PRECISION *slip,
				       COMP_PRECISION S[VE_MAX_NP+1][3][3],
				       int *nsing)
{
  COMP_PRECISION sk[VE_MAX_NS][3][3],u[3],model,scl,res,resmax;
  int k,it,i,j,iret;
  for(k=0;k < spec->ns;k++){
    eval_green(x,(fault+isrc),slip,u,sk[k],&iret,
	       GC_STRESS_ONLY,FALSE,medium->full_space,spec->ep[k]);
    if(iret)
      (*nsing)++;
  }
  for(it=0;it < spec->nterm;it++)
    for(i=0;i < 3;i++)
      for(j=0;j < 3;j++){
	S[it][i][j] = 0.0;
	for(k=0;k < spec->nterm;k++)
	  S[it][i][j] += spec->W[it][k] * sk[k][i][j];
      }
  /* held-out residual relative to the largest component of this
     source-station pair, so that components that vanish at the free
     surface (sxz, syz, szz) are not normalized by their own roundoff */
  scl = 0.0;
  for(k=0;k < spec->ns;k++)
    for(i=0;i < 3;i++)
      for(j=0;j < 3;j++)
	if(fabs(sk[k][i][j]) > scl)
	  scl = fabs(sk[k][i][j]);
  resmax = 0.0;
  if(scl < EPS_COMP_PREC)
    return resmax;
  for(i=0;i < 3;i++)
    for(j=0;j < 3;j++){
      for(k=spec->nterm;k < spec->ns;k++){
	model = 0.0;
	for(it=0;it < spec->nterm;it++)
	  model += S[it][i][j] * ve_basis(spec,it,spec->sk[k]);
	res = fabs(model - sk[k][i][j])/scl;
	if(res > resmax)
	  resmax = res;
      }
    }
  return resmax;
}

/*
  displacement amplitudes at a point, as ve_prony_amplitudes_disp but
  with the held-out residual relative to the largest component of the
  source-station pair (a component that vanishes by symmetry would
  otherwise be normalized by its own roundoff)
*/
static COMP_PRECISION amp_disp_point(struct prony_spec *spec,
				     struct med *medium,
				     struct flt *fault,
				     COMP_PRECISION *x, int isrc,
				     COMP_PRECISION *slip,
				     COMP_PRECISION D[VE_MAX_NP+1][3],
				     int *nsing)
{
  COMP_PRECISION up[VE_MAX_NS][3],sm[3][3],model,scl,res,resmax;
  int k,it,i,iret;
  for(k=0;k < spec->ns;k++){
    eval_green(x,(fault+isrc),slip,up[k],sm,&iret,
	       GC_DISP_ONLY,FALSE,medium->full_space,spec->ep[k]);
    if(iret)
      (*nsing)++;
  }
  for(it=0;it < spec->nterm;it++)
    for(i=0;i < 3;i++){
      D[it][i] = 0.0;
      for(k=0;k < spec->nterm;k++)
	D[it][i] += spec->W[it][k] * up[k][i];
    }
  scl = 0.0;
  for(k=0;k < spec->ns;k++)
    for(i=0;i < 3;i++)
      if(fabs(up[k][i]) > scl)
	scl = fabs(up[k][i]);
  resmax = 0.0;
  if(scl < EPS_COMP_PREC)
    return resmax;
  for(i=0;i < 3;i++)
    for(k=spec->nterm;k < spec->ns;k++){
      model = 0.0;
      for(it=0;it < spec->nterm;it++)
	model += D[it][i] * ve_basis(spec,it,spec->sk[k]);
      res = fabs(model - up[k][i])/scl;
      if(res > resmax)
	resmax = res;
    }
  return resmax;
}

int main(int argc, char **argv)
{
  struct flt *fault;
  struct med *medium;
  struct prony_spec spec;
  struct el_par ep_small;
  char gname[VEU_MAX_LINE] = "geom.in", sname[VEU_MAX_LINE] = "sta.in",
    tname[VEU_MAX_LINE] = "times.in", oname[VEU_MAX_LINE] = "ve3d",
    fname[VEU_MAX_LINE];
  COMP_PRECISION *sta,*times,*damp,*samp,slip[3],slip_val,shear,nu,t_M,tol,t_rise;
  COMP_PRECISION D[VE_MAX_NP+1][3],S[VE_MAX_NP+1][3][3],u[3],sm[3][3],
    us[2][3],x[3],res,worst_held,worst_el,worst_rs,worst_rd,scl_u,scl_s,
    bas[VE_MAX_NP+1],val[6],*uel,*sel,s_small;
  int nsta,nt,ista,isrc,it,i,j,k,iret,nsing,mode,nrflt;
  const int si[6] = {INT_X,INT_X,INT_X,INT_Y,INT_Y,INT_Z},
    sj[6] = {INT_X,INT_Y,INT_Z,INT_Y,INT_Z,INT_Z};
  FILE *fd,*fs,*fr;
  my_boolean ok;
  /* defaults and arguments */
  mode = STRIKE;slip_val = 1.0;shear = 3e10;nu = 0.25;t_M = 1.0;tol = 1e-8;t_rise = 0.0;
  if(argc > 1)strncpy(gname,argv[1],VEU_MAX_LINE-1);
  if(argc > 2)strncpy(sname,argv[2],VEU_MAX_LINE-1);
  if(argc > 3)strncpy(tname,argv[3],VEU_MAX_LINE-1);
  if(argc > 4)sscanf(argv[4],"%i",&mode);
  if(argc > 5)sscanf(argv[5],ONE_CP_FORMAT,&slip_val);
  if(argc > 6)sscanf(argv[6],ONE_CP_FORMAT,&shear);
  if(argc > 7)sscanf(argv[7],ONE_CP_FORMAT,&nu);
  if(argc > 8)sscanf(argv[8],ONE_CP_FORMAT,&t_M);
  if(argc > 9)strncpy(oname,argv[9],VEU_MAX_LINE-1);
  if(argc > 10)sscanf(argv[10],ONE_CP_FORMAT,&tol);
  if(argc > 11)sscanf(argv[11],ONE_CP_FORMAT,&t_rise);
  if((mode != STRIKE)&&(mode != DIP)){
    fprintf(stderr,"%s: mode must be 0 (strike) or 1 (dip)\n",argv[0]);
    exit(-1);
  }
  slip[STRIKE] = slip[DIP] = slip[NORMAL] = 0.0;
  slip[mode] = slip_val;
  medium=(struct med *)calloc(1,sizeof(struct med));
  if(!medium)MEMERROR("ve_uniform_3d");
  read_geometry(gname,&medium,&fault,FALSE,FALSE,FALSE);
  calc_medium_elastic_parameters(&medium->elastic,shear,nu);
  nrflt = medium->nrflt;
  nsta = read_columns(sname,3,&sta);
  nt = read_columns(tname,1,&times);
  if((nsta < 1)||(nt < 1)){
    fprintf(stderr,"%s: need stations (%s) and times (%s)\n",argv[0],sname,tname);
    exit(-1);
  }
  ve_spec_homogeneous(&spec,medium->elastic.shear,medium->elastic.poisson,t_M);
  fprintf(stderr,"%s: %i patches, %i stations, %i times, mode %i slip %g, mu %g nu %g t_M %g, poles",
	  argv[0],nrflt,nsta,nt,mode,slip_val,shear,nu,t_M);
  for(i=0;i < spec.np;i++)
    fprintf(stderr," %g",spec.tau[i]);
  fprintf(stderr," + const, postseismic smoothing %g\n",t_rise);
  damp = (COMP_PRECISION *)calloc(nsta*spec.nterm*3,sizeof(COMP_PRECISION));
  samp = (COMP_PRECISION *)calloc(nsta*spec.nterm*6,sizeof(COMP_PRECISION));
  uel  = (COMP_PRECISION *)calloc(nsta*3,sizeof(COMP_PRECISION));
  sel  = (COMP_PRECISION *)calloc(nsta*6,sizeof(COMP_PRECISION));
  if(!damp || !samp || !uel || !sel)MEMERROR("ve_uniform_3d");
  /* amplitude assembly over all slipping patches */
  worst_held = 0.0;nsing = 0;
  for(ista=0;ista < nsta;ista++){
    for(i=0;i < 3;i++)x[i] = sta[ista*3+i];
    for(isrc=0;isrc < nrflt;isrc++){
      res = amp_disp_point(&spec,medium,fault,x,isrc,slip,D,&nsing);
      if(res > worst_held)worst_held = res;
      res = amp_stress_point(&spec,medium,fault,x,isrc,slip,S,&nsing);
      if(res > worst_held)worst_held = res;
      for(it=0;it < spec.nterm;it++){
	for(i=0;i < 3;i++)
	  damp[(ista*spec.nterm+it)*3+i] += D[it][i];
	for(k=0;k < 6;k++)
	  samp[(ista*spec.nterm+it)*6+k] += S[it][si[k]][sj[k]];
      }
      /* direct elastic reference, check 1 */
      eval_green(x,(fault+isrc),slip,u,sm,&iret,GC_DISP_AND_STRESS,
		 FALSE,medium->full_space,medium->elastic);
      for(i=0;i < 3;i++)uel[ista*3+i] += u[i];
      for(k=0;k < 6;k++)sel[ista*6+k] += sm[si[k]][sj[k]];
    }
  }
  if(nsing)
    fprintf(stderr,"%s: WARNING: %i singular evaluations (station on a patch edge?)\n",
	    argv[0],nsing);
  /* checks 1, 3, 4 */
  scl_u = scl_s = 0.0;
  for(ista=0;ista < nsta;ista++){
    for(i=0;i < 3;i++)if(fabs(uel[ista*3+i]) > scl_u)scl_u = fabs(uel[ista*3+i]);
    for(k=0;k < 6;k++)if(fabs(sel[ista*6+k]) > scl_s)scl_s = fabs(sel[ista*6+k]);
  }
  worst_el = worst_rs = worst_rd = 0.0;
  for(ista=0;ista < nsta;ista++){
    for(i=0;i < 3;i++)x[i] = sta[ista*3+i];
    for(i=0;i < 3;i++){
      res = 0.0;
      for(it=0;it < spec.nterm;it++)res += damp[(ista*spec.nterm+it)*3+i];
      res = fabs(res - uel[ista*3+i])/scl_u;
      if(res > worst_el)worst_el = res;
    }
    for(k=0;k < 6;k++){
      res = 0.0;
      for(it=0;it < spec.nterm;it++)res += samp[(ista*spec.nterm+it)*6+k];
      res = fabs(res - sel[ista*6+k])/scl_s;
      if(res > worst_el)worst_el = res;
      res = fabs(samp[(ista*spec.nterm+spec.np)*6+k])/scl_s;
      if(res > worst_rs)worst_rs = res;
    }
    /* relaxed displacement vs direct evaluation at s -> 0 (linear
       Richardson from s = 1e-6 and 1e-7, as in ve_check) */
    for(j=0;j < 2;j++){
      s_small = ((j == 0)?(1e-6):(1e-7))/t_M;
      ve_effective_elpar(spec.g0,spec.nu0,t_M,s_small,&ep_small);
      for(i=0;i < 3;i++)us[j][i] = 0.0;
      for(isrc=0;isrc < nrflt;isrc++){
	eval_green(x,(fault+isrc),slip,u,sm,&iret,GC_DISP_ONLY,FALSE,
		   medium->full_space,ep_small);
	for(i=0;i < 3;i++)us[j][i] += u[i];
      }
    }
    for(i=0;i < 3;i++){
      res = (1e-6*us[1][i] - 1e-7*us[0][i])/(1e-6 - 1e-7);
      res = fabs(damp[(ista*spec.nterm+spec.np)*3+i] - res)/scl_u;
      if(res > worst_rd)worst_rd = res;
    }
  }
  /* output */
  snprintf(fname,VEU_MAX_LINE,"%s_disp.dat",oname);fd = myopen(fname,"w");
  snprintf(fname,VEU_MAX_LINE,"%s_stress.dat",oname);fs = myopen(fname,"w");
  snprintf(fname,VEU_MAX_LINE,"%s_relaxed.dat",oname);fr = myopen(fname,"w");
  fprintf(fd,"# t x y z ux uy uz; uniform Maxwell half-space, t_M %g, slip %g mode %i, postseismic smoothing %g\n",t_M,slip_val,mode,t_rise);
  fprintf(fs,"# t x y z sxx sxy sxz syy syz szz; uniform Maxwell half-space, t_M %g, mu %g\n",t_M,shear);
  fprintf(fr,"# x y z ux uy uz at t -> infinity\n");
  for(k=0;k < nt;k++){
    for(it=0;it < spec.nterm;it++)
      bas[it] = basis_stf(&spec,it,times[k],t_rise);
    for(ista=0;ista < nsta;ista++){
      for(i=0;i < 6;i++)val[i] = 0.0;
      for(it=0;it < spec.nterm;it++)
	for(i=0;i < 3;i++)
	  val[i] += bas[it]*damp[(ista*spec.nterm+it)*3+i];
      fprintf(fd,"%g %.8e %.8e %.8e %.10e %.10e %.10e\n",times[k],
	      sta[ista*3],sta[ista*3+1],sta[ista*3+2],val[0],val[1],val[2]);
      for(i=0;i < 6;i++)val[i] = 0.0;
      for(it=0;it < spec.nterm;it++)
	for(i=0;i < 6;i++)
	  val[i] += bas[it]*samp[(ista*spec.nterm+it)*6+i];
      fprintf(fs,"%g %.8e %.8e %.8e %.10e %.10e %.10e %.10e %.10e %.10e\n",times[k],
	      sta[ista*3],sta[ista*3+1],sta[ista*3+2],
	      val[0],val[1],val[2],val[3],val[4],val[5]);
    }
  }
  for(ista=0;ista < nsta;ista++)
    fprintf(fr,"%.8e %.8e %.8e %.10e %.10e %.10e\n",
	    sta[ista*3],sta[ista*3+1],sta[ista*3+2],
	    damp[(ista*spec.nterm+spec.np)*3],damp[(ista*spec.nterm+spec.np)*3+1],
	    damp[(ista*spec.nterm+spec.np)*3+2]);
  fclose(fd);fclose(fs);fclose(fr);
  fprintf(stderr,"%s: checks (relative to max |u| %.3e, max |s| %.3e): elastic sum %.1e, held-out %.1e, relaxed stress %.1e, relaxed disp %.1e\n",
	  argv[0],scl_u,scl_s,worst_el,worst_held,worst_rs,worst_rd);
  ok = (worst_el < tol)&&(worst_held < tol)&&(worst_rs < tol)&&(worst_rd < 1e3*tol);
  fprintf(stderr,"%s: %s (tol %g, relaxed disp %g)\n",argv[0],ok?"PASS":"FAIL",tol,1e3*tol);
  free(damp);free(samp);free(uel);free(sel);free(sta);free(times);
  free(fault);free(medium);
  return ok?0:1;
}
