#include <stdint.h>
#include "interact.h"
#include "properties.h"
#ifdef USE_PETSC
#include "petsc_prototypes.h"
#include "rsf.h"
#include "fd.h"
static PetscErrorCode rsf_count_floor(struct rsf_out_ctx *,Vec,PetscReal);



/*
   per fault group monitor output (-rsf_monitor_by_group).  Writes the
   same columns as RSF_MONITOR_FILE on the same cadence, but reduced over
   the patches of one group (the last column of the geometry input)
   instead of over the whole fault.  Distinct group ids are collected in
   first seen order, matching rsf_build_groups, so the numbering agrees
   with the one used by the compact field output.  The per group patch
   counts are read off the global fault array, which every rank holds, so
   the means need no extra reduction.  Returns the number of groups, or 0
   if the feature could not be set up, in which case the caller leaves it
   off.  All ranks take the same branch here, so a rank 0 file open
   failure disables only the writing, not the reductions.
*/
static int rsf_init_monitor_groups(struct rsf_out_ctx *uc)
{
  struct med *medium;
  struct flt *fault;
  int i,j,k,n,ng,id,found;
  char fname[STRLEN];

  medium = uc->par->medium;
  fault  = uc->par->fault;
  n      = medium->nrflt;
  if(n < 1)
    return 0;
  uc->mgrp_id = (int *)malloc((size_t)n*sizeof(int)); /* at most n distinct */
  if(!uc->mgrp_id)
    return 0;
  ng = 0;
  for(i=0;i < n;i++){		/* distinct group ids, first seen order */
    id = (int)fault[i].group;
    found = 0;
    for(j=0;j < ng;j++)
      if(uc->mgrp_id[j] == id){
	found = 1;
	break;
      }
    if(!found)
      uc->mgrp_id[ng++] = id;
  }
  uc->mgrp_np   = (int *)calloc((size_t)ng,sizeof(int));
  uc->mgrp_map  = (int *)malloc((size_t)medium->rn*sizeof(int));
  uc->mgrp_lsum = (PetscReal *)malloc((size_t)MGRP_NSUM*(size_t)ng*sizeof(PetscReal));
  uc->mgrp_gsum = (PetscReal *)malloc((size_t)MGRP_NSUM*(size_t)ng*sizeof(PetscReal));
  uc->mgrp_lmx  = (PetscReal *)malloc((size_t)3*(size_t)ng*sizeof(PetscReal));
  uc->mgrp_gmx  = (PetscReal *)malloc((size_t)3*(size_t)ng*sizeof(PetscReal));
  if((!uc->mgrp_np)||(!uc->mgrp_map)||(!uc->mgrp_lsum)||(!uc->mgrp_gsum)||
     (!uc->mgrp_lmx)||(!uc->mgrp_gmx)){
    fprintf(stderr,"rsf_init_monitor_groups: alloc failed for %i group(s), per group monitor off\n",ng);
    return 0;
  }
  for(i=0;i < n;i++)		/* global patch count per group */
    for(j=0;j < ng;j++)
      if(uc->mgrp_id[j] == (int)fault[i].group){
	uc->mgrp_np[j]++;
	break;
      }
  for(i=medium->rs,k=0;i < medium->re;i++,k++){ /* owned patch -> group slot */
    uc->mgrp_map[k] = 0;
    for(j=0;j < ng;j++)
      if(uc->mgrp_id[j] == (int)fault[i].group){
	uc->mgrp_map[k] = j;
	break;
      }
  }
  HEADNODE{
    uc->mgrp_fout = (FILE **)calloc((size_t)ng,sizeof(FILE *));
    if(!uc->mgrp_fout){
      fprintf(stderr,"rsf_init_monitor_groups: alloc failed for %i output file(s), no per group files written\n",ng);
    }else{
      for(j=0;j < ng;j++){
	snprintf(fname,STRLEN,RSF_MONITOR_GROUP_FORMAT,uc->mgrp_id[j]);
	uc->mgrp_fout[j] = myopen(fname,(uc->restarted)?("a"):("w"));
	if(uc->restarted)
	  fprintf(uc->mgrp_fout[j],"# restarted\n");
	fprintf(uc->mgrp_fout[j],"# fault group %i, %i of %i patches, cadence as in %s\n",
		uc->mgrp_id[j],uc->mgrp_np[j],n,RSF_MONITOR_FILE);
	fprintf(uc->mgrp_fout[j],"# step time[s] time[yr] dt[s] log10(max|v|[m/s]) mean_slip[m] mean_mu max_sigma[Pa] min_sigma[Pa] log10(mean|v|[m/s])\n");
      }
      fprintf(stderr,"rsf_init_monitor_groups: per group monitor on, %i group(s), %s\n",
	      ng,RSF_MONITOR_GROUP_FORMAT);
    }
  }
  return ng;
}

/* 
   set up the monitor and event tracking environment,
   cf. init_monitor_and_event in ode_solve_test.c
*/
/*
   restart (rank 0): keep only the complete records of an existing
   series file with time <= t_restart, so that the restarted run appends
   in step; drops what the interrupted run wrote after the checkpoint
   and a partial last record, e.g. after a crash.  *have_t is set if the
   last kept record is at t_restart itself.  Returns the open file
   positioned at its end
*/
static FILE *rsf_series_open_restart(const char *series_file,int ncell,int nfield,PetscReal t_restart,
				     PetscBool *have_t)
{
  FILE *f;
  int32_t hdr[3];
  long recsize,fsize,nrec_file,nkeep,i;
  double tt;
  *have_t = PETSC_FALSE;
  f = fopen(series_file,"r+b");
  if(!f){			/* nothing to continue: start a new file */
    f = myopen(series_file,"wb");
    hdr[0] = 0x52534631;
    hdr[1] = (int32_t)ncell;
    hdr[2] = (int32_t)nfield;
    fwrite(hdr,sizeof(int32_t),3,f);
    fprintf(stderr,"rsf_series_init: restart: %s not found, started a new file\n",series_file);
    return f;
  }
  if((fread(hdr,sizeof(int32_t),3,f) != 3) || (hdr[0] != 0x52534631) || (hdr[1] != ncell) ||
     (hdr[2] != nfield)){
    fprintf(stderr,"rsf_series_init: restart: %s has no matching header\n",series_file);
    exit(-1);
  }
  recsize = (long)sizeof(double) + (long)hdr[2]*(long)ncell*(long)sizeof(float);
  fseek(f,0L,SEEK_END);
  fsize = ftell(f);
  nrec_file = (fsize - 3L*(long)sizeof(int32_t))/recsize;
  nkeep = 0;
  for(i=0;i < nrec_file;i++){
    fseek(f,3L*(long)sizeof(int32_t) + i*recsize,SEEK_SET);
    if(fread(&tt,sizeof(double),1,f) != 1)
      break;
    if(tt > (double)t_restart)
      break;
    *have_t = (tt == (double)t_restart) ? PETSC_TRUE : PETSC_FALSE;
    nkeep++;
  }
  fflush(f);
  if(ftruncate(fileno(f),(off_t)(3L*(long)sizeof(int32_t) + nkeep*recsize)) != 0){
    fprintf(stderr,"rsf_series_init: restart: could not truncate %s\n",series_file);
    exit(-1);
  }
  fseek(f,0L,SEEK_END);
  fprintf(stderr,"rsf_series_init: restart: kept %ld of %ld complete record(s) up to t = %.6f yr (%ld bytes dropped)\n",
	  nkeep,nrec_file,(double)(t_restart/SEC_PER_YEAR),fsize - 3L*(long)sizeof(int32_t) - nkeep*recsize);
  return f;
}

/*
   compact all-cell binary time series (-rsf_series_file), helper
   routines.  File layout: int32 magic 0x52534631 ('RSF1'), int32
   ncell, int32 nfield (5); then per record a float64 time [s] and five
   float32[ncell] blocks: log10|v| [m/s], tau [MPa], log10 theta [s],
   slip [m], sigma [MPa] (compression positive).  With -rsf_two_state
   nfield is 6: theta is that of the first state variable and a sixth
   block holds log10 theta2 [s].  Rank 0 writes; the
   state is only read.

   Two record selection modes, both at accepted steps only:
   0 (default)  every -rsf_series_stride-th accepted step (default 1)
                while max|v| > -rsf_series_vdense, counted from the
                first step of each such phase, else when
                -rsf_series_dt_yr of model time has passed
   1            change based: when, since the last record, some cell's
                log10|v| has changed by -rsf_series_dlogv, or its tau or
                sigma by -rsf_series_dstress [MPa], or when
                -rsf_series_dtmax_yr of model time has passed
   -rsf_series_final additionally writes the final accepted step.
*/
static PetscErrorCode rsf_series_init(struct rsf_out_ctx *uc,struct med *medium,
				      PetscReal t_init)
{
  char series_file[STRLEN];
  PetscReal series_dt_yr,series_dtmax_yr;
  int32_t hdr[3];
  size_t nbuf;
  PetscFunctionBeginUser;
  series_dt_yr = 1.0;
  series_dtmax_yr = 5.0;
  uc->series_enable = PETSC_FALSE;
  uc->series_f = NULL;
  uc->series_buf = NULL;
  uc->series_prev = NULL;
  uc->series_n = 0;
  uc->series_vdense = 1e-6;
  uc->series_mode = 0;
  uc->series_stride = 1;
  uc->series_kdense = 0;
  uc->series_dlogv = 0.1;
  uc->series_dstress = 0.1;
  uc->series_final = PETSC_FALSE;
  uc->series_have_prev = PETSC_FALSE;
  uc->series_skip_first = PETSC_FALSE;
  uc->series_t_restart = t_init;
  uc->series_nfield = (medium->rsf->two_state) ? 6 : 5;
  PetscCall(PetscOptionsGetString(NULL,NULL,"-rsf_series_file",series_file,STRLEN,&uc->series_enable));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_series_dt_yr",&series_dt_yr,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_series_vdense",&uc->series_vdense,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-rsf_series_mode",&uc->series_mode,NULL));
  PetscCall(PetscOptionsGetInt(NULL,NULL,"-rsf_series_stride",&uc->series_stride,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_series_dlogv",&uc->series_dlogv,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_series_dstress",&uc->series_dstress,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-rsf_series_dtmax_yr",&series_dtmax_yr,NULL));
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-rsf_series_final",&uc->series_final,NULL));
  if((uc->series_mode != 0) && (uc->series_mode != 1))
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"-rsf_series_mode must be 0 or 1");
  if(uc->series_stride < 1)
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"-rsf_series_stride must be at least 1");
  if((uc->series_mode == 1) && ((uc->series_dlogv <= 0.0) || (uc->series_dstress <= 0.0) ||
				(series_dtmax_yr <= 0.0)))
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,
	    "-rsf_series_dlogv, -rsf_series_dstress, -rsf_series_dtmax_yr must be positive");
  uc->series_dt = series_dt_yr*SEC_PER_YEAR;
  uc->series_dtmax = series_dtmax_yr*SEC_PER_YEAR;
  uc->series_last = t_init - 2.0*uc->series_dt; /* force a record at the start (mode 0) */
  if(!uc->series_enable)
    PetscFunctionReturn(PETSC_SUCCESS);
  HEADNODE{
    nbuf = (size_t)uc->series_nfield*(size_t)medium->nrflt;
    if(uc->restarted)
      uc->series_f = rsf_series_open_restart(series_file,medium->nrflt,uc->series_nfield,t_init,
					     &uc->series_skip_first);
    else
      uc->series_f = myopen(series_file,"wb");
    uc->series_buf = (float *)malloc(nbuf*sizeof(float));
    uc->series_prev = (float *)malloc(nbuf*sizeof(float));
    if((!uc->series_buf) || (!uc->series_prev)){
      fprintf(stderr,"rsf_series_init: series buffer alloc failed\n");
      exit(-1);
    }
    if(!uc->restarted){
      hdr[0] = 0x52534631;	/* 'RSF1' */
      hdr[1] = (int32_t)medium->nrflt;
      hdr[2] = (int32_t)uc->series_nfield;
      fwrite(hdr,sizeof(int32_t),3,uc->series_f);
    }
    if(uc->series_mode == 0)
      fprintf(stderr,"rsf_series_init: all-cell series to %s, every %d. step above %.3e m/s, else every %g yr\n",
	      series_file,(int)uc->series_stride,(double)uc->series_vdense,(double)series_dt_yr);
    else
      fprintf(stderr,"rsf_series_init: all-cell series to %s, change based: dlog10v %g, dstress %g MPa, dtmax %g yr\n",
	      series_file,(double)uc->series_dlogv,(double)uc->series_dstress,(double)series_dtmax_yr);
    if(uc->series_final)
      fprintf(stderr,"rsf_series_init: the final accepted step is recorded\n");
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
   fill the five record blocks of uc->series_buf from the gathered
   state sv (rank 0); returns the maximum |v| [m/s] over all cells
*/
static PetscReal rsf_series_fill(struct rsf_out_ctx *uc,const PetscScalar *sv,
				 struct med *medium,struct flt *fault)
{
  struct rsf_vars *rsf;
  PetscReal vv,d1,d2,d3,vmax,bloc,l10th,psi1;
  int ip,nf,k;
  rsf = medium->rsf;
  nf = medium->nrflt;
  vmax = 0.0;
  for(ip=0;ip < nf;ip++){
    k = ip*rsf->dim;
    vv = fabs(vel_from_rsf(sv[k+1],sv[k+2],sv[k+0],fault[ip].mu_sa,rsf->v0,&d1,&d2,&d3,medium));
    if(vv > vmax)
      vmax = vv;
    bloc = fault[ip].mu_db;
    psi1 = (rsf->two_state) ? (sv[k] - sv[k+4]) : (sv[k]); /* without f0 */
    if(bloc != 0.0)
      l10th = log10(rsf->dc/rsf->v0) + psi1/(bloc*2.302585092994046);
    else
      l10th = 0.0;
    if(rsf->two_state)
      uc->series_buf[5*nf + ip] = (float)(log10(rsf->dc2/rsf->v0) +
					    sv[k+4]/(rsf->b2*2.302585092994046));
    uc->series_buf[       ip] = (float)log10(vv + 1e-300);
    uc->series_buf[  nf + ip] = (float)(rsf_patch_shear_stress(sv+k,rsf)/1e6);
    uc->series_buf[2*nf + ip] = (float)l10th;
    uc->series_buf[3*nf + ip] = (float)sv[k+3];
    uc->series_buf[4*nf + ip] = (float)(sv[k+2]/1e6);
  }
  return vmax;
}

/*
   largest change of log10|v| and of tau or sigma [MPa] of any cell
   between uc->series_buf and the last written record
*/
static void rsf_series_change(struct rsf_out_ctx *uc,int nf,PetscReal *dlogv,PetscReal *dstress)
{
  int ip;
  PetscReal d;
  *dlogv = 0.0;
  *dstress = 0.0;
  for(ip=0;ip < nf;ip++){
    d = fabs((PetscReal)uc->series_buf[ip] - (PetscReal)uc->series_prev[ip]);
    if(d > *dlogv)
      *dlogv = d;
    d = fabs((PetscReal)uc->series_buf[nf+ip] - (PetscReal)uc->series_prev[nf+ip]);
    if(d > *dstress)
      *dstress = d;
    d = fabs((PetscReal)uc->series_buf[4*nf+ip] - (PetscReal)uc->series_prev[4*nf+ip]);
    if(d > *dstress)
      *dstress = d;
  }
}

/*
   mode 0 selection: the n-th dense step counter is advanced at every
   call, so it has to be evaluated exactly once per accepted step
*/
static PetscBool rsf_series_due_mode0(struct rsf_out_ctx *uc,PetscReal time,PetscReal vmax)
{
  PetscBool dense_due;
  dense_due = PETSC_FALSE;
  if(vmax > uc->series_vdense){
    if(uc->series_kdense % uc->series_stride == 0)
      dense_due = PETSC_TRUE;
    uc->series_kdense++;
  }else{
    uc->series_kdense = 0;
  }
  if(dense_due || ((time - uc->series_last) >= uc->series_dt))
    return PETSC_TRUE;
  return PETSC_FALSE;
}

/* decide whether the filled record is written (rank 0) */
static PetscBool rsf_series_due(struct rsf_out_ctx *uc,PetscReal time,int nf,
				PetscReal vmax,PetscBool is_final)
{
  PetscReal dlogv,dstress;
  PetscBool due0;
  if(uc->series_mode == 0){
    due0 = rsf_series_due_mode0(uc,time,vmax);
    if(is_final && uc->series_final)
      return PETSC_TRUE;
    return due0;
  }
  if(is_final && uc->series_final)
    return PETSC_TRUE;
  if(!uc->series_have_prev)
    return PETSC_TRUE;
  if((time - uc->series_last) >= uc->series_dtmax)
    return PETSC_TRUE;
  rsf_series_change(uc,nf,&dlogv,&dstress);
  if((dlogv >= uc->series_dlogv) || (dstress >= uc->series_dstress))
    return PETSC_TRUE;
  return PETSC_FALSE;
}

/* write the filled record and remember it (rank 0) */
static void rsf_series_write(struct rsf_out_ctx *uc,PetscReal time,int nf)
{
  double tt;
  size_t nbuf;
  nbuf = (size_t)uc->series_nfield*(size_t)nf;
  tt = (double)time;
  fwrite(&tt,sizeof(double),1,uc->series_f);
  fwrite(uc->series_buf,sizeof(float),nbuf,uc->series_f);
  memcpy(uc->series_prev,uc->series_buf,nbuf*sizeof(float));
  uc->series_have_prev = PETSC_TRUE;
  uc->series_last = time;
  uc->series_n++;
}

/*
   called from the monitor at every accepted step; the gather is
   collective, so every rank has to call this
*/
static PetscErrorCode rsf_series_monitor(struct rsf_out_ctx *uc,TS ts,PetscReal time,Vec X)
{
  struct med *medium;
  struct flt *fault;
  PetscScalar *sv;
  PetscReal tmax,vmax;
  PetscBool is_final;
  PetscFunctionBeginUser;
  medium = uc->par->medium;
  fault = uc->par->fault;
  PetscCall(TSGetMaxTime(ts,&tmax));
  is_final = (time >= tmax) ? PETSC_TRUE : PETSC_FALSE;
  PetscCall(VecScatterBegin(uc->gather,X,uc->gathered,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecScatterEnd(  uc->gather,X,uc->gathered,INSERT_VALUES,SCATTER_FORWARD));
  HEADNODE{
    PetscCall(VecGetArray(uc->gathered,&sv));
    vmax = rsf_series_fill(uc,sv,medium,fault);
    if(uc->series_skip_first && (time == uc->series_t_restart)){
      /* restart: this record is already in the file; take it as the
	 last written one instead of writing it again */
      memcpy(uc->series_prev,uc->series_buf,(size_t)uc->series_nfield*(size_t)medium->nrflt*sizeof(float));
      uc->series_have_prev = PETSC_TRUE;
      uc->series_last = time;
    }else if(rsf_series_due(uc,time,medium->nrflt,vmax,is_final)){
      rsf_series_write(uc,time,medium->nrflt);
    }
    uc->series_skip_first = PETSC_FALSE;
    PetscCall(VecRestoreArray(uc->gathered,&sv));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* close the series file and free the buffers (rank 0) */
static void rsf_series_finalize(struct rsf_out_ctx *uc,struct med *medium)
{
  if(!uc->series_enable)
    return;
  HEADNODE{
    if(uc->series_f){
      fclose(uc->series_f);
      uc->series_f = NULL;
    }
    if(uc->series_buf){
      free(uc->series_buf);
      uc->series_buf = NULL;
    }
    if(uc->series_prev){
      free(uc->series_prev);
      uc->series_prev = NULL;
    }
    fprintf(stderr,"rsf_series_finalize: wrote %ld all-cell series record(s)\n",uc->series_n);
  }
}

/* set up the output context: monitor thresholds, event detection and its initial state, group and field output */
PetscErrorCode rsf_init_monitor_and_event(struct rsf_out_ctx *uc,struct interact_ctx *par,
					  PetscReal dt_monitor,PetscReal adx_monitor,
					  PetscReal rdx_monitor,PetscReal monitor_tmin,
					  PetscReal event_tmin,PetscReal vel_event,
					  PetscReal vel_event_hyst,PetscBool track_events,
					  PetscReal t_init,Vec X0,PetscReal vel_init,
					  PetscBool field_enable,PetscInt field_step_interval,
					  PetscReal field_tmin,struct rsf_group_grid *groups,
					  int ngroup,double *vbuf,
					  PetscBool monitor_by_group)
{
  struct med *medium;
  PetscFunctionBeginUser;
  medium = par->medium;
  uc->par = par;
  uc->dt_monitor = dt_monitor;
  uc->adx_monitor = adx_monitor;
  uc->rdx_monitor = rdx_monitor;
  uc->monitor_tmin = monitor_tmin;
  uc->event_tmin = event_tmin;
  uc->vel_event = vel_event;
  uc->vel_event_hyst = vel_event_hyst;
  uc->track_events = track_events;
  /*
    Initialize the slipping state from the TRUE initial maximum slip rate over
    the fault, not from the scalar vel_init.  With a per-cell initial-condition
    file (e.g. the BP5 nucleation patch seeded at 3e-2 m/s) the scalar vel_init
    is only the background rate (vpl), so the old vel_init > vel_event test
    mislabeled the decaying seed as a spurious onset then arrest.  Computing the
    real field maximum here makes the seeded first event an in-progress event
    from t=0, which is what the catalog/rupture-time capture and rsf_events.dat
    both want.  This changes only the labeling of the initial seeded transient;
    the spontaneous recurrence times are unaffected.
  */
  {
    const PetscScalar *x0a;PetscInt ii,jj;PetscReal vv,d1,d2,d3,lv=0.0,gv=0.0;
    struct rsf_vars *rsfv = medium->rsf;struct flt *fltv = par->fault;
    PetscCall(VecGetArrayRead(X0,&x0a));
    for(ii=medium->rs,jj=0;ii<medium->re;ii++,jj+=rsfv->dim){
      vv = fabs(vel_from_rsf(x0a[jj+1],x0a[jj+2],x0a[jj],fltv[ii].mu_sa,rsfv->v0,&d1,&d2,&d3,medium));
      if(vv > lv)lv = vv;
    }
    PetscCall(VecRestoreArrayRead(X0,&x0a));
    PetscCallMPI(MPI_Allreduce(&lv,&gv,1,MPIU_REAL,MPI_MAX,PETSC_COMM_WORLD));
    uc->slipping = (gv > vel_event)?(PETSC_TRUE):(PETSC_FALSE);
  }
  uc->nevent = 0;
  uc->field_out = 0;
  uc->next_print_time = t_init;	/* fields at start, then every print_interval */
  /* compact per-fault slip-rate field output state */
  uc->field_enable = field_enable;
  uc->field_step_interval = field_step_interval;
  uc->field_tmin = field_tmin;
  uc->field_stress = PETSC_FALSE;	/* stress frames alongside the velocity
					   frames; same cadence, same frame ids */
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-field_stress",&uc->field_stress,NULL));
  uc->field_slip = PETSC_FALSE;		/* signed slip frames likewise */
  PetscCall(PetscOptionsGetBool(NULL,NULL,"-field_slip",&uc->field_slip,NULL));
  uc->field_frame = 0;
  uc->fout_field_times = NULL;
  /* compact all-cell binary time series (-rsf_series_file) */
  PetscCall(rsf_series_init(uc,medium,t_init));
  uc->groups = groups;
  uc->ngroup = ngroup;
  uc->vbuf = vbuf;
  uc->cat_enable = uc->rup_enable = uc->budget_enable = PETSC_FALSE;
  uc->rup_armed = uc->rup_done = PETSC_FALSE;
  uc->fout_catalog = uc->fout_budget = NULL;
  uc->snap_tau0 = uc->snap_slip0 = uc->rup_time = NULL;
  uc->cell_ruptured = NULL;
  uc->rupture_vth = vel_event;
  uc->shear_modulus = uc->vpl = uc->total_area = 0.0;
  uc->peakv_local = 0.0;
  uc->onset_time = 0.0;
  /* force the first monitor call to log */
  uc->old_time = t_init - 2.0*dt_monitor;
  uc->fout_monitor = uc->fout_event = NULL;
  /* per group monitor: all state off and unallocated unless asked for */
  uc->mgrp_n = 0;
  uc->mgrp_id = uc->mgrp_np = uc->mgrp_map = NULL;
  uc->mgrp_lsum = uc->mgrp_gsum = uc->mgrp_lmx = uc->mgrp_gmx = NULL;
  uc->mgrp_fout = NULL;
  if(monitor_by_group)
    uc->mgrp_n = rsf_init_monitor_groups(uc);
  HEADNODE{
    uc->fout_monitor = myopen(RSF_MONITOR_FILE,(uc->restarted)?("a"):("w"));
    if(uc->restarted) fprintf(uc->fout_monitor,"# restarted\n");
    fprintf(uc->fout_monitor,"# step time[s] time[yr] dt[s] log10(max|v|[m/s]) mean_slip[m] mean_mu max_sigma[Pa] min_sigma[Pa] log10(mean|v|[m/s])\n");
    if(uc->track_events){
      uc->fout_event = myopen(RSF_EVENTS_FILE,(uc->restarted)?("a"):("w"));
      if(uc->restarted) fprintf(uc->fout_event,"# restarted\n");
      fprintf(uc->fout_event,"# time[s] time[yr] onset(1)/arrest(-1) log10(max|v|[m/s]) mean_slip[m] mean_mu, |v| threshold %.3e m/s\n",
	      uc->vel_event);
    }
    if(uc->field_enable){
      int ierr_dir = system("mkdir -p tmp_rsf");
      if(ierr_dir)
	fprintf(stderr,"rsf_init_monitor_and_event: WARNING: could not make tmp_rsf directory\n");
      /* on restart, CONTINUE the frame numbering where the previous
	 run left off (last frame id in the times file + 1); without
	 this, a chained run restarts at frame 0, overwriting old
	 frames while the times file appends, leaving the frame files
	 and their time stamps inconsistent */
      if(uc->restarted){
	FILE *fprev = fopen(RSF_VEL_TIME_FILE,"r");
	if(fprev){
	  char lbuf[1024];
	  int lastf = -1, ftmp;
	  while(fgets(lbuf,sizeof(lbuf),fprev))
	    if((lbuf[0] != '#') && (sscanf(lbuf,"%d",&ftmp) == 1))
	      lastf = ftmp;
	  fclose(fprev);
	  if(lastf >= 0){
	    uc->field_frame = lastf + 1;
	    fprintf(stderr,"rsf_init_monitor_and_event: restart: continuing field frames at %06i\n",
		    uc->field_frame);
	  }
	}
      }
      uc->fout_field_times = myopen(RSF_VEL_TIME_FILE,(uc->restarted)?("a"):("w"));
      if(uc->fout_field_times){
	fprintf(uc->fout_field_times,"# frame step time[yr] time[s] log10(max|v|[m/s]) mean|v|[m/s] std|v|[m/s] min|v|[m/s] mean_slip[m]\n");
	fprintf(uc->fout_field_times,"# field per group in tmp_rsf/rsf_vel.gGGG.NNNNNN.bin (float32 along_strike,down_dip,log10|v| triples, xyz2grd -bi3f); geometry rsf_geom.gGGG.dat\n");
      }
    }
  }
  PetscCall(VecDuplicate(X0,&uc->Xold));
  PetscCall(VecCopy(X0,uc->Xold));
  /* gather context for the full-field output */
  PetscCall(VecScatterCreateToZero(X0,&uc->gather,&uc->gathered));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* close output files and free work space, cf. ode_solve_test.c */
PetscErrorCode rsf_finalize_monitor_and_event(struct rsf_out_ctx *uc)
{
  struct med *medium;
  int ig;
  PetscFunctionBeginUser;
  medium = uc->par->medium;
  HEADNODE{
    if(uc->fout_monitor)fclose(uc->fout_monitor);
    if(uc->fout_event){
      fclose(uc->fout_event);
      fprintf(stderr,"rsf_finalize_monitor_and_event: tracked %i events (|v| through %.3e m/s)\n",
	      uc->nevent,uc->vel_event);
    }
    if(uc->fout_field_times){
      fclose(uc->fout_field_times);
      fprintf(stderr,"rsf_finalize_monitor_and_event: wrote %i slip-rate field frame(s) across %i group(s) to tmp_rsf/\n",
	      uc->field_frame,uc->ngroup);
    }
    rsf_free_groups(uc->groups,uc->ngroup);
    uc->groups = NULL;uc->ngroup = 0;
    if(uc->vbuf){free(uc->vbuf);uc->vbuf = NULL;}
    if(uc->mgrp_fout){
      for(ig=0;ig < uc->mgrp_n;ig++)
	if(uc->mgrp_fout[ig])fclose(uc->mgrp_fout[ig]);
      free(uc->mgrp_fout);uc->mgrp_fout = NULL;
      fprintf(stderr,"rsf_finalize_monitor_and_event: wrote %i per group monitor file(s)\n",uc->mgrp_n);
    }
  }
  /* the reduction scratch lives on every rank */
  if(uc->mgrp_id){free(uc->mgrp_id);uc->mgrp_id = NULL;}
  if(uc->mgrp_np){free(uc->mgrp_np);uc->mgrp_np = NULL;}
  if(uc->mgrp_map){free(uc->mgrp_map);uc->mgrp_map = NULL;}
  if(uc->mgrp_lsum){free(uc->mgrp_lsum);uc->mgrp_lsum = NULL;}
  if(uc->mgrp_gsum){free(uc->mgrp_gsum);uc->mgrp_gsum = NULL;}
  if(uc->mgrp_lmx){free(uc->mgrp_lmx);uc->mgrp_lmx = NULL;}
  if(uc->mgrp_gmx){free(uc->mgrp_gmx);uc->mgrp_gmx = NULL;}
  uc->mgrp_n = 0;
  rsf_series_finalize(uc,medium);
  PetscCall(VecDestroy(&uc->Xold));
  PetscCall(VecScatterDestroy(&uc->gather));
  PetscCall(VecDestroy(&uc->gathered));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
  SEAS-style event catalog, rupture-time field, and slip-budget
  diagnostic.  Called by the driver right after
  rsf_init_monitor_and_event.  Allocates the rank-local per-cell
  scratch only for the features that are on, opens the rank-0 output
  files, and stashes G, vpl, the rupture-front threshold, and the
  total patch area (needed for the moment sum and the slip budget) on
  the context.

*/

/*
   per fault group event catalogs (-rsf_catalog together with
   -rsf_monitor_by_group).  These do NOT re-detect events: they reuse the
   same global onset/arrest brackets that RSF_CATALOG_FILE is built on, and
   split each bracket by group.  That is complete rather than restrictive,
   because the bracket opens whenever the maximum |v| over the WHOLE fault
   crosses vel_event, so an episode carried by one splay alone opens a
   bracket just as a megathrust rupture does; what the split adds is which
   groups took part, how much each slipped, and when each of them went
   relative to the others.

   The group partition is the one rsf_init_monitor_groups already built, so
   this returns 0 unless that ran.  Ordering is guaranteed: rsf_solve calls
   rsf_init_monitor_and_event before rsf_init_catalog.

   Returns the number of groups, or 0 if the feature could not be set up,
   in which case the caller leaves it off.  All ranks take the same branch,
   so a rank 0 file open failure disables only the writing, not the
   reductions.
*/
static int rsf_init_catalog_groups(struct rsf_out_ctx *uc)
{
  struct med *medium;
  int ng,j;
  char fname[STRLEN];

  medium = uc->par->medium;
  ng = uc->mgrp_n;
  if(ng < 1)
    return 0;
  uc->cgrp_id   = (int *)malloc((size_t)ng*sizeof(int));
  uc->cgrp_peak = (PetscReal *)malloc((size_t)ng*sizeof(PetscReal));
  uc->cgrp_t0   = (PetscReal *)malloc((size_t)ng*sizeof(PetscReal));
  uc->cgrp_t1   = (PetscReal *)malloc((size_t)ng*sizeof(PetscReal));
  uc->cg_lsum   = (PetscReal *)malloc((size_t)7*(size_t)ng*sizeof(PetscReal));
  uc->cg_gsum   = (PetscReal *)malloc((size_t)7*(size_t)ng*sizeof(PetscReal));
  uc->cg_lmx    = (PetscReal *)malloc((size_t)4*(size_t)ng*sizeof(PetscReal));
  uc->cg_gmx    = (PetscReal *)malloc((size_t)4*(size_t)ng*sizeof(PetscReal));
  uc->cg_lmn    = (PetscReal *)malloc((size_t)ng*sizeof(PetscReal));
  uc->cg_gmn    = (PetscReal *)malloc((size_t)ng*sizeof(PetscReal));
  if((!uc->cgrp_id)||(!uc->cgrp_peak)||(!uc->cgrp_t0)||(!uc->cgrp_t1)||(!uc->cg_lsum)||
     (!uc->cg_gsum)||(!uc->cg_lmx)||(!uc->cg_gmx)||(!uc->cg_lmn)||(!uc->cg_gmn)){
    fprintf(stderr,"rsf_init_catalog_groups: alloc failed for %i group(s), per group catalog off\n",ng);
    return 0;
  }
  for(j=0;j < ng;j++){
    uc->cgrp_id[j] = uc->mgrp_id[j];
    uc->cgrp_peak[j] = 0.0;
    uc->cgrp_t0[j] = -1.0;
    uc->cgrp_t1[j] = -1.0;
  }
  HEADNODE{
    uc->cgrp_ncat = (int *)calloc((size_t)ng,sizeof(int));
    uc->cgrp_fout = (FILE **)calloc((size_t)ng,sizeof(FILE *));
    if((!uc->cgrp_ncat)||(!uc->cgrp_fout)){
      fprintf(stderr,"rsf_init_catalog_groups: alloc failed for %i output file(s), no per group files written\n",ng);
      if(uc->cgrp_ncat){free(uc->cgrp_ncat);uc->cgrp_ncat = NULL;}
      if(uc->cgrp_fout){free(uc->cgrp_fout);uc->cgrp_fout = NULL;}
    }else{
      for(j=0;j < ng;j++){
	snprintf(fname,STRLEN,RSF_CATALOG_GROUP_FORMAT,uc->cgrp_id[j]);
	uc->cgrp_fout[j] = myopen(fname,(uc->restarted)?("a"):("w"));
	if(uc->restarted)
	  fprintf(uc->cgrp_fout[j],"# restarted\n");
	fprintf(uc->cgrp_fout[j],"# fault group %i, %i of %i patches\n",
		uc->cgrp_id[j],uc->mgrp_np[j],medium->nrflt);
	fprintf(uc->cgrp_fout[j],
		"# one row per event in which this group ruptured; rows are only\n");
	fprintf(uc->cgrp_fout[j],
		"# written for groups that actually reached the rupture threshold,\n");
	fprintf(uc->cgrp_fout[j],
		"# so a quiet group simply has no row for that event.  The event\n");
	fprintf(uc->cgrp_fout[j],
		"# index and the onset/arrest times are the GLOBAL ones of %s,\n",RSF_CATALOG_FILE);
	fprintf(uc->cgrp_fout[j],
		"# so rows can be joined to it on column 1; t_first and t_last are\n");
	fprintf(uc->cgrp_fout[j],
		"# this group's own, and are resolved to the accepted time steps\n");
	fprintf(uc->cgrp_fout[j],
		"# rather than root found, unlike the global onset and arrest.\n");
	fprintf(uc->cgrp_fout[j],
		"# All quantities right of t_last are summed over THIS group only,\n");
	fprintf(uc->cgrp_fout[j],
		"# with the same definitions and units as %s.\n",RSF_CATALOG_FILE);
	fprintf(uc->cgrp_fout[j],
		"# ievent t_onset[yr] t_arrest[yr] t_first[yr] t_last[yr] ncell "
		"area[m^2] mean_slip[m] max_slip[m] mean_drop[MPa] max_drop[MPa] "
		"peak_v[m/s] M0[Nm] Mw\n");
      }
      fprintf(stderr,"rsf_init_catalog_groups: per group catalog on, %i group(s), %s\n",
	      ng,RSF_CATALOG_GROUP_FORMAT);
    }
  }
  return ng;
}

/* set up the event catalog, rupture time field and moment budget (-rsf_catalog, -rsf_rupture_time and related) */
PetscErrorCode rsf_init_catalog(struct rsf_out_ctx *uc,struct interact_ctx *par,
				struct rsf_solve_settings *set,
				PetscReal shear_modulus_si,PetscReal vpl,
				Vec x0,PetscReal t_init)
{
  struct med *medium = par->medium;
  struct flt *fault = par->fault;
  PetscInt i,rn = medium->rn;
  PetscReal larea,garea;
  PetscBool fd_ok;
  PetscFunctionBeginUser;
  uc->cat_enable    = set->cat_enable;
  uc->rup_enable    = set->rup_enable;
  uc->budget_enable = set->budget_enable;
  uc->shear_modulus = shear_modulus_si;
  uc->vpl           = vpl;
  /* rupture-front threshold: default to the event threshold if not set */
  uc->rupture_vth   = (set->rupture_vth > 0.0)?(set->rupture_vth):(uc->vel_event);
  uc->peakv_local   = 0.0;
  uc->onset_time    = t_init;
  uc->ev_open       = PETSC_FALSE;
  uc->ncat          = 0;
  uc->rup_armed     = PETSC_FALSE;
  uc->rup_done      = PETSC_FALSE;
  uc->snap_tau0 = uc->snap_slip0 = uc->rup_time = NULL;
  uc->cell_ruptured = NULL;
  uc->fout_catalog = uc->fout_budget = NULL;
  uc->cgrp_n = 0;
  uc->cgrp_fout = NULL; uc->cgrp_ncat = NULL; uc->cgrp_id = NULL;
  uc->cgrp_peak = uc->cgrp_t0 = uc->cgrp_t1 = NULL;
  uc->cg_lsum = uc->cg_gsum = uc->cg_lmx = uc->cg_gmx = NULL;
  uc->cg_lmn = uc->cg_gmn = NULL;
  /*
    The catalog and the rupture-time field are built on the SAME onset/arrest
    crossings that the event tracker (rsf_events.dat) already detects, so they
    require -track_events (on by default).  They do not re-detect events; they
    only add the per-event quantities that rsf_events.dat does not carry (the
    coseismic slip and stress drop from the onset-to-arrest state difference,
    the peak slip rate over the event, the ruptured area and seismic moment,
    and the rupture-time field).  If event tracking is off, disable them.
  */
  if((uc->cat_enable || uc->rup_enable) && (!uc->track_events)){
    HEADNODE
      fprintf(stderr,"rsf_init_catalog: WARNING: -rsf_catalog/-rsf_rupture_time need -track_events; disabling them\n");
    uc->cat_enable = uc->rup_enable = PETSC_FALSE;
  }
  if(uc->track_events && medium->rsf->fd && (uc->vel_event > medium->rsf->fd->vsw))
    HEADNODE
      fprintf(stderr,"rsf_init_catalog: WARNING: -vel_event %g m/s is above -fd_vsw %g m/s: an onset inside a dynamic phase is not logged; use -vel_event at or below -fd_vsw\n",
	      (double)uc->vel_event,(double)medium->rsf->fd->vsw);
  if(uc->cat_enable || uc->rup_enable){
    PetscCall(rsf_fd_track_rupture(par,uc->rupture_vth,&fd_ok));
    if(!fd_ok){
      HEADNODE
	fprintf(stderr,"rsf_init_catalog: WARNING: -rsf_catalog/-rsf_rupture_time do not see the 3-D dynamic phases of -fd_mode; disabling them\n");
      uc->cat_enable = uc->rup_enable = PETSC_FALSE;
    }
  }
  /* total patch area = sum over ALL patches of 4*l*w (l,w are half-lengths);
     summed locally then reduced so it is correct in parallel */
  larea = 0.0;
  for(i = medium->rs;i < medium->re;i++)
    larea += 4.0*fault[i].l*fault[i].w;
  PetscCallMPI(MPI_Allreduce(&larea,&garea,1,MPIU_REAL,MPI_SUM,PETSC_COMM_WORLD));
  uc->total_area = garea;
  /* per-cell rank-local scratch for the catalog and the rupture-time field */
  if(uc->cat_enable || uc->rup_enable){
    if(rn > 0){
      uc->cell_ruptured = (int *)      calloc((size_t)rn,sizeof(int));
      uc->rup_time      = (PetscReal *)malloc((size_t)rn*sizeof(PetscReal));
      if((!uc->cell_ruptured)||(!uc->rup_time)){
	fprintf(stderr,"rsf_init_catalog: per-cell scratch alloc failed (rn=%i)\n",(int)rn);
	exit(-1);
      }
      for(i=0;i < rn;i++)uc->rup_time[i] = -1.0; /* sentinel: never ruptured */
    }
    if(uc->cat_enable && (rn > 0)){
      uc->snap_tau0  = (PetscReal *)malloc((size_t)rn*sizeof(PetscReal));
      uc->snap_slip0 = (PetscReal *)malloc((size_t)rn*sizeof(PetscReal));
      if((!uc->snap_tau0)||(!uc->snap_slip0)){
	fprintf(stderr,"rsf_init_catalog: snapshot alloc failed (rn=%i)\n",(int)rn);
	exit(-1);
      }
    }
  }
  HEADNODE{
    if(uc->cat_enable){
      if(uc->restarted){
	/* continue the event numbering from the rows already in the file */
	FILE *fin = fopen(RSF_CATALOG_FILE,"r");
	if(fin){
	  char line[1024];
	  int nrow = 0;
	  while(fgets(line,sizeof(line),fin))
	    if((line[0] != '#') && (strspn(line," \t\r\n") < strlen(line)))
	      nrow++;
	  fclose(fin);
	  uc->ncat = nrow;
	}
      }
      uc->fout_catalog = myopen(RSF_CATALOG_FILE,(uc->restarted)?("a"):("w"));
      if(uc->restarted) fprintf(uc->fout_catalog,"# restarted\n");
      fprintf(uc->fout_catalog,
	      "# SEAS-style event catalog from rsf_solve; complements %s\n",RSF_EVENTS_FILE);
      fprintf(uc->fout_catalog,
	      "# same onset/arrest events as %s (needs -track_events); rows are per completed event\n", RSF_EVENTS_FILE);
      fprintf(uc->fout_catalog,
	      "# onset/arrest |v| threshold = %.3e m/s ; rupture-front |v| threshold = %.3e m/s\n",
	      uc->vel_event,uc->rupture_vth);
      fprintf(uc->fout_catalog,
	      "# stress drop = |tau_onset| - |tau_arrest| (positive = drop); slip enters as |dslip|; means are over ruptured cells\n");
      fprintf(uc->fout_catalog,
	      "# for 2D geometries, M0 and Mw are equivalent values assuming along-strike length = ruptured in-plane length\n");
      fprintf(uc->fout_catalog,
	      "# ev onset[yr] arrest[yr] duration[s] n_ruptured area_ruptured[m^2] mean_slip[m] max_slip[m] mean_drop[MPa] max_drop[MPa] peak_sliprate[m/s] M0[Nm] Mw\n");
    }
    if(uc->budget_enable){
      uc->fout_budget = myopen(RSF_SLIP_BUDGET_FILE,(uc->restarted)?("a"):("w"));
      if(uc->restarted) fprintf(uc->fout_budget,"# restarted\n");
      fprintf(uc->fout_budget,
	      "# long-term slip budget: on-fault area-integrated slip vs plate-rate reference\n");
      fprintf(uc->fout_budget,
	      "# total area = %.6e m^2 ; vpl = %.3e m/s\n",uc->total_area,uc->vpl);
      fprintf(uc->fout_budget,
	      "# time[yr] slip_integral[m*m^2] vpl_t_area[m*m^2] residual[m*m^2] residual_over_ref\n");
    }
    if(uc->cat_enable)
      fprintf(stderr,"rsf_init_catalog: event catalog on (rupture-front |v| = %.3e m/s)\n",uc->rupture_vth);
    if(uc->rup_enable)
      fprintf(stderr,"rsf_init_catalog: rupture-time field on (event 1, |v| = %.3e m/s)\n",uc->rupture_vth);
    if(uc->budget_enable)
      fprintf(stderr,"rsf_init_catalog: slip-budget diagnostic on\n");
  }
  /* split the catalog by fault group when the per group monitor is on.
     Not gated on HEADNODE: the reductions below are collective */
  if(uc->cat_enable)
    uc->cgrp_n = rsf_init_catalog_groups(uc);
  /*
    Seeded-start case: if the fault is already above the event threshold at
    t_init (e.g. the BP5 nucleation patch), there is no onset crossing for the
    first event, so open it here from the initial state and arm the rupture-time
    capture, so that event 1 is the seeded rupture, matching the benchmark.
  */
  if((uc->cat_enable || uc->rup_enable) && uc->slipping){
    const PetscScalar *x0a;
    PetscInt j,k;
    PetscCall(VecGetArrayRead(x0,&x0a));
    for(i = medium->rs, j=0, k=0; i < medium->re; i++, j+=medium->rsf->dim, k++){
      if(uc->snap_tau0) uc->snap_tau0[k]  = rsf_patch_shear_stress(x0a+j,medium->rsf);
      if(uc->snap_slip0)uc->snap_slip0[k] = x0a[j+3];
    }
    PetscCall(VecRestoreArrayRead(x0,&x0a));
    uc->ev_open    = PETSC_TRUE;
    uc->onset_time = t_init;
    uc->peakv_local = 0.0;
    if(uc->rup_enable)uc->rup_armed = PETSC_TRUE;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
  gather the event-1 rupture-time field to rank 0 in geometry order
  and write it, close the catalog/budget files, and free the per-cell
  scratch.  The gather uses a Vec with the interaction-matrix row
  layout (patch i owned by the rank whose [rs,re) contains it),
  scattered to rank 0, so the written order matches the geometry file.
*/
PetscErrorCode rsf_finalize_catalog(struct rsf_out_ctx *uc)
{
  struct med *medium = uc->par->medium;
  struct flt *fault = uc->par->fault;
  PetscFunctionBeginUser;
  if(uc->rup_enable){
    /* pack local rup_time into a row-layout Vec, gather to rank 0 */
    Vec rvec,rgath;VecScatter rsc;
    PetscInt i,k;PetscScalar *ra;
    PetscCall(VecCreate(PETSC_COMM_WORLD,&rvec));
    PetscCall(VecSetSizes(rvec,medium->rn,medium->nrflt));
    PetscCall(VecSetFromOptions(rvec));
    PetscCall(VecGetArray(rvec,&ra));
    for(k=0;k < medium->rn;k++)
      ra[k] = (uc->rup_time)?(uc->rup_time[k]):(-1.0);
    PetscCall(VecRestoreArray(rvec,&ra));
    PetscCall(VecScatterCreateToZero(rvec,&rsc,&rgath));
    PetscCall(VecScatterBegin(rsc,rvec,rgath,INSERT_VALUES,SCATTER_FORWARD));
    PetscCall(VecScatterEnd(  rsc,rvec,rgath,INSERT_VALUES,SCATTER_FORWARD));
    HEADNODE{
      const PetscScalar *g;
      FILE *out = myopen(RSF_RUPTURE_TIME_FILE,"w");
      int nrup=0;
      PetscReal t0=1e300;	/* initiation = earliest crossing */
      PetscCall(VecGetArrayRead(rgath,&g));
      for(i=0;i < medium->nrflt;i++)
	if(((PetscReal)g[i] >= 0.0) && ((PetscReal)g[i] < t0))t0 = (PetscReal)g[i];
      if(t0 > 1e299)t0 = 0.0;	/* no cell ruptured */
      fprintf(out,"# rupture-time field for event 1 (first tracked event)\n");
      fprintf(out,"# rupture-front |v| threshold = %.3e m/s ; t is seconds after initiation (earliest crossing)\n",
	      uc->rupture_vth);
      fprintf(out,"# ip xc[m] yc[m] zc[m] t_rupture[s] ruptured(1/0)\n");
      for(i=0;i < medium->nrflt;i++){
	PetscReal ta = (PetscReal)g[i];
	int rup = (ta >= 0.0)?(1):(0);
	PetscReal tr = rup?(ta - t0):(-1.0);
	if(rup)nrup++;
	fprintf(out,"%6i %14.6e %14.6e %14.6e %15.7e %2i\n",
		(int)i,fault[i].x[INT_X],fault[i].x[INT_Y],fault[i].x[INT_Z],tr,rup);
      }
      PetscCall(VecRestoreArrayRead(rgath,&g));
      fclose(out);
      fprintf(stderr,"rsf_finalize_catalog: wrote rupture-time field for event 1 (%i/%i cells ruptured)\n",
	      nrup,(int)medium->nrflt);
    }
    PetscCall(VecScatterDestroy(&rsc));
    PetscCall(VecDestroy(&rgath));
    PetscCall(VecDestroy(&rvec));
  }
  HEADNODE{
    if(uc->fout_catalog){
      fclose(uc->fout_catalog);
      fprintf(stderr,"rsf_finalize_catalog: wrote event catalog (%i completed events in total, including any before a restart)\n",uc->ncat);
    }
    if(uc->cgrp_fout){
      int ig;
      for(ig=0;ig < uc->cgrp_n;ig++){
	if(uc->cgrp_fout[ig]){
	  fprintf(stderr,"rsf_finalize_catalog: group %i ruptured in %i of %i events\n",
		  uc->cgrp_id[ig],(uc->cgrp_ncat)?(uc->cgrp_ncat[ig]):(0),uc->ncat);
	  fclose(uc->cgrp_fout[ig]);
	}
      }
      free(uc->cgrp_fout);uc->cgrp_fout = NULL;
    }
    if(uc->cgrp_ncat){free(uc->cgrp_ncat);uc->cgrp_ncat = NULL;}
    if(uc->fout_budget)fclose(uc->fout_budget);
  }
  if(uc->snap_tau0){free(uc->snap_tau0);uc->snap_tau0=NULL;}
  if(uc->snap_slip0){free(uc->snap_slip0);uc->snap_slip0=NULL;}
  if(uc->cell_ruptured){free(uc->cell_ruptured);uc->cell_ruptured=NULL;}
  /* the per group catalog scratch lives on every rank */
  if(uc->cgrp_id){free(uc->cgrp_id);uc->cgrp_id=NULL;}
  if(uc->cgrp_peak){free(uc->cgrp_peak);uc->cgrp_peak=NULL;}
  if(uc->cgrp_t0){free(uc->cgrp_t0);uc->cgrp_t0=NULL;}
  if(uc->cgrp_t1){free(uc->cgrp_t1);uc->cgrp_t1=NULL;}
  if(uc->cg_lsum){free(uc->cg_lsum);uc->cg_lsum=NULL;}
  if(uc->cg_gsum){free(uc->cg_gsum);uc->cg_gsum=NULL;}
  if(uc->cg_lmx){free(uc->cg_lmx);uc->cg_lmx=NULL;}
  if(uc->cg_gmx){free(uc->cg_gmx);uc->cg_gmx=NULL;}
  if(uc->cg_lmn){free(uc->cg_lmn);uc->cg_lmn=NULL;}
  if(uc->cg_gmn){free(uc->cg_gmn);uc->cg_gmn=NULL;}
  uc->cgrp_n = 0;
  if(uc->rup_time){free(uc->rup_time);uc->rup_time=NULL;}
  PetscFunctionReturn(PETSC_SUCCESS);
}



/* 
   monitoring function, cf. myMonitor in hmatrix_test/ode_solve_test.c:
   logs the global state summary (max slip velocity, mean slip, mean
   friction, normal stress extrema) when the relative or absolute
   change of the state vector since the last logged state exceeds the
   limits, or when more than dt_monitor has elapsed; also handles the
   periodic full-field output (stats line and velocity snapshots);
   unlike ode_solve_test.c the reference state is only updated on
   output, so the criteria decimate relative to accepted steps
*/
#define RSF_CKPT_MAGIC 20270101.0      /* psi and tau without f0 */
#define RSF_CKPT_MAGIC_FULL 20260726.0 /* full psi and tau, until 2027-01-01; can still be read */
#define RSF_CKPT_VERSION 1.0
#define RSF_CKPT_NMETA 16

/* write a checkpoint: a 16-entry metadata vector followed by the full
   solution vector, PETSc binary, crash-safe via write-to-tmp-and-rename;
   the previous checkpoint is kept as <file>.prev */
PetscErrorCode rsf_write_checkpoint(TS ts, Vec X, struct rsf_out_ctx *uc)
{
  Vec meta;
  PetscViewer viewer;
  PetscReal t,dt;
  PetscInt step;
  PetscMPIInt rank;
  char tmpf[350],prevf[350];
  PetscFunctionBegin;
  PetscCall(TSGetTime(ts,&t));
  PetscCall(TSGetTimeStep(ts,&dt));
  PetscCall(TSGetStepNumber(ts,&step));
  step += uc->step_offset;	/* absolute step, continuous across restarts */
  PetscCall(VecCreate(PETSC_COMM_WORLD,&meta));
  PetscCall(VecSetSizes(meta,PETSC_DECIDE,RSF_CKPT_NMETA));
  PetscCall(VecSetFromOptions(meta));
  PetscCall(VecSet(meta,0.0));
  PetscCall(VecSetValue(meta,0,RSF_CKPT_MAGIC,INSERT_VALUES));
  PetscCall(VecSetValue(meta,1,RSF_CKPT_VERSION,INSERT_VALUES));
  PetscCall(VecSetValue(meta,2,(PetscScalar)uc->par->medium->nrflt,INSERT_VALUES));
  PetscCall(VecSetValue(meta,3,(PetscScalar)uc->ckpt_dim,INSERT_VALUES));
  PetscCall(VecSetValue(meta,4,(PetscScalar)uc->ckpt_slip_mode,INSERT_VALUES));
  PetscCall(VecSetValue(meta,5,(PetscScalar)uc->ckpt_law,INSERT_VALUES));
  PetscCall(VecSetValue(meta,6,(PetscScalar)step,INSERT_VALUES));
  PetscCall(VecSetValue(meta,7,(PetscScalar)t,INSERT_VALUES));
  PetscCall(VecSetValue(meta,8,(PetscScalar)dt,INSERT_VALUES));
  /* visco-elastic memory states (rsf_ve.c): slots 9/10 flag the VE
     block appended after X; 0 for elastic runs, so pre-VE
     checkpoints stay compatible */
  PetscCall(VecSetValue(meta,9,(PetscScalar)uc->par->medium->rsf->ve_np,INSERT_VALUES));
  PetscCall(VecSetValue(meta,10,(PetscScalar)uc->par->medium->rsf->ve_t0,INSERT_VALUES));
  /* slot 11: second (normal-traction) VE memory family present?  0 in
     every checkpoint written before that family existed, so old
     checkpoints keep loading unchanged */
  PetscCall(VecSetValue(meta,11,(PetscScalar)((uc->par->medium->rsf->ve_normal)?(1):(0)),INSERT_VALUES));
  /* slot 12: dynamic phases so far (-fd_mode), so that a restarted run goes on with the numbers of
     the fd_phase_* files instead of overwriting them; 0 in older checkpoints */
  PetscCall(VecSetValue(meta,12,(PetscScalar)((uc->par->medium->rsf->fd)?(((struct fd_vars *)uc->par->medium->rsf->fd)->nphase):(0)),INSERT_VALUES));
  /* slot 13: f0, which psi and tau in X do not contain; 0 in older checkpoints, which hold the full values */
  PetscCall(VecSetValue(meta,13,(PetscScalar)uc->par->medium->rsf->f0,INSERT_VALUES));
  PetscCall(VecAssemblyBegin(meta));
  PetscCall(VecAssemblyEnd(meta));
  snprintf(tmpf,sizeof(tmpf),"%s.tmp",uc->ckpt_file);
  snprintf(prevf,sizeof(prevf),"%s.prev",uc->ckpt_file);
  PetscCall(PetscViewerBinaryOpen(PETSC_COMM_WORLD,tmpf,FILE_MODE_WRITE,&viewer));
  PetscCall(VecView(meta,viewer));
  PetscCall(VecView(X,viewer));
  if(uc->par->medium->rsf->ve_np > 0){
    PetscInt p;
    for(p=0;p < uc->par->medium->rsf->ve_np;p++)
      PetscCall(VecView(uc->par->medium->rsf->ve_h[p],viewer));
    if(uc->par->medium->rsf->ve_normal)
      for(p=0;p < uc->par->medium->rsf->ve_np;p++)
	PetscCall(VecView(uc->par->medium->rsf->ve_hn[p],viewer));
    PetscCall(VecView(uc->par->medium->rsf->ve_slip_prev,viewer));
  }
  PetscCall(PetscViewerDestroy(&viewer));
  PetscCall(VecDestroy(&meta));
  PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD,&rank));
  if(rank == 0){
    char tmpi[360],maini[360];
    rename(uc->ckpt_file,prevf);	/* ok to fail on the first write */
    snprintf(tmpi,sizeof(tmpi),"%s.info",tmpf);
    snprintf(maini,sizeof(maini),"%s.info",uc->ckpt_file);
    rename(tmpi,maini);			/* PETSc viewer companion file */
    if(rename(tmpf,uc->ckpt_file) != 0)
      fprintf(stderr,"rsf_write_checkpoint: WARNING: rename to %s failed\n",uc->ckpt_file);
    else
      fprintf(stderr,"rsf_write_checkpoint: step %012ld t %12.5e yr dt %.3e s -> %s\n",
	      (long)step,(double)t/SEC_PER_YEAR,(double)dt,uc->ckpt_file);
  }
  PetscCallMPI(MPI_Barrier(PETSC_COMM_WORLD));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* load a checkpoint into the (already created, correctly sized)
   solution vector; validates patch count and dim, warns on law or
   slip-mode differences; returns time, dt, and step */
PetscErrorCode rsf_read_checkpoint(const char *file, Vec X, struct rsf_out_ctx *uc,
				   PetscReal *t, PetscReal *dt, PetscInt *step)
{
  Vec meta;
  PetscViewer viewer;
  const PetscScalar *mv;
  Vec mseq;
  VecScatter scat;
  PetscReal magic,df0;
  PetscScalar *x;
  PetscInt nrflt,dim,slip_mode,law,i,j;
  struct med *medium;
  PetscFunctionBegin;
  medium = uc->par->medium;
  PetscCall(VecCreate(PETSC_COMM_WORLD,&meta));
  PetscCall(VecSetSizes(meta,PETSC_DECIDE,RSF_CKPT_NMETA));
  PetscCall(VecSetFromOptions(meta));
  PetscCall(PetscViewerBinaryOpen(PETSC_COMM_WORLD,file,FILE_MODE_READ,&viewer));
  PetscCall(VecLoad(meta,viewer));
  /* every rank needs the metadata */
  PetscCall(VecScatterCreateToAll(meta,&scat,&mseq));
  PetscCall(VecScatterBegin(scat,meta,mseq,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecScatterEnd(scat,meta,mseq,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecGetArrayRead(mseq,&mv));
  magic = (PetscReal)mv[0];
  nrflt = (PetscInt)mv[2];
  dim = (PetscInt)mv[3];
  slip_mode = (PetscInt)mv[4];
  law = (PetscInt)mv[5];
  *step = (PetscInt)mv[6];
  *t = (PetscReal)mv[7];
  *dt = (PetscReal)mv[8];
  {				/* VE block flags, 0 in elastic checkpoints */
    PetscInt cnp = (PetscInt)mv[9];
    struct rsf_vars *rsf = medium->rsf;
    if(cnp != rsf->ve_np)
      SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
	      "rsf_read_checkpoint: checkpoint has %ld VE memory terms, run has %ld (elastic and VE runs cannot restart from each other)",
	      (long)cnp,(long)rsf->ve_np);
    if(rsf->ve_np > 0)
      rsf->ve_t0 = (PetscReal)mv[10];
    {				/* normal-family flag (slot 11) */
      PetscInt cnrm = (PetscInt)mv[11];
      PetscInt rnrm = (rsf->ve_normal)?(1):(0);
      if(cnrm != rnrm)
	SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
		"rsf_read_checkpoint: checkpoint %s a normal-traction VE memory family, run %s one",
		(cnrm)?("has"):("has no"),(rnrm)?("has"):("has no"));
    }
  }
  if(medium->rsf->fd)
    ((struct fd_vars *)medium->rsf->fd)->nphase = (PetscInt)mv[12];
  df0 = (PetscReal)mv[13] - medium->rsf->f0;
  PetscCall(VecRestoreArrayRead(mseq,&mv));
  PetscCall(VecScatterDestroy(&scat));
  PetscCall(VecDestroy(&mseq));
  PetscCall(VecDestroy(&meta));
  if((magic != RSF_CKPT_MAGIC) && (magic != RSF_CKPT_MAGIC_FULL))
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_FILE_UNEXPECTED,
	    "rsf_read_checkpoint: %s is not an rsf_solve checkpoint",file);
  if(nrflt != uc->par->medium->nrflt)
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
	    "rsf_read_checkpoint: checkpoint has %ld patches, geometry has %i",
	    (long)nrflt,uc->par->medium->nrflt);
  if(dim != uc->ckpt_dim)
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
	    "rsf_read_checkpoint: checkpoint dim %ld, run dim %ld",
	    (long)dim,(long)uc->ckpt_dim);
  HEADNODE{
    if(slip_mode != uc->ckpt_slip_mode)
      fprintf(stderr,"rsf_read_checkpoint: WARNING: checkpoint slip mode %ld, run %ld\n",
	      (long)slip_mode,(long)uc->ckpt_slip_mode);
    if(law != uc->ckpt_law)
      fprintf(stderr,"rsf_read_checkpoint: WARNING: checkpoint state law %ld, run %ld\n",
	      (long)law,(long)uc->ckpt_law);
  }
  PetscCall(VecLoad(X,viewer));
  if(df0 != 0.0){		/* written with f0 in psi and tau, or with another f0 */
    PetscCall(VecGetArray(X,&x));
    for(i = medium->rs, j = 0;i < medium->re;i++, j += medium->rsf->dim){
      x[j]   += df0;
      x[j+1] += df0*x[j+2];
      if(medium->rsf->two_state)
	x[j+4] += df0;
    }
    PetscCall(VecRestoreArray(X,&x));
  }
  if(medium->rsf->ve_np > 0){	/* the VE memory block after X */
    PetscInt p;
    for(p=0;p < medium->rsf->ve_np;p++)
      PetscCall(VecLoad(medium->rsf->ve_h[p],viewer));
    if(medium->rsf->ve_normal)
      for(p=0;p < medium->rsf->ve_np;p++)
	PetscCall(VecLoad(medium->rsf->ve_hn[p],viewer));
    PetscCall(VecLoad(medium->rsf->ve_slip_prev,viewer));
  }
  PetscCall(PetscViewerDestroy(&viewer));
  HEADNODE
    fprintf(stderr,"rsf_read_checkpoint: restarting from %s: step %ld t %.8e s (%.4f yr) dt %.3e s%s\n",
	    file,(long)*step,(double)*t,(double)(*t)/SEC_PER_YEAR,(double)*dt,
	    (medium->rsf->ve_np > 0)?(" (with VE memory states)"):(""));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
   write a checkpoint if one is due at this (absolute) step: every
   -rsf_checkpoint_every steps, or once -rsf_checkpoint_wall seconds of
   wall clock have passed since the last one, but never while an event is
   in progress (deferred to the first step after the arrest).

   The wall clock is read on rank 0 only and the decision broadcast:
   with each rank testing its own clock, ranks could decide differently
   on the same step, and those that entered the collective checkpoint
   write waited forever for the others (16-rank runs hung this way, with
   some ranks in rsf_write_checkpoint and the rest in the monitor's
   VecNorm).  All other inputs to the decision (step, uc->slipping, the
   pending flag) are the same on all ranks.
*/
/*
   maximum slip rate over all cells for state X (all ranks get the value)
*/
static PetscErrorCode rsf_global_max_slip_rate(Vec X,struct rsf_out_ctx *uc,PetscReal *gv)
{
  const PetscScalar *xa;
  PetscInt ii;
  PetscInt jj;
  PetscReal vv;
  PetscReal d1;
  PetscReal d2;
  PetscReal d3;
  PetscReal lv;
  struct med *medium;
  struct rsf_vars *rsfv;
  struct flt *fltv;
  PetscFunctionBeginUser;
  medium = uc->par->medium;
  rsfv = medium->rsf;
  fltv = uc->par->fault;
  lv = 0.0;
  PetscCall(VecGetArrayRead(X,&xa));
  for(ii=medium->rs,jj=0;ii < medium->re;ii++,jj += rsfv->dim){
    vv = fabs(vel_from_rsf(xa[jj+1],xa[jj+2],xa[jj],fltv[ii].mu_sa,rsfv->v0,&d1,&d2,&d3,medium));
    if(vv > lv)
      lv = vv;
  }
  PetscCall(VecRestoreArrayRead(X,&xa));
  PetscCallMPI(MPI_Allreduce(&lv,gv,1,MPIU_REAL,MPI_MAX,PETSC_COMM_WORLD));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* write a checkpoint if the step count or the wall clock (decided on rank 0) says so */
static PetscErrorCode rsf_checkpoint_if_due(TS ts,PetscInt step,Vec X,struct rsf_out_ctx *uc)
{
  PetscBool do_ck;
  PetscBool in_event;
  PetscReal gv;
  PetscLogDouble now;
  PetscMPIInt rank;
  int wall_due;
  PetscFunctionBeginUser;
  do_ck = PETSC_FALSE;
  if((uc->ckpt_every > 0) && (step > uc->ckpt_step0 + uc->step_offset) &&
     (step % uc->ckpt_every == 0))
    do_ck = PETSC_TRUE;
  if((!do_ck) && (uc->ckpt_wall > 0.0) && (step > uc->ckpt_step0 + uc->step_offset)){
    PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD,&rank));
    wall_due = 0;
    if(rank == 0){
      PetscCall(PetscTime(&now));
      if(now - uc->ckpt_last_wtime > (PetscLogDouble)uc->ckpt_wall)
        wall_due = 1;
    }
    PetscCallMPI(MPI_Bcast(&wall_due,1,MPI_INT,0,PETSC_COMM_WORLD));
    if(wall_due)
      do_ck = PETSC_TRUE;
  }
  /* no checkpoints mid-event: defer to the first step after the arrest.
     Whether an event is in progress is decided from the current maximum
     slip rate (above -vel_event), not from the event tracker's flag,
     which flips at every detected threshold crossing: when a crossing
     was missed, the flag stayed set through the interseismic period and
     every checkpoint was deferred (large two-state runs ran for days
     without one).
     A restart from a mid-event checkpoint cannot rebuild the per-event
     tracker state (which cells have ruptured, the onset snapshots), so
     that event would be lost from the catalog or mis-logged. */
  if(do_ck || (uc->ckpt_pending && (step > uc->ckpt_step0 + uc->step_offset))){
    PetscCall(rsf_global_max_slip_rate(X,uc,&gv));
    in_event = (gv > uc->vel_event)?(PETSC_TRUE):(PETSC_FALSE);
    if(do_ck && in_event){
      uc->ckpt_pending = PETSC_TRUE;
      do_ck = PETSC_FALSE;
    }else if(uc->ckpt_pending && (!in_event)){
      uc->ckpt_pending = PETSC_FALSE;
      do_ck = PETSC_TRUE;
    }
  }
  if(do_ck){
    PetscCall(rsf_write_checkpoint(ts,X,uc));
    PetscCall(PetscTime(&uc->ckpt_last_wtime));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* TS monitor, called after every accepted step: checkpoint, event statistics, monitor line, field and group output */
PetscErrorCode rsf_TS_Monitor(TS ts,PetscInt step,PetscReal time,Vec X,void *ptr)
{
  const PetscScalar *x;
  struct med *medium;struct flt *fault;
  struct rsf_out_ctx *uc;
  Vec DX;
  PetscInt i,j;
  PetscBool bail;
  int ig;
  PetscInt kk;
  PetscReal v,lsum[MGRP_NSUM],gsum[MGRP_NSUM],lminmax[3],gminmax[3],dt,d1,d2,d3,dx_norm,x_norm;
  struct rsf_vars *rsf;
  PetscFunctionBeginUser;
  /* PETSc's step counter restarts at 0 on a restart; the absolute step
     (monitor column, checkpoint cadence, field-frame cadence) is
     step + step_offset.  Interpolated calls carry a negative step and
     are tested on the raw value below. */
  if(step >= 0)
    step += ((struct rsf_out_ctx *)ptr)->step_offset;
  PetscCall(rsf_checkpoint_if_due(ts,step,X,(struct rsf_out_ctx *)ptr));
  uc = (struct rsf_out_ctx *)ptr;
  medium = uc->par->medium;
  rsf = medium->rsf;
  fault = uc->par->fault;
  if(step < 0)	      /* negative indicates an interpolated solution */
    PetscFunctionReturn(PETSC_SUCCESS);
  /*
    while an event is in progress (uc->slipping), sample every
    accepted step to build the per-cell peak slip rate, the ruptured
    mask, and (for event 1) the rupture-time field.  This runs OUTSIDE
    the change-triggered monitor gate below, so it uses the solver's
    own step density, which collapses through the coseismic phase and
    therefore resolves the rupture front well.  It reads the state
    only and never touches the integrator.
  */
  if((uc->cat_enable || uc->rup_enable) && uc->slipping){
    const PetscScalar *xt;
    PetscInt k;
    PetscReal vv,d1t,d2t,d3t;
    PetscCall(VecGetArrayRead(X,&xt));
    for(i = medium->rs, j=0, k=0; i < medium->re; i++, j+=rsf->dim, k++){
      vv = fabs(vel_from_rsf(xt[j+1],xt[j+2],xt[j],fault[i].mu_sa,rsf->v0,&d1t,&d2t,&d3t,medium));
      if(vv > uc->peakv_local)uc->peakv_local = vv;
      if(uc->cgrp_n > 0){	/* same running peak, per group */
	int igc = uc->mgrp_map[k];
	if(vv > uc->cgrp_peak[igc])uc->cgrp_peak[igc] = vv;
      }
      if(vv >= uc->rupture_vth){
	if(uc->cell_ruptured)uc->cell_ruptured[k] = 1;
	if(uc->cgrp_n > 0){	/* when this group first and last ruptured */
	  int igc = uc->mgrp_map[k];
	  if(uc->cgrp_t0[igc] < 0.0)uc->cgrp_t0[igc] = time;
	  uc->cgrp_t1[igc] = time;
	}
	/* first crossing time for event 1 only (absolute; referenced to the
	   earliest crossing, i.e. the initiation time, when written) */
	if(uc->rup_enable && uc->rup_armed && (!uc->rup_done) &&
	   uc->rup_time && (uc->rup_time[k] < 0.0))
	  uc->rup_time[k] = time;
      }
    }
    PetscCall(VecRestoreArrayRead(X,&xt));
  }
  if(uc->nstat > 0){
    /* SEAS-style per-station time series: dense while |v| exceeds
       stat_vdense, else every stat_dt of model time */
    const PetscScalar *xs_;
    PetscInt is_,ks_,js_;
    PetscReal vv_,d1_,d2_,d3_,l10th_,bloc_;
    PetscCall(VecGetArrayRead(X,&xs_));
    for(is_=0;is_ < uc->nstat;is_++){
      if(!uc->stat_f[is_])continue;	/* not owned by this rank */
      ks_ = uc->stat_cell[is_] - medium->rs;
      js_ = ks_*rsf->dim;
      vv_ = vel_from_rsf(xs_[js_+1],xs_[js_+2],xs_[js_],
			 fault[uc->stat_cell[is_]].mu_sa,rsf->v0,
			 &d1_,&d2_,&d3_,medium);
      if(((time - uc->stat_last[is_]) >= uc->stat_dt) ||
	 (fabs(vv_) > uc->stat_vdense)){
	bloc_ = fault[uc->stat_cell[is_]].mu_db;
	if(bloc_ != 0.0)
	  l10th_ = log10(rsf->dc/rsf->v0) +
	    ((rsf->two_state) ? (xs_[js_] - xs_[js_+4]) : (xs_[js_]))/
	    (bloc_*2.302585092994046);
	else
	  l10th_ = 0.0;
	fprintf(uc->stat_f[is_],"%22.14e %15.8e %12.6f %15.8e %15.8e %12.6f\n",
		(double)time,(double)xs_[js_+3],
		(double)log10(fabs(vv_) + 1e-300),
		(double)(rsf_patch_shear_stress(xs_+js_,rsf)/1e6),(double)(xs_[js_+2]/1e6),
		(double)l10th_);
	fflush(uc->stat_f[is_]);
	uc->stat_last[is_] = time;
      }
    }
    PetscCall(VecRestoreArrayRead(X,&xs_));
  }
  if(uc->series_enable)  /* collective: every rank enters */
    PetscCall(rsf_series_monitor(uc,ts,time,X));
  if(time >= uc->monitor_tmin){
    /* change since the last logged state */
    PetscCall(VecNorm(X,NORM_2,&x_norm));
    PetscCall(VecDuplicate(X,&DX));
    PetscCall(VecWAXPY(DX,-1.0,X,uc->Xold)); /* dx = x_old - x */
    PetscCall(VecNorm(DX,NORM_2,&dx_norm));
    PetscCall(VecDestroy(&DX));
    bail = PETSC_FALSE;
    if((x_norm > 1e-15) && (dx_norm/x_norm > uc->rdx_monitor))
      bail = PETSC_TRUE;
    if((uc->adx_monitor > 0) && (dx_norm > uc->adx_monitor))
      bail = PETSC_TRUE;
    if(fabs(time - uc->old_time) > uc->dt_monitor)
      bail = PETSC_TRUE;
    if(bail){
      PetscCall(TSGetTimeStep(ts,&dt));
      PetscCall(VecGetArrayRead(X,&x));
      lsum[0]=lsum[1]=lsum[2]=0.0;
      lminmax[0] = -1e30;		/* max |v| */
      lminmax[1] = -1e30;		/* max sigma */
      lminmax[2] = -1e30;		/* -min sigma */
      for(ig=0;ig < uc->mgrp_n;ig++){ /* same, per fault group */
	uc->mgrp_lsum[MGRP_NSUM*ig]   = uc->mgrp_lsum[MGRP_NSUM*ig+1] =
	  uc->mgrp_lsum[MGRP_NSUM*ig+2] = 0.0;
	uc->mgrp_lmx[3*ig] = uc->mgrp_lmx[3*ig+1] = uc->mgrp_lmx[3*ig+2] = -1e30;
      }
      for (i = medium->rs, j=0, kk=0; i < medium->re; i++, j+=rsf->dim, kk++) {
	v = vel_from_rsf(x[j+1],x[j+2],x[j],fault[i].mu_sa,rsf->v0,&d1,&d2,&d3,medium);
	v = fabs(v);
	if(v > lminmax[0])lminmax[0] = v;
	if( x[j+2] > lminmax[1])lminmax[1] =  x[j+2];
	if(-x[j+2] > lminmax[2])lminmax[2] = -x[j+2];
	lsum[0] += x[j+3];		/* slip */
	lsum[1] += x[j+1]/x[j+2] + rsf->f0; /* mu */
	lsum[2] += v;			/* |v|, the mean companion to max|v| */
	if(uc->mgrp_n > 0){		/* and into this patch's group */
	  ig = uc->mgrp_map[kk];
	  if(v > uc->mgrp_lmx[3*ig])uc->mgrp_lmx[3*ig] = v;
	  if( x[j+2] > uc->mgrp_lmx[3*ig+1])uc->mgrp_lmx[3*ig+1] =  x[j+2];
	  if(-x[j+2] > uc->mgrp_lmx[3*ig+2])uc->mgrp_lmx[3*ig+2] = -x[j+2];
	  uc->mgrp_lsum[MGRP_NSUM*ig]   += x[j+3];
	  uc->mgrp_lsum[MGRP_NSUM*ig+1] += x[j+1]/x[j+2] + rsf->f0;
	  uc->mgrp_lsum[MGRP_NSUM*ig+2] += v;
	}
      }
      PetscCall(VecRestoreArrayRead(X,&x));
      PetscCall(rsf_count_floor(uc,X,time));
      PetscCallMPI(MPI_Reduce(lsum,gsum,MGRP_NSUM,MPIU_REAL,MPI_SUM,0,PETSC_COMM_WORLD));
      PetscCallMPI(MPI_Reduce(lminmax,gminmax,3,MPIU_REAL,MPI_MAX,0,PETSC_COMM_WORLD));
      if(uc->mgrp_n > 0){
	PetscCallMPI(MPI_Reduce(uc->mgrp_lsum,uc->mgrp_gsum,MGRP_NSUM*uc->mgrp_n,MPIU_REAL,MPI_SUM,0,PETSC_COMM_WORLD));
	PetscCallMPI(MPI_Reduce(uc->mgrp_lmx, uc->mgrp_gmx, 3*uc->mgrp_n,MPIU_REAL,MPI_MAX,0,PETSC_COMM_WORLD));
      }
      if((medium->comm_rank == 0) && uc->fout_monitor){
	fprintf(uc->fout_monitor,"%9i %20.8e %17.10f %15.8e %12.7f %15.8e %10.6f %15.8e %15.8e %12.7f\n",
		(int)step,time,time/SEC_PER_YEAR,dt,
		log10(gminmax[0]),gsum[0]/(PetscReal)medium->nrflt,
		gsum[1]/(PetscReal)medium->nrflt,
		gminmax[1],-gminmax[2],
		/* column 10 is appended, so 1 to 9 keep their meaning and
		   mean|v| can be read as $NF.  the mean shear stress is not
		   written separately: it is controlled by mu, which is
		   already column 7 */
		log10((gsum[2]/(PetscReal)medium->nrflt > 1e-300)?
		      (gsum[2]/(PetscReal)medium->nrflt):(1e-300)));
	fflush(uc->fout_monitor); /* so a long run does not look dead: the file is
				     otherwise buffered and appears empty while running */
      }
      if((medium->comm_rank == 0) && (uc->mgrp_n > 0) && uc->mgrp_fout){
	for(ig=0;ig < uc->mgrp_n;ig++){
	  if(!uc->mgrp_fout[ig])
	    continue;
	  fprintf(uc->mgrp_fout[ig],"%9i %20.8e %17.10f %15.8e %12.7f %15.8e %10.6f %15.8e %15.8e %12.7f\n",
		  (int)step,time,time/SEC_PER_YEAR,dt,
		  log10((uc->mgrp_gmx[3*ig] > 1e-300)?(uc->mgrp_gmx[3*ig]):(1e-300)),
		  uc->mgrp_gsum[MGRP_NSUM*ig]/(PetscReal)uc->mgrp_np[ig],
		  uc->mgrp_gsum[MGRP_NSUM*ig+1]/(PetscReal)uc->mgrp_np[ig],
		  uc->mgrp_gmx[3*ig+1],-uc->mgrp_gmx[3*ig+2],
		  log10((uc->mgrp_gsum[MGRP_NSUM*ig+2]/(PetscReal)uc->mgrp_np[ig] > 1e-300)?
			(uc->mgrp_gsum[MGRP_NSUM*ig+2]/(PetscReal)uc->mgrp_np[ig]):(1e-300)));
	  fflush(uc->mgrp_fout[ig]);
	}
      }
      /* store last logged state */
      uc->old_time = time;
      PetscCall(VecCopy(X,uc->Xold));
    }
  }
  /* 
     periodic full-field output (stats line and, less frequently,
     velocity snapshots); the decision is identical on all ranks
     and the scatter is collective
  */
  if(time >= uc->next_print_time){
    while(uc->next_print_time <= time) /* may cross several intervals in one step */
      uc->next_print_time += medium->print_interval;
    PetscCall(VecScatterBegin(uc->gather,X,uc->gathered,INSERT_VALUES,SCATTER_FORWARD));
    PetscCall(VecScatterEnd(uc->gather,X,uc->gathered,INSERT_VALUES,SCATTER_FORWARD));
    HEADNODE{
      PetscScalar *values;
      PetscReal sum[3],du1,du2,du3;
      PetscReal slip_integral=0.0;	/* slip budget: sum area_i*slip_i */
      FILE *fout2;
      char vel_file[STRLEN];
      int n = medium->nrflt,ierr2;
      PetscCall(VecGetArray(uc->gathered,&values));
      for(sum[2]=0.,i=0,j=0;i < n;i++,j += rsf->dim){
	fault[i].s[STRIKE] = rsf_patch_shear_stress(values+j,rsf); /* shear stress */
	fault[i].s[NORMAL] = values[j+2]; /* normal stress */
	/* the rate-and-state solve carries ONE slip component (rsf->dim = 4:
	   psi,tau,sigma,slip), and rsf->slip_mode says whether it is strike or
	   dip. vel_from_rsf returns that component, so store it in the matching
	   slot rather than always in u[STRIKE], which would mislabel a dip-slip
	   run for anything downstream reading fault[].u */
	fault[i].u[rsf->slip_mode] =
	  vel_from_rsf(values[j+1],values[j+2],values[j],fault[i].mu_sa,
		       rsf->v0,&du1,&du2,&du3,medium);
	sum[2] += values[j+3];				     /* slip */
	if(uc->budget_enable)
	  slip_integral += 4.0*fault[i].l*fault[i].w*values[j+3]; /* area*slip */
      }
      if(uc->budget_enable && uc->fout_budget){
	PetscReal ref = uc->vpl*time*uc->total_area; /* cumulative slip*area at plate rate */
	PetscReal resid = slip_integral - ref;
	fprintf(uc->fout_budget,"%.8f %.8e %.8e %.8e %.6e\n",
		time/SEC_PER_YEAR,slip_integral,ref,resid,(ref!=0.0)?(resid/ref):(0.0));
      }
      if(time - medium->slip_line_time > medium->slip_line_dt){
	if(!uc->field_out){
	  ierr2 = system("mkdir -p tmp_rsf");
	  if(ierr2)
	    fprintf(stderr,"rsf_TS_Monitor: WARNING: error making tmp_rsf output directory\n");
	}
	snprintf(vel_file,STRLEN,"tmp_rsf/vel-%012.5e-%06i-gmt",time/SEC_PER_YEAR,uc->field_out);
	fout2 = myopen(vel_file,"w");
	if(fout2){
	  for(i=0;i < n;i++)
	    print_patch_geometry_and_bc(i,fault,PSXYZ_STRIKE_DISP_OUT_MODE,time,FALSE,fout2,FALSE,&du1);
	  fclose(fout2);
	}
	uc->field_out++;
	medium->slip_line_time = time;
      }
      PetscCall(VecRestoreArray(uc->gathered,&values));
    }
  }
  /*
     compact per-fault slip-rate field frame on a fixed accepted-step
     cadence, independent of the time-based stats gather above.  The
     scatter is collective so every rank enters; only rank 0 writes.
     One binary per group holds xyz2grd-ready (along_strike, down_dip,
     log10|v|) float triples.  Reads the state only, never the
     integrator, so it cannot perturb the trajectory
  */
  if(uc->field_enable && (uc->field_step_interval > 0) &&
     ((step % uc->field_step_interval) == 0) && (time >= uc->field_tmin)){
    PetscScalar *fvals;
    PetscCall(VecScatterBegin(uc->gather,X,uc->gathered,INSERT_VALUES,SCATTER_FORWARD));
    PetscCall(VecScatterEnd(  uc->gather,X,uc->gathered,INSERT_VALUES,SCATTER_FORWARD));
    HEADNODE{
      PetscReal du1,du2,du3,vmax=0.0,vmin=1e30,vsum=0.0,vsqsum=0.0,ssum=0.0,vmean,vstd;
      int k,ip,nf = medium->nrflt;
      PetscCall(VecGetArray(uc->gathered,&fvals));
      for(ip=0;ip < nf;ip++){
	PetscReal vabs,vv = vel_from_rsf(fvals[ip*rsf->dim+1],fvals[ip*rsf->dim+2],
					 fvals[ip*rsf->dim+0],fault[ip].mu_sa,rsf->v0,
					 &du1,&du2,&du3,medium);
	uc->vbuf[ip] = (double)vv;
	/* statistics are on the slip SPEED |v|: vel_from_rsf is signed (the sinh
	   regularization admits v < 0), and a signed mean or max would not be a
	   meaningful summary of how fast the fault is going.  This is the single
	   solved slip component, whose direction is rsf->slip_mode; if the solve
	   is ever generalized to carry strike and dip simultaneously, the speed
	   here becomes sqrt(v_strike^2 + v_dip^2) */
	vabs = fabs(vv);
	if(vabs > vmax)vmax = vabs;
	if(vabs < vmin)vmin = vabs;
	vsum   += vabs;
	vsqsum += vabs*vabs;
	ssum   += fvals[ip*rsf->dim+3];	/* slip */
      }
      vmean = (nf > 0)?(vsum/(PetscReal)nf):(0.0);
      vstd  = (nf > 1)?(sqrt(fabs((PetscReal)nf*vsqsum - vsum*vsum)/
			     ((PetscReal)nf*(PetscReal)(nf-1)))):(0.0);
      for(ig=0;ig < uc->ngroup;ig++){
	struct rsf_group_grid *g = uc->groups+ig;
	char ffile[STRLEN];FILE *fb;
	if(g->np < 1)
	  continue;
	for(k=0;k < g->np;k++){
	  double vv = fabs(uc->vbuf[g->idx[k]]);
	  if(vv < 1e-30)vv = 1e-30;
	  g->buf[3*k+0] = (float)g->xs[k];
	  g->buf[3*k+1] = (float)g->ys[k];
	  g->buf[3*k+2] = (float)log10(vv);
	}
	snprintf(ffile,STRLEN,"tmp_rsf/rsf_vel.g%03d.%06i.bin",g->id,uc->field_frame);
	fb = myopen(ffile,"wb");
	if(fb){
	  fwrite(g->buf,sizeof(float),(size_t)3*(size_t)g->np,fb);
	  fclose(fb);
	}
	if(uc->field_stress){
	  /* shear-stress frame, (x, y, tau[MPa]) triples, same layout;
	     tau is the |tau| stress component the solve carries (state
	     slot 1), i.e. the resolved shear stress in the slip mode */
	  for(k=0;k < g->np;k++){
	    g->buf[3*k+0] = (float)g->xs[k];
	    g->buf[3*k+1] = (float)g->ys[k];
	    g->buf[3*k+2] = (float)(fvals[g->idx[k]*rsf->dim+1]/1e6);
	  }
	  snprintf(ffile,STRLEN,"tmp_rsf/rsf_tau.g%03d.%06i.bin",g->id,uc->field_frame);
	  fb = myopen(ffile,"wb");
	  if(fb){
	    fwrite(g->buf,sizeof(float),(size_t)3*(size_t)g->np,fb);
	    fclose(fb);
	  }
	}
	if(uc->field_slip){
	  /* signed slip frame, (x, y, slip[m]) triples (state slot 3);
	     float32 keeps ~7 digits, ample for slip histories, and the
	     off-fault reconstruction uses slip DIFFERENCES over frames */
	  for(k=0;k < g->np;k++){
	    g->buf[3*k+0] = (float)g->xs[k];
	    g->buf[3*k+1] = (float)g->ys[k];
	    g->buf[3*k+2] = (float)(fvals[g->idx[k]*rsf->dim+3]);
	  }
	  snprintf(ffile,STRLEN,"tmp_rsf/rsf_slip.g%03d.%06i.bin",g->id,uc->field_frame);
	  fb = myopen(ffile,"wb");
	  if(fb){
	    fwrite(g->buf,sizeof(float),(size_t)3*(size_t)g->np,fb);
	    fclose(fb);
	  }
	}
      }
      if(uc->fout_field_times){
	fprintf(uc->fout_field_times,"%6i %9i %.8f %.8e %.6f %14.6e %14.6e %14.6e %14.6e\n",
		uc->field_frame,(int)step,time/SEC_PER_YEAR,time,
		log10((vmax>0.0)?(vmax):(1e-30)),
		vmean,vstd,(vmin<1e30)?(vmin):(0.0),
		(nf>0)?(ssum/(PetscReal)nf):(0.0));
	fflush(uc->fout_field_times);
      }
      PetscCall(VecRestoreArray(uc->gathered,&fvals));
      uc->field_frame++;
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
  The normal-stress floor (-sigma_floor with -calc_sigma_dot): the number of elements at or below it,
  at each monitor output; a warning when it exceeds the largest number seen so far
*/
static PetscErrorCode rsf_count_floor(struct rsf_out_ctx *uc,Vec X,PetscReal time)
{
  const PetscScalar *x;
  struct med *medium;
  struct rsf_vars *rsf;
  PetscInt i,j;
  int nl,ng;
  PetscFunctionBeginUser;
  medium = uc->par->medium;
  rsf = medium->rsf;
  if((!rsf->calc_sigma_dot) || (rsf->sigma_floor <= 0.0))
    PetscFunctionReturn(PETSC_SUCCESS);
  nl = 0;
  PetscCall(VecGetArrayRead(X,&x));
  for(i = medium->rs, j = 0;i < medium->re;i++, j += rsf->dim)
    if(x[j+2] <= rsf->sigma_floor*(1.0 + 1e-9))
      nl++;
  PetscCall(VecRestoreArrayRead(X,&x));
  PetscCallMPI(MPI_Allreduce(&nl,&ng,1,MPI_INT,MPI_SUM,PETSC_COMM_WORLD));
  if(ng > rsf->nfloor_qd){
    rsf->nfloor_qd = ng;
    PetscCall(PetscPrintf(PETSC_COMM_WORLD,"rsf_solve: WARNING: normal stress at the floor (-sigma_floor %g MPa) on %d elements at t %.6f yr\n",
			  (double)(rsf->sigma_floor/1e6),ng,(double)(time/SEC_PER_YEAR)));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
  Run the fully dynamic phase (rsf_fd.c) and keep the slip-rate tracker in step with it.
  A dynamic phase usually ends the event: the slip rate falls below the arrest threshold
  (vel_event times vel_event_hyst) inside the phase, a crossing that the TS event detection
  never sees, since the phase replaces the solution. Without this, uc->slipping stayed set
  through the interseismic period, and the next event's rise through the arrest threshold was
  logged as the arrest of the previous event (PD13 at 500 m, fd_plan.md M10, 2026-11-17).
  After the phase, if the tracker is still in an event and the peak rate is below the arrest
  threshold, the arrest is logged here at the phase's end time, and the catalog row closed.
*/
PetscErrorCode rsf_track_after_phase(TS ts,struct rsf_out_ctx *uc,Vec X)
{
  const PetscScalar *x;
  struct med *medium;
  struct flt *fault;
  struct rsf_vars *rsf;
  PetscInt i,j;
  struct fd_vars *fd;
  PetscReal tn,v,lsum[2],gsum[2],lvmax,gvmax,d1,d2,d3;
  int igc;
  PetscFunctionBeginUser;
  if((!uc->track_events) || (!uc->slipping))
    PetscFunctionReturn(PETSC_SUCCESS);
  medium = uc->par->medium;
  fault = uc->par->fault;
  rsf = medium->rsf;
  fd = rsf->fd;
  PetscCall(TSGetTime(ts,&tn));
  /* what the step monitor collects for the catalog and the rupture times, but inside the phase, where it is not called */
  if((uc->cat_enable || uc->rup_enable) && uc->ev_open && fd && fd->ph_vpk)
    for(i = medium->rs, j = 0;i < medium->re;i++, j++){
      if(fd->ph_vpk[i] > uc->peakv_local)
	uc->peakv_local = fd->ph_vpk[i];
      igc = (uc->cgrp_n > 0)?(uc->mgrp_map[j]):(-1);
      if((igc >= 0) && (fd->ph_vpk[i] > uc->cgrp_peak[igc]))
	uc->cgrp_peak[igc] = fd->ph_vpk[i];
      if(fd->ph_t0[i] < 0.0)
	continue;		/* did not rupture */
      if(uc->cell_ruptured)
	uc->cell_ruptured[j] = 1;
      if(igc >= 0){
	if((uc->cgrp_t0[igc] < 0.0) || (fd->ph_t0[i] < uc->cgrp_t0[igc]))
	  uc->cgrp_t0[igc] = fd->ph_t0[i];
	if(fd->ph_t1[i] > uc->cgrp_t1[igc])
	  uc->cgrp_t1[igc] = fd->ph_t1[i];
      }
      if(uc->rup_enable && uc->rup_armed && (!uc->rup_done) && uc->rup_time && (uc->rup_time[j] < 0.0))
	uc->rup_time[j] = fd->ph_t0[i];
    }
  lsum[0] = lsum[1] = 0.0;
  lvmax = 0.0;
  PetscCall(VecGetArrayRead(X,&x));
  for(i = medium->rs, j = 0;i < medium->re;i++, j += rsf->dim){
    v = fabs(vel_from_rsf(x[j+1],x[j+2],x[j],fault[i].mu_sa,rsf->v0,&d1,&d2,&d3,medium));
    if(v > lvmax)
      lvmax = v;
    lsum[0] += x[j+3];
    lsum[1] += x[j+1]/x[j+2] + rsf->f0;
  }
  PetscCall(VecRestoreArrayRead(X,&x));
  PetscCallMPI(MPI_Allreduce(&lvmax,&gvmax,1,MPIU_REAL,MPI_MAX,PETSC_COMM_WORLD));
  if(gvmax >= uc->vel_event*uc->vel_event_hyst)
    PetscFunctionReturn(PETSC_SUCCESS);		/* still in the event: QD sees the arrest */
  uc->slipping = PETSC_FALSE;
  PetscCallMPI(MPI_Reduce(lsum,gsum,2,MPIU_REAL,MPI_SUM,0,PETSC_COMM_WORLD));
  if(tn >= uc->event_tmin){
    uc->nevent++;
    if((medium->comm_rank == 0) && uc->fout_event){
      fprintf(uc->fout_event,"%20.8e %17.10f %2i %12.7f %15.8e %10.6f\n",
	      tn,tn/SEC_PER_YEAR,-1,
	      log10((gvmax > 1e-300)?(gvmax):(1e-300)),
	      gsum[0]/(PetscReal)medium->nrflt,gsum[1]/(PetscReal)medium->nrflt);
      fflush(uc->fout_event);
    }
  }
  if((uc->cat_enable || uc->rup_enable) && uc->ev_open)
    PetscCall(rsf_finalize_event(uc,tn,X));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* a dynamic phase, then what it did for the event statistics */
static PetscErrorCode rsf_phase_then_track(TS ts,struct rsf_out_ctx *uc,PetscReal t,Vec X)
{
  PetscFunctionBeginUser;
  PetscCall(rsf_fd_postevent(ts,uc->par,t,X));
  PetscCall(rsf_track_after_phase(ts,uc,X));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* 
   log the event, cf. myPostEventFunction in ode_solve_test.c: write
   time, onset/arrest flag, and the global state summary
*/
PetscErrorCode rsf_post_event(TS ts,PetscInt nevents,PetscInt event_list[],
			      PetscReal t,Vec X,PetscBool forwardsolve,void *ctx)
{
  const PetscScalar *x;
  struct rsf_out_ctx *uc;
  struct med *medium;struct flt *fault;
  struct rsf_vars *rsf;
  PetscInt i,j;
  PetscReal v,lsum[2],gsum[2],lvmax,gvmax,d1,d2,d3;
  PetscBool fd_fired = PETSC_FALSE, vel_fired = PETSC_FALSE;
  PetscFunctionBeginUser;
  uc = (struct rsf_out_ctx *)ctx;
  medium = uc->par->medium;fault = uc->par->fault;
  rsf = medium->rsf;
  /* fully dynamic switch (rsf_fd.c): run the dynamic phase, which replaces
     the solution and advances the TS clock; the slip-rate tracker below is
     then evaluated on the post-phase state only if it fired as well */
  if(uc->fd_event_index >= 0){
    for(i = 0;i < nevents;i++){
      if(event_list[i] == uc->fd_event_index) fd_fired = PETSC_TRUE;
      if(event_list[i] == uc->vel_event_index) vel_fired = PETSC_TRUE;
    }
    if(!vel_fired){
      if(fd_fired)
	PetscCall(rsf_phase_then_track(ts,uc,t,X));
      PetscFunctionReturn(PETSC_SUCCESS);
    }
    /* both fired: the tracker logs and captures the pre-phase state below,
       the phase runs at the end */
  }
  uc->slipping = (uc->slipping)?(PETSC_FALSE):(PETSC_TRUE); /* threshold crossed */
  if(t >= uc->event_tmin){
    lsum[0]=lsum[1]=0.0;lvmax = 0.0;
    PetscCall(VecGetArrayRead(X,&x));
    for (i = medium->rs, j=0; i < medium->re; i++, j+=rsf->dim) {
      v = fabs(vel_from_rsf(x[j+1],x[j+2],x[j],fault[i].mu_sa,rsf->v0,&d1,&d2,&d3,medium));
      if(v > lvmax)lvmax = v;
      lsum[0] += x[j+3];	/* slip */
      lsum[1] += x[j+1]/x[j+2] + rsf->f0; /* mu */
    }
    PetscCall(VecRestoreArrayRead(X,&x));
    PetscCallMPI(MPI_Allreduce(&lvmax,&gvmax,1,MPIU_REAL,MPI_MAX,PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Reduce(lsum,gsum,2,MPIU_REAL,MPI_SUM,0,PETSC_COMM_WORLD));
    uc->nevent++;
    if((medium->comm_rank == 0) && uc->fout_event){
      fprintf(uc->fout_event,"%20.8e %17.10f %2i %12.7f %15.8e %10.6f\n",
	      t,t/SEC_PER_YEAR,(uc->slipping)?(1):(-1),
	      log10((gvmax > 1e-300)?(gvmax):(1e-300)),
	      gsum[0]/(PetscReal)medium->nrflt,gsum[1]/(PetscReal)medium->nrflt);
      fflush(uc->fout_event);
    }
  }
  /*
    catalog capture, on the SAME crossing this event handler just
    logged to rsf_events.dat.  After the toggle above, uc->slipping ==
    TRUE means this crossing is an onset, FALSE means an arrest.
    Snapshots are captured on onset and differenced on arrest; the
    reduces are collective so all ranks enter.  This runs regardless
    of event_tmin so onset/arrest stay paired; only the written
    catalog row is gated by event_tmin.
  */
  if(uc->cat_enable || uc->rup_enable){
    const PetscScalar *xc;
    PetscInt ii,jj,kk;
    if(uc->slipping){
      /* ONSET: snapshot tau,slip; reset the per-event trackers */
      PetscCall(VecGetArrayRead(X,&xc));
      for(ii=medium->rs,jj=0,kk=0; ii<medium->re; ii++,jj+=rsf->dim,kk++){
	if(uc->snap_tau0) uc->snap_tau0[kk]  = rsf_patch_shear_stress(xc+jj,rsf);
	if(uc->snap_slip0)uc->snap_slip0[kk] = xc[jj+3];
	if(uc->cell_ruptured)uc->cell_ruptured[kk] = 0;
      }
      PetscCall(VecRestoreArrayRead(X,&xc));
      for(kk=0;kk < (PetscInt)uc->cgrp_n;kk++){
	uc->cgrp_peak[kk] = 0.0;
	uc->cgrp_t0[kk] = uc->cgrp_t1[kk] = -1.0;
      }
      uc->ev_open     = PETSC_TRUE;
      uc->onset_time  = t;
      uc->peakv_local = 0.0;
      if(uc->rup_enable && (!uc->rup_done) && (!uc->rup_armed))
	uc->rup_armed = PETSC_TRUE; /* arm the rupture-time field for event 1 */
    }else if(uc->ev_open){
      /* ARREST: close the event out and write its catalog row */
      PetscCall(rsf_finalize_event(uc,t,X));
    }
  }
  if(fd_fired)			/* fully dynamic phase on the state the tracker just logged */
    PetscCall(rsf_phase_then_track(ts,uc,t,X));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
  Close out an event and write its catalog row: coseismic slip and stress drop
  summed over the cells that reached rupture_vth between onset and arrest.  t_arr
  is the model time of the arrest that ended the event and X the solution there.
  Collective: all ranks must enter.
*/
PetscErrorCode rsf_finalize_event(struct rsf_out_ctx *uc,PetscReal t_arr,Vec X)
{
  const PetscScalar *xc;
  struct med *medium;struct flt *fault;struct rsf_vars *rsf;
  PetscInt ii,jj,kk;
  int igc,ngc;
  PetscReal lred[7],gred[7],lmx[2],gmx[2],gpeak,gcnt;
  PetscFunctionBeginUser;
  medium = uc->par->medium;fault = uc->par->fault;rsf = medium->rsf;
  if(!uc->ev_open)
    PetscFunctionReturn(PETSC_SUCCESS);
  /* lred: 0 sum |dslip|, 1 sum drop, 2 count, 3 area, 4 moment,
     5 2D per-unit-thickness moment [Nm/m], 6 2D ruptured in-plane
     length [m].  Slip enters through its absolute value and the
     stress drop through the change of |tau|, so both slip senses
     (e.g. backslip-loaded normal faulting with negative rates)
     yield positive moment and drop; without this, negative-sense
     events produced M0 < 0 and the Mw guard value of -99 */
  lred[0]=lred[1]=lred[2]=lred[3]=lred[4]=lred[5]=lred[6]=0.0;
  lmx[0]=lmx[1]=0.0;		/* max |dslip|, max drop */
  /* the same accumulators, per fault group: sums 0-6 as in lred, maxima
     0 max |dslip|, 1 max drop, 2 peak |v|, 3 last rupture time, and a
     single minimum, the first rupture time.  Groups that never reached
     rupture_vth stay at zero count and get no row */
  ngc = uc->cgrp_n;
  for(igc=0;igc < ngc;igc++){
    uc->cg_lsum[7*igc+0]=uc->cg_lsum[7*igc+1]=uc->cg_lsum[7*igc+2]=0.0;
    uc->cg_lsum[7*igc+3]=uc->cg_lsum[7*igc+4]=0.0;
    uc->cg_lsum[7*igc+5]=uc->cg_lsum[7*igc+6]=0.0;
    uc->cg_lmx[4*igc+0]=uc->cg_lmx[4*igc+1]=0.0;
    uc->cg_lmx[4*igc+2]=uc->cgrp_peak[igc];
    uc->cg_lmx[4*igc+3]=uc->cgrp_t1[igc];
    uc->cg_lmn[igc]=(uc->cgrp_t0[igc] < 0.0)?(1e300):(uc->cgrp_t0[igc]);
  }
  PetscCall(VecGetArrayRead(X,&xc));
  for(ii=medium->rs,jj=0,kk=0; ii<medium->re; ii++,jj+=rsf->dim,kk++){
    if(uc->cell_ruptured && uc->cell_ruptured[kk]){
      PetscReal dslip = fabs(xc[jj+3] - (uc->snap_slip0?uc->snap_slip0[kk]:0.0));
      PetscReal ddrop = fabs(uc->snap_tau0?uc->snap_tau0[kk]:0.0) - fabs(rsf_patch_shear_stress(xc+jj,rsf));
      PetscReal area  = 4.0*fault[ii].l*fault[ii].w;
      lred[0]+=dslip; lred[1]+=ddrop; lred[2]+=1.0; lred[3]+=area;
      lred[4]+=uc->shear_modulus*area*dslip;
      if((fault[ii].type == TWO_DIM_SEGMENT_PLANE_STRAIN)||
	 (fault[ii].type == TWO_DIM_SEGMENT_PLANE_STRESS)||
	 (fault[ii].type == TWO_DIM_HALFPLANE_PLANE_STRAIN)){
	lred[5]+=uc->shear_modulus*2.0*fault[ii].l*dslip;
	lred[6]+=2.0*fault[ii].l;
      }
      if(dslip > lmx[0])lmx[0]=dslip;
      if(ddrop > lmx[1])lmx[1]=ddrop;
      if(ngc > 0){
	igc = uc->mgrp_map[kk];
	uc->cg_lsum[7*igc+0]+=dslip; uc->cg_lsum[7*igc+1]+=ddrop;
	uc->cg_lsum[7*igc+2]+=1.0;   uc->cg_lsum[7*igc+3]+=area;
	uc->cg_lsum[7*igc+4]+=uc->shear_modulus*area*dslip;
	if((fault[ii].type == TWO_DIM_SEGMENT_PLANE_STRAIN)||
	   (fault[ii].type == TWO_DIM_SEGMENT_PLANE_STRESS)||
	   (fault[ii].type == TWO_DIM_HALFPLANE_PLANE_STRAIN)){
	  uc->cg_lsum[7*igc+5]+=uc->shear_modulus*2.0*fault[ii].l*dslip;
	  uc->cg_lsum[7*igc+6]+=2.0*fault[ii].l;
	}
	if(dslip > uc->cg_lmx[4*igc+0])uc->cg_lmx[4*igc+0]=dslip;
	if(ddrop > uc->cg_lmx[4*igc+1])uc->cg_lmx[4*igc+1]=ddrop;
      }
    }
  }
  PetscCall(VecRestoreArrayRead(X,&xc));
  /* global ruptured-cell count on every rank, so the real-event decision below is
     identical on all ranks (the collective reductions and the rup_done flag must
     stay consistent across ranks) */
  PetscCallMPI(MPI_Allreduce(&lred[2],&gcnt,1,MPIU_REAL,MPI_SUM,PETSC_COMM_WORLD));
  /* a bracket where no cell reached rupture_vth (gcnt == 0) is afterslip or a
     sub-threshold transient, not a rupture: skip it.  rupture_vth is the
     definition of rupture, so gcnt == 0 is not an event. */
  if(gcnt > 0.0){
    PetscCallMPI(MPI_Reduce(lred,gred,7,MPIU_REAL,MPI_SUM,0,PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Reduce(lmx,gmx,2,MPIU_REAL,MPI_MAX,0,PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Reduce(&uc->peakv_local,&gpeak,1,MPIU_REAL,MPI_MAX,0,PETSC_COMM_WORLD));
    if((medium->comm_rank == 0) && uc->fout_catalog && (t_arr >= uc->event_tmin)){
      PetscReal mean_slip = gred[0]/gcnt;
      PetscReal mean_drop = gred[1]/gcnt;
      PetscReal M0        = gred[4];
      PetscReal Mw;
      if(gred[6] > 0.0){
	/* 2D geometry: the physical quantity is the per-unit-thickness
	   moment gred[5] [Nm/m]; for an equivalent magnitude assume an
	   along-strike dimension equal to the ruptured in-plane length
	   (aspect ratio one), a common convention for 2D cycle models.
	   The M0 column then carries this equivalent moment [Nm] */
	M0 = gred[5]*gred[6];
      }
      Mw = mwfromm0(M0);
      uc->ncat++;
      fprintf(uc->fout_catalog,
	      "%5i %17.10f %17.10f %13.6e %8i %14.6e %13.6e %13.6e %12.6e %12.6e %13.6e %13.6e %8.4f\n",
	      uc->ncat,uc->onset_time/SEC_PER_YEAR,t_arr/SEC_PER_YEAR,t_arr-uc->onset_time,
	      (int)gcnt,gred[3],mean_slip,gmx[0],mean_drop/1e6,gmx[1]/1e6,gpeak,M0,Mw);
      fflush(uc->fout_catalog);
    }
    /* per group rows for the same event.  ncat was just incremented on
       rank 0 for a written row; when the row was suppressed by
       event_tmin the group rows are suppressed with it, so the two
       files stay joinable on the event index */
    if(ngc > 0){
      PetscCallMPI(MPI_Reduce(uc->cg_lsum,uc->cg_gsum,7*ngc,MPIU_REAL,MPI_SUM,0,PETSC_COMM_WORLD));
      PetscCallMPI(MPI_Reduce(uc->cg_lmx, uc->cg_gmx, 4*ngc,MPIU_REAL,MPI_MAX,0,PETSC_COMM_WORLD));
      PetscCallMPI(MPI_Reduce(uc->cg_lmn, uc->cg_gmn, ngc,  MPIU_REAL,MPI_MIN,0,PETSC_COMM_WORLD));
      if((medium->comm_rank == 0) && uc->cgrp_fout && uc->fout_catalog &&
	 (t_arr >= uc->event_tmin)){
	for(igc=0;igc < ngc;igc++){
	  PetscReal gc = uc->cg_gsum[7*igc+2];
	  PetscReal M0g,Mwg,t0g,t1g;
	  if((gc <= 0.0) || (!uc->cgrp_fout[igc]))
	    continue;		/* this group did not rupture in this event */
	  M0g = uc->cg_gsum[7*igc+4];
	  if(uc->cg_gsum[7*igc+6] > 0.0)
	    M0g = uc->cg_gsum[7*igc+5]*uc->cg_gsum[7*igc+6];
	  Mwg = mwfromm0(M0g);
	  t0g = (uc->cg_gmn[igc] > 1e299)?(uc->onset_time):(uc->cg_gmn[igc]);
	  t1g = (uc->cg_gmx[4*igc+3] < 0.0)?(t_arr):(uc->cg_gmx[4*igc+3]);
	  uc->cgrp_ncat[igc]++;
	  fprintf(uc->cgrp_fout[igc],
		  "%5i %17.10f %17.10f %17.10f %17.10f %8i %14.6e %13.6e %13.6e %12.6e %12.6e %13.6e %13.6e %8.4f\n",
		  uc->ncat,uc->onset_time/SEC_PER_YEAR,t_arr/SEC_PER_YEAR,
		  t0g/SEC_PER_YEAR,t1g/SEC_PER_YEAR,(int)gc,
		  uc->cg_gsum[7*igc+3],uc->cg_gsum[7*igc+0]/gc,uc->cg_gmx[4*igc+0],
		  uc->cg_gsum[7*igc+1]/gc/1e6,uc->cg_gmx[4*igc+1]/1e6,
		  uc->cg_gmx[4*igc+2],M0g,Mwg);
	  fflush(uc->cgrp_fout[igc]);
	}
      }
    }
    /* the rupture-time field is for the first real rupture; freeze it here */
    if(uc->rup_enable && uc->rup_armed && (!uc->rup_done))
      uc->rup_done = PETSC_TRUE;
  }
  uc->ev_open = PETSC_FALSE;
  PetscFunctionReturn(PETSC_SUCCESS);
}
/*
   write one group's static geometry.  If the patches form a single
   regular grid the header carries a ready GMT -R/-I that xyz2grd can
   use directly; otherwise grid the field frames with surface or
   nearneighbor instead.  Columns are documented in the header line
*/
void rsf_write_group_geometry(const struct rsf_group_grid *g,struct flt *fault,
				     double sigma0,const char *fname)
{
  FILE *out;int k;
  if(g->np < 1)
    return;
  out=myopen(fname,"w");
  if(!out){
    fprintf(stderr,"rsf_write_group_geometry: cannot open %s for writing\n",fname);
    return;
  }
  fprintf(out,"# rsf_solve static fault geometry, group %d, %d patches, written once\n",g->id,g->np);
  if(g->regular){
    fprintf(out,"# grid regular nx %d ny %d\n",g->nx,g->ny);
    fprintf(out,"# gmt_region -R%.10g/%.10g/%.10g/%.10g\n",
	    g->xmin-0.5*g->dx,g->xmax+0.5*g->dx,g->ymin-0.5*g->dy,g->ymax+0.5*g->dy);
    fprintf(out,"# gmt_inc -I%.10g/%.10g\n",g->dx,g->dy);
  }else{
    fprintf(out,"# grid irregular (grid the field frames with surface or nearneighbor)\n");
    fprintf(out,"# gmt_region -R%.10g/%.10g/%.10g/%.10g\n",g->xmin,g->xmax,g->ymin,g->ymax);
  }
  fprintf(out,"# col: ip along_strike[m] down_dip[m] xc[m] yc[m] zc[m] strike[deg] dip[deg] half_len[m] half_wid[m] area[m^2] group a b sigma0[Pa]\n");
  for(k=0;k<g->np;k++){
    int ip=g->idx[k];
    fprintf(out,"%6d %14.6e %14.6e %14.6e %14.6e %14.6e %8.3f %8.3f %12.5e %12.5e %12.5e %5d %12.6e %12.6e %12.6e\n",
	    ip,g->xs[k],g->ys[k],
	    fault[ip].x[INT_X],fault[ip].x[INT_Y],fault[ip].x[INT_Z],
	    fault[ip].strike,fault[ip].dip,
	    fault[ip].l,fault[ip].w,fault[ip].area,
	    fault[ip].group,fault[ip].mu_sa,fault[ip].mu_db,sigma0);
  }
  fclose(out);
}
/*
   small comparison helper and a robust estimate of the smallest
   positive coordinate spacing, used to guess the GMT grid increment
*/
static int rsf_dcmp(const void *a,const void *b)
{
  double d = *(const double *)a - *(const double *)b;
  return (d<0.0)?(-1):((d>0.0)?(1):(0));
}
static double rsf_min_pos_spacing(const double *v,int n)
{
  double *c,m=1e30;int i;
  if(n < 2)return 0.0;
  c=(double *)malloc((size_t)n*sizeof(double));
  if(!c)return 0.0;
  for(i=0;i<n;i++)c[i]=v[i];
  qsort(c,(size_t)n,sizeof(double),rsf_dcmp);
  for(i=1;i<n;i++){
    double d=c[i]-c[i-1];
    if((d>1e-6)&&(d<m))m=d;	/* 1e-6 m tolerance ignores numerical duplicates */
  }
  free(c);
  return (m<1e30)?(m):(0.0);
}
/*
   along-strike and down-dip coordinates [m] of every patch in a group,
   projected onto the strike and dip unit vectors of the group's first
   patch and shifted so the minima are zero, plus an estimate of the
   grid increment, extent, and whether the patches form a single
   regular grid (so the GMT -R/-I in the header can be used directly)
*/
static void rsf_group_coords(struct med *medium,struct flt *fault,struct rsf_group_grid *g)
{
  int k,l,ref,nlev;
  double ts[3],td[3],xmin=1e30,xmax=-1e30,arctot;
  double *pdip,*lev,*cx,*cy,*cz;
  int *lidx,*lcnt;
  (void)medium;
  if(g->np < 1)
    return;
  ref=g->idx[0];
  for(k=0;k<3;k++){
    ts[k]=(double)fault[ref].t_strike[k];
    td[k]=(double)fault[ref].t_dip[k];
  }
  pdip=(double *)malloc((size_t)g->np*sizeof(double));
  lidx=(int *)   malloc((size_t)g->np*sizeof(int));
  /* along-strike coordinate: projection onto the reference strike axis. This is
     regular as long as the strike is constant, which holds for a fault that
     bends only in dip. The dip-axis projection pdip is used only to identify and
     order the down-dip rows below, not as the coordinate itself. */
  for(k=0;k<g->np;k++){
    int ip=g->idx[k];
    g->xs[k]=fault[ip].x[INT_X]*ts[INT_X]+fault[ip].x[INT_Y]*ts[INT_Y]+fault[ip].x[INT_Z]*ts[INT_Z];
    pdip[k]=fault[ip].x[INT_X]*td[INT_X]+fault[ip].x[INT_Y]*td[INT_Y]+fault[ip].x[INT_Z]*td[INT_Z];
    if(g->xs[k]<xmin)xmin=g->xs[k];
  }
  for(k=0;k<g->np;k++){
    g->xs[k]-=xmin;
    if(g->xs[k]>xmax)xmax=g->xs[k];
  }
  g->xmin=0.0;g->xmax=xmax;
  g->dx=rsf_min_pos_spacing(g->xs,g->np);
  g->nx=(g->dx>0.0)?((int)floor(xmax/g->dx+0.5)+1):(0);
  /*
    down-dip coordinate: the old code projected every patch onto the dip axis of
    the reference patch, which is only correct for a planar (constant-dip) fault.
    On a listric fault the dip changes down dip, so that projection compresses
    the deeper rows unevenly and the grid is (wrongly) flagged irregular. Here
    the down-dip rows are identified by their dip-axis projection (constant
    within a row), ordered, and the coordinate is set to the true arc length
    along the fault (cumulative centroid-to-centroid distance), laid out on a
    uniform down-dip increment so the grid is exactly regular. For a planar fault
    this reduces to the original behavior.
  */
  {
    double tol,*sp;
    sp=(double *)malloc((size_t)g->np*sizeof(double));
    for(k=0;k<g->np;k++)sp[k]=pdip[k];
    qsort(sp,(size_t)g->np,sizeof(double),rsf_dcmp);	/* ascending */
    tol=rsf_min_pos_spacing(pdip,g->np)*0.25;		/* below one row gap */
    if(tol<=0.0)tol=1e-3;
    lev=(double *)malloc((size_t)g->np*sizeof(double));
    nlev=0;
    for(k=0;k<g->np;k++)
      if((nlev==0)||(sp[k]-lev[nlev-1]>tol))lev[nlev++]=sp[k];
    cx=(double *)calloc((size_t)nlev,sizeof(double));
    cy=(double *)calloc((size_t)nlev,sizeof(double));
    cz=(double *)calloc((size_t)nlev,sizeof(double));
    lcnt=(int *)calloc((size_t)nlev,sizeof(int));
    for(k=0;k<g->np;k++){
      int ip=g->idx[k],best=0;
      double bd=fabs(pdip[k]-lev[0]);
      for(l=1;l<nlev;l++){
	double d=fabs(pdip[k]-lev[l]);
	if(d<bd){bd=d;best=l;}
      }
      lidx[k]=best;
      cx[best]+=fault[ip].x[INT_X];cy[best]+=fault[ip].x[INT_Y];cz[best]+=fault[ip].x[INT_Z];
      lcnt[best]++;
    }
    for(l=0;l<nlev;l++)
      if(lcnt[l]>0){cx[l]/=lcnt[l];cy[l]/=lcnt[l];cz[l]/=lcnt[l];}
    arctot=0.0;
    for(l=1;l<nlev;l++){
      double ddx=cx[l]-cx[l-1],ddy=cy[l]-cy[l-1],ddz=cz[l]-cz[l-1];
      arctot+=sqrt(ddx*ddx+ddy*ddy+ddz*ddz);
    }
    g->dy=(nlev>1)?(arctot/(double)(nlev-1)):(0.0);
    /* reference the down-dip coordinate to the shallow (surface) end: index 0
       from the sort above is the deepest row (smallest up-dip projection), so
       flip it here.  down_dip then increases with depth from 0 at the surface,
       which is what the plotting script's positive-down y axis expects, so cross
       sections come out with the surface at the top */
    for(k=0;k<g->np;k++)g->ys[k]=(double)((nlev-1)-lidx[k])*g->dy;
    g->ymin=0.0;g->ymax=(nlev>1)?(arctot):(0.0);
    g->ny=nlev;
    free(sp);free(lev);free(cx);free(cy);free(cz);free(lcnt);
  }
  g->regular=((g->nx>0)&&(g->ny>0)&&(g->nx*g->ny==g->np));
  free(pdip);free(lidx);
}
/*
  collect the distinct fault groups, gather each group's patch indices
  (geometry order), and compute its on-fault coordinates and grid.
  Returns the number of groups and sets *pg; rank 0 only
*/
int rsf_build_groups(struct med *medium,struct flt *fault,struct rsf_group_grid **pg)
{
  int i,j,n=medium->nrflt,ng=0;
  int *gid;
  struct rsf_group_grid *g;
  *pg=NULL;
  if(n < 1)
    return 0;
  gid=(int *)malloc((size_t)n*sizeof(int));
  if(!gid)
    return 0;
  for(i=0;i<n;i++){		/* distinct group ids, first-seen order */
    int id=fault[i].group,found=0;
    for(j=0;j<ng;j++)
      if(gid[j]==id){found=1;break;}
    if(!found)
      gid[ng++]=id;
  }
  g=(struct rsf_group_grid *)calloc((size_t)ng,sizeof(struct rsf_group_grid));
  if(!g){free(gid);return 0;}
  for(j=0;j<ng;j++){
    int np=0,k=0;
    g[j].id=gid[j];
    for(i=0;i<n;i++)
      if(fault[i].group==gid[j])np++;
    g[j].np=np;
    g[j].idx=(int    *)malloc((size_t)np*sizeof(int));
    g[j].xs =(double *)malloc((size_t)np*sizeof(double));
    g[j].ys =(double *)malloc((size_t)np*sizeof(double));
    g[j].buf=(float  *)malloc((size_t)3*(size_t)np*sizeof(float));
    if((!g[j].idx)||(!g[j].xs)||(!g[j].ys)||(!g[j].buf)){
      fprintf(stderr,"rsf_build_groups: alloc failed for group %d (%d patches)\n",gid[j],np);
      g[j].np=0;		/* leave empty so the writer skips it */
      continue;
    }
    for(i=0;i<n;i++)
      if(fault[i].group==gid[j])g[j].idx[k++]=i;
    rsf_group_coords(medium,fault,g+j);
  }
  free(gid);
  *pg=g;
  return ng;
}
/* free the group grids */
void rsf_free_groups(struct rsf_group_grid *g,int ng)
{
  int j;
  if(!g)
    return;
  for(j=0;j<ng;j++){
    if(g[j].idx)free(g[j].idx);
    if(g[j].xs)free(g[j].xs);
    if(g[j].ys)free(g[j].ys);
    if(g[j].buf)free(g[j].buf);
  }
  free(g);
}
#endif
