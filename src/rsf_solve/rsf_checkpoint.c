/*
   checkpoint and restart of rsf_solve (-rsf_checkpoint, -rsf_checkpoint_wall, -rsf_restart)

   A restarted run with the same program, options, and number of ranks goes on bit by bit
   as the run would have without the stop. The solution vector, time, and time step do not
   suffice for that; the file also holds

   - the last right-hand side: Runge-Kutta methods whose last stage is the first of the next
     step (3bs, 5dp) go on with it, and the one computed anew differs in the last digits
   - for -fd_mode: the slip rates of the last accepted steps, from which a dynamic phase takes
     its history, and the switching threshold (-fd_reentry)
   - when and where each output was last written; text files are cut back to their length at
     the checkpoint, so that no rows appear twice

   No checkpoint is written while a slip event is in progress, or while PETSc locates a
   threshold crossing or still has a time step stored from one, as that state cannot be
   saved; the checkpoint follows at the first step where this is over, and after each
   dynamic phase. A dynamic phase itself cannot be interrupted.

   File (PETSc binary): metadata (RSF_CKPT_NMETA values), solution vector, visco-elastic
   memory states if any, then the block for exact restarts (rsf_write_extra, since
   2027-01-02). Files without that block can be read, the restart is then close but not exact;
   programs from before that date ignore the block.
*/
#include <stdint.h>
#include <unistd.h>
#include "interact.h"
#include "properties.h"
#ifdef USE_PETSC
#include "petsc_prototypes.h"
#include "rsf.h"
#include "fd.h"
#define RSF_CKPT_MAGIC 20270101.0      /* psi and tau without f0 */
#define RSF_CKPT_MAGIC_FULL 20260726.0 /* full psi and tau, until 2027-01-01; can still be read */
#define RSF_CKPT_VERSION 1.0
#define RSF_CKPT_NMETA 16
#define RSF_CKPT_NREAL 8	/* numbers in the block for exact restarts, see rsf_write_extra */
#define RSF_CKPT_NINT 12

/* open a text output file (rank 0). After a restart it is continued: rows written after the
   checkpoint are removed if the checkpoint knows the length of the file at that time */
FILE *rsf_open_output(struct rsf_out_ctx *uc,const char *name)
{
  FILE *f;
  int i;
  if(uc->restarted){
    for(i = 0;i < uc->ckpt_nfile_read;i++)
      if(strcmp(uc->ckpt_name_read[i],name) == 0)
	rsf_cut_file(name,uc->ckpt_len_read[i]);
  }
  f = myopen((char *)name,(uc->restarted)?("a"):("w"));
  if(uc->restarted)
    fprintf(f,"# restarted\n");
  if((uc->ckpt_nfile < RSF_CKPT_MAXFILE) && (strlen(name) < RSF_CKPT_NAMELEN)){
    strcpy(uc->ckpt_name[uc->ckpt_nfile],name);
    uc->ckpt_f[uc->ckpt_nfile++] = f;
  }else
    fprintf(stderr,"rsf_open_output: WARNING: %s will not be cut back by a restart\n",name);
  return f;
}
/* shorten a file to len bytes; shorter or missing files are left alone */
void rsf_cut_file(const char *name,PetscInt64 len)
{
  FILE *f;
  long now;
  f = fopen(name,"r+b");
  if(!f)
    return;
  fseek(f,0L,SEEK_END);
  now = ftell(f);
  if((len >= 0) && (now > (long)len)){
    if(ftruncate(fileno(f),(off_t)len) != 0)
      fprintf(stderr,"rsf_cut_file: WARNING: could not shorten %s\n",name);
    else
      fprintf(stderr,"rsf_cut_file: restart: removed %ld bytes written to %s after the checkpoint\n",now - (long)len,name);
  }
  fclose(f);
}

/*
   the block for exact restarts, see the top of the file; the order here and in
   rsf_read_extra must agree
*/
static PetscErrorCode rsf_write_extra(PetscViewer viewer,struct rsf_out_ctx *uc)
{
  struct med *medium = uc->par->medium;
  struct rsf_vars *rsf = medium->rsf;
  struct fd_vars *fd = rsf->fd;
  PetscReal r[RSF_CKPT_NREAL],*last;
  PetscInt n[RSF_CKPT_NINT],i;
  PetscInt64 len[RSF_CKPT_MAXFILE],*slen;
  PetscFunctionBeginUser;
  for(i = 0;i < RSF_CKPT_NREAL;i++)
    r[i] = 0.0;
  for(i = 0;i < RSF_CKPT_NINT;i++)
    n[i] = 0;
  r[0] = uc->old_time;
  r[1] = uc->next_print_time;
  r[2] = uc->series_last;
  r[3] = medium->slip_line_time;
  r[4] = (fd)?(fd->vsw_eff):(0.0);
  n[0] = (rsf->last_rhs && rsf->last_rhs_valid)?(1):(0);
  n[1] = (fd)?(fd->nrec):(0);
  n[2] = (fd)?(rsf_fd_record_width(fd)):(0);
  n[3] = (fd)?(fd->irec):(0);
  n[4] = (fd)?(fd->nrec_used):(0);
  n[5] = uc->series_kdense;
  n[6] = uc->nevent;
  n[7] = uc->field_out;
  n[8] = (uc->rup_done)?(1):(0);
  n[9] = uc->nstat;
  n[10] = uc->ckpt_nfile;	/* only rank 0 has files open, and its value is written */
  PetscCall(PetscViewerBinaryWrite(viewer,r,RSF_CKPT_NREAL,PETSC_REAL));
  PetscCall(PetscViewerBinaryWrite(viewer,n,RSF_CKPT_NINT,PETSC_INT));
  /* lengths of the text files */
  PetscCallMPI(MPI_Bcast(n + 10,1,MPIU_INT,0,PETSC_COMM_WORLD));
  HEADNODE
    for(i = 0;i < n[10];i++){
      fflush(uc->ckpt_f[i]);
      fseek(uc->ckpt_f[i],0L,SEEK_END);
      len[i] = (PetscInt64)ftell(uc->ckpt_f[i]);
    }
  PetscCall(PetscViewerBinaryWrite(viewer,len,n[10],PETSC_INT64));
  PetscCall(PetscViewerBinaryWrite(viewer,uc->ckpt_name,n[10]*RSF_CKPT_NAMELEN,PETSC_CHAR));
  /* station files, each open on the rank that owns the patch */
  if(uc->nstat > 0){
    PetscCall(PetscMalloc2(uc->nstat,&slen,uc->nstat,&last));
    for(i = 0;i < uc->nstat;i++){
      slen[i] = -1;
      last[i] = -1e300;
      if(uc->stat_f[i]){
	fflush(uc->stat_f[i]);
	slen[i] = (PetscInt64)ftell(uc->stat_f[i]);
	last[i] = uc->stat_last[i];
      }
    }
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,slen,uc->nstat,MPIU_INT64,MPI_MAX,PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,last,uc->nstat,MPIU_REAL,MPI_MAX,PETSC_COMM_WORLD));
    PetscCall(PetscViewerBinaryWrite(viewer,slen,uc->nstat,PETSC_INT64));
    PetscCall(PetscViewerBinaryWrite(viewer,last,uc->nstat,PETSC_REAL));
    PetscCall(PetscFree2(slen,last));
  }
  PetscCall(VecView(uc->Xold,viewer));		/* state at the last line of the monitor file */
  if(n[0])
    PetscCall(VecView(rsf->last_rhs,viewer));
  if(fd){			/* every rank holds the full record */
    PetscCall(PetscViewerBinaryWrite(viewer,fd->rec_t,fd->nrec,PETSC_REAL));
    PetscCall(PetscViewerBinaryWrite(viewer,fd->rec_v,fd->nrec*n[2],PETSC_DOUBLE));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* read that block. What belongs to the solver is set here; what belongs to the output is kept in uc
   until the files are open, see rsf_restore_output */
static PetscErrorCode rsf_read_extra(PetscViewer viewer,Vec X,PetscReal t,struct rsf_out_ctx *uc)
{
  struct rsf_vars *rsf = uc->par->medium->rsf;
  struct fd_vars *fd = rsf->fd;
  PetscReal r[RSF_CKPT_NREAL];
  PetscInt n[RSF_CKPT_NINT];
  PetscFunctionBeginUser;
  PetscCall(PetscViewerBinaryRead(viewer,r,RSF_CKPT_NREAL,NULL,PETSC_REAL));
  PetscCall(PetscViewerBinaryRead(viewer,n,RSF_CKPT_NINT,NULL,PETSC_INT));
  if(n[10] > RSF_CKPT_MAXFILE)
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_FILE_UNEXPECTED,"rsf_read_extra: %i output files in the checkpoint",(int)n[10]);
  uc->ckpt_old_time = r[0];
  uc->ckpt_next_print = r[1];
  uc->ckpt_series_last = r[2];
  uc->par->medium->slip_line_time = r[3];
  uc->ckpt_kdense = n[5];
  uc->ckpt_nevent = (int)n[6];
  uc->ckpt_field_out = (int)n[7];
  uc->ckpt_rup_done = (n[8])?(PETSC_TRUE):(PETSC_FALSE);
  uc->ckpt_nstat = (int)n[9];
  uc->ckpt_nfile_read = (int)n[10];
  PetscCall(PetscViewerBinaryRead(viewer,uc->ckpt_len_read,n[10],NULL,PETSC_INT64));
  PetscCall(PetscViewerBinaryRead(viewer,uc->ckpt_name_read,n[10]*RSF_CKPT_NAMELEN,NULL,PETSC_CHAR));
  if(n[9] > 0){
    PetscCall(PetscMalloc2(n[9],&uc->ckpt_stat_len,n[9],&uc->ckpt_stat_last));
    PetscCall(PetscViewerBinaryRead(viewer,uc->ckpt_stat_len,n[9],NULL,PETSC_INT64));
    PetscCall(PetscViewerBinaryRead(viewer,uc->ckpt_stat_last,n[9],NULL,PETSC_REAL));
  }
  PetscCall(VecDuplicate(X,&uc->ckpt_Xold));
  PetscCall(VecLoad(uc->ckpt_Xold,viewer));
  if(n[0]){
    PetscCall(VecDuplicate(X,&rsf->restart_rhs));
    PetscCall(VecLoad(rsf->restart_rhs,viewer));
    rsf->restart_rhs_time = t;
  }
  if(fd && (n[1] > 0)){
    if((n[1] != fd->nrec) || (n[2] != rsf_fd_record_width(fd)))
      SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_INCOMP,
	      "rsf_read_extra: slip-rate record of %i x %i in the checkpoint, %i x %i in the run (other -fd_ options?)",
	      (int)n[1],(int)n[2],(int)fd->nrec,(int)rsf_fd_record_width(fd));
    PetscCall(PetscViewerBinaryRead(viewer,fd->rec_t,n[1],NULL,PETSC_REAL));
    PetscCall(PetscViewerBinaryRead(viewer,fd->rec_v,n[1]*n[2],NULL,PETSC_DOUBLE));
    fd->irec = n[3];
    fd->nrec_used = n[4];
    fd->vsw_eff = r[4];
  }
  uc->ckpt_have_extra = PETSC_TRUE;
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* after the output is set up: continue it as it was at the checkpoint */
PetscErrorCode rsf_restore_output(struct rsf_out_ctx *uc)
{
  PetscInt i;
  PetscFunctionBeginUser;
  if(!uc->ckpt_have_extra)
    PetscFunctionReturn(PETSC_SUCCESS);
  uc->old_time = uc->ckpt_old_time;
  PetscCall(VecCopy(uc->ckpt_Xold,uc->Xold));
  PetscCall(VecDestroy(&uc->ckpt_Xold));
  uc->next_print_time = uc->ckpt_next_print;
  uc->series_last = uc->ckpt_series_last;
  uc->series_kdense = uc->ckpt_kdense;
  uc->nevent = uc->ckpt_nevent;
  uc->field_out = uc->ckpt_field_out;
  uc->rup_done = uc->ckpt_rup_done;
  if(uc->ckpt_nstat > 0){
    if(uc->ckpt_nstat == uc->nstat)
      for(i = 0;i < uc->nstat;i++)
	uc->stat_last[i] = uc->ckpt_stat_last[i];
    PetscCall(PetscFree2(uc->ckpt_stat_len,uc->ckpt_stat_last));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* allocate what a run that writes checkpoints has to keep: the last right-hand side, for Runge-Kutta
   methods that go on with it */
PetscErrorCode rsf_checkpoint_setup(TS ts,Vec X,struct rsf_out_ctx *uc)
{
  struct rsf_vars *rsf = uc->par->medium->rsf;
  PetscBool is_rk,fsal = PETSC_FALSE;
  PetscFunctionBeginUser;
  PetscCall(PetscObjectTypeCompare((PetscObject)ts,TSRK,&is_rk));
  if(is_rk){
    PetscCall(TSSetUp(ts));
    PetscCall(TSRKGetTableau(ts,NULL,NULL,NULL,NULL,NULL,NULL,NULL,&fsal));
  }
  if(!fsal)			/* other method than in the run before */
    PetscCall(VecDestroy(&rsf->restart_rhs));
  else if((uc->ckpt_every > 0) || (uc->ckpt_wall > 0.0))
    PetscCall(VecDuplicate(X,&rsf->last_rhs));
  PetscFunctionReturn(PETSC_SUCCESS);
}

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
  /* slot 14: 1 if the block for exact restarts follows at the end */
  PetscCall(VecSetValue(meta,14,1.0,INSERT_VALUES));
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
  PetscCall(rsf_write_extra(viewer,uc));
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

/* after the integration: the last checkpoint, from which the run can be continued to a later time */
PetscErrorCode rsf_checkpoint_final(TS ts,Vec X,struct rsf_out_ctx *uc)
{
  PetscReal t;
  struct med *medium = uc->par->medium;
  PetscFunctionBeginUser;
  PetscCall(TSGetTime(ts,&t));
  if(uc->slipping || (t < uc->ckpt_t_seen) || (t <= uc->ckpt_t_event))
    HEADNODE
      fprintf(stderr,"rsf_checkpoint_final: WARNING: the run ended during or right at a slip event, a restart will not be exact\n");
  PetscCall(rsf_write_checkpoint(ts,X,uc));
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
  PetscInt nrflt,dim,slip_mode,law,i,j,have_extra;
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
  have_extra = (PetscInt)mv[14];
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
  if(have_extra && (df0 == 0.0))	/* another f0 is another run */
    PetscCall(rsf_read_extra(viewer,X,*t,uc));
  else
    HEADNODE
      fprintf(stderr,"rsf_read_checkpoint: no data for an exact restart (older checkpoint or other f0): the run goes on close to, but not bit by bit as without the stop\n");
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
PetscErrorCode rsf_global_max_slip_rate(Vec X,struct rsf_out_ctx *uc,PetscReal *gv)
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
PetscErrorCode rsf_checkpoint_if_due(TS ts,PetscInt step,Vec X,struct rsf_out_ctx *uc)
{
  PetscBool do_ck;
  PetscBool in_event;
  PetscReal gv,t;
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
    PetscCall(TSGetTime(ts,&t));
    in_event = (gv > uc->vel_event)?(PETSC_TRUE):(PETSC_FALSE);
    /* PETSc still locates a crossing (it has looked at a later time), or comes from one and
       has the next time step stored away */
    if((t < uc->ckpt_t_seen) || (t <= uc->ckpt_t_event))
      in_event = PETSC_TRUE;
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
#endif
