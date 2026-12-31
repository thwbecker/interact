/*
  interact: model fault interactions using dislocations in a 
            halfspace

	    (C) Thorsten Becker, thwbecker@post.harvard.edu

  Okada and other dislocation routines based elastic half-space
  fault-patch interaction program

  calculates the stresses on fault patches due to slip on other
  faults. inversion of the interaction matrix is done using various
  matrix solves, see 'interact -h' for description




*/
#include "interact.h"
#ifdef USE_BIGWHAM
#include "properties.h"	
#endif

#ifdef USE_PETSC
#include "petsc_prototypes.h"



/*
   interact_petsc_initialize: single, shared PETSc startup for the interact
   tools (interact, compress_interaction_matrix, rsf_solve).

   Locates the optional PETSc options file
   $HOME/progs/src/interact/petsc_settings.yaml and, if it exists, passes it to
   PetscInitialize so its entries act as defaults (command-line options still
   override). On rank 0 it notes which file was used. This centralizes what
   rsf_solve previously did inline so every PETSc-using interact program starts
   up identically. medium is intentionally not touched here: callers still set
   comm_size / comm_rank themselves after this returns, exactly as before.
*/
PetscErrorCode interact_petsc_initialize(int *argc, char ***argv)
{
  char par_file[STRLEN];
  char *home_dir = getenv("HOME");
  FILE *tst;
  PetscBool have_file = PETSC_FALSE;
  /* only read the YAML defaults file if it exists */
  snprintf(par_file,STRLEN,"%s/progs/src/interact/petsc_settings.yaml",
	   (home_dir)?(home_dir):("."));
  tst = fopen(par_file,"r");
  if(tst){
    have_file = PETSC_TRUE;
    fclose(tst);
  }
  PetscCall(PetscInitialize(argc,argv,(have_file)?(par_file):(NULL),NULL));
  if(have_file)
    PetscCall(PetscFPrintf(PETSC_COMM_WORLD,stderr,
			   "%s: found and using Petsc options in %s\n",
			   (argv && (*argv) && (*argv)[0])?((*argv)[0]):("interact"),
			   par_file));
  return PETSC_SUCCESS;
}


#if ( defined(USE_HMMVP) || defined(USE_HACAPK) )
/* 
   HACApK and hmmvp: H-matrix libraries behind a PETSc MATSHELL. both
   fill their blocks entry by entry with the kernel of the dense matrix
   (ckernel_func) and multiply full-length vectors, so x is gathered
   before and y distributed after each product (hmat_helper_shell_ctx).

   hmmvp with USE_HMMVP_MPI (hmmvp_c_shim.cpp): blocks distributed over
   the ranks, x gathered on and y scattered from the root. without it:
   in memory, OpenMP threads, and every rank holds the full H-matrix and
   computes the full product (correct but redundant)

   tolerances, and how many ranks are worth using: test_hmatrix/README.md
*/

/* 
   precompute the locally owned diagonal (self interactions) for
   MatGetDiagonal and PCJACOBI; needs the kernel context ictx, which
   exists only within calc_petsc_Isn_matrices
*/
void fill_hmat_shell_diagonal(hmat_helper_shell_ctx *hctx, struct interact_ctx *ictx, int sdim)
{
  PetscInt i;
  PetscScalar val;
  hctx->diag = (PetscScalar *)malloc(sizeof(PetscScalar)*(hctx->re - hctx->rs));
  for(i=hctx->rs;i < hctx->re;i++){
    GenKEntries_petsc(sdim,1,1,&i,&i,&val,(void *)ictx);
    hctx->diag[i - hctx->rs] = val;
  }
}

/* 
   wrap the H-matrix of a library (handle) as the n by n MATSHELL
   this_mat with the product mult; gather_on_root: the library needs x
   and returns y on the root only, else on all ranks
*/
static PetscErrorCode create_hmat_shell(void *handle, PetscInt n, PetscErrorCode (*mult)(Mat, Vec, Vec),
					PetscBool gather_on_root, struct interact_ctx *ictx, int sdim, Mat *this_mat)
{
  hmat_helper_shell_ctx *hctx;
  Vec xd;
  PetscFunctionBeginUser;
  hctx = (hmat_helper_shell_ctx *)calloc(1,sizeof(hmat_helper_shell_ctx));
  hctx->handle = handle;
  hctx->ball = (double *)malloc(sizeof(double)*n); /* full y on every rank */
  PetscCall(MatCreateShell(PETSC_COMM_WORLD,PETSC_DECIDE,PETSC_DECIDE,n,n,(void *)hctx,this_mat));
  PetscCall(MatShellSetOperation(*this_mat,MATOP_MULT,(void (*)(void))mult));
  PetscCall(MatShellSetOperation(*this_mat,MATOP_GET_DIAGONAL,(void (*)(void))MatGetDiagonal_hmat_shell));
  PetscCall(MatCreateVecs(*this_mat,&xd,NULL));
  if(gather_on_root)
    PetscCall(VecScatterCreateToZero(xd,&hctx->scat,&hctx->xall)); /* xall has length 0 on the other ranks */
  else
    PetscCall(VecScatterCreateToAll(xd,&hctx->scat,&hctx->xall));
  PetscCall(VecGetOwnershipRange(xd,&hctx->rs,&hctx->re));
  PetscCall(VecDestroy(&xd));
  fill_hmat_shell_diagonal(hctx,ictx,sdim);
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode MatGetDiagonal_hmat_shell(Mat A, Vec d)
{
  hmat_helper_shell_ctx *hctx;
  PetscScalar *da;
  PetscInt i,n;
  PetscFunctionBegin;
  PetscCall(MatShellGetContext(A,&hctx));
  if(!hctx->diag)
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_WRONGSTATE,
	    "MatGetDiagonal_hmat_shell: diagonal cache not initialized");
  PetscCall(VecGetLocalSize(d,&n));
  PetscCall(VecGetArray(d,&da));
  for(i=0;i < n;i++)
    da[i] = hctx->diag[i];
  PetscCall(VecRestoreArray(d,&da));
  PetscFunctionReturn(PETSC_SUCCESS);
}
#endif

#if ( defined(USE_HACAPK) || (defined(USE_HMMVP) && !defined(USE_HMMVP_MPI)) )
/* 
   y = A x for libraries which need the full x and return the full y on
   each rank: gather x, multiply, and copy the locally owned part of y
*/
static PetscErrorCode mult_gathered_on_all(Mat A, Vec x, Vec y, void (*product)(void *, double *, double *))
{
  hmat_helper_shell_ctx *hctx;
  const PetscScalar *xa;
  PetscScalar *ya;
  PetscInt i;
  PetscFunctionBeginUser;
  PetscCall(MatShellGetContext(A,&hctx));
  PetscCall(VecScatterBegin(hctx->scat,x,hctx->xall,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecScatterEnd(hctx->scat,x,hctx->xall,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecGetArrayRead(hctx->xall,&xa));
  product(hctx->handle,(double *)xa,hctx->ball);
  PetscCall(VecRestoreArrayRead(hctx->xall,&xa));
  PetscCall(VecGetArray(y,&ya));
  for(i=hctx->rs;i < hctx->re;i++)
    ya[i-hctx->rs] = (PetscScalar)hctx->ball[i];
  PetscCall(VecRestoreArray(y,&ya));
  PetscFunctionReturn(PETSC_SUCCESS);
}
#endif

#ifdef USE_HMMVP
/* 
   warn if hmmvp has stored the matrix in single precision (4 bytes) while
   we compute in double precision, or if this is not known (0). the error of
   about 1e-6 can start earthquakes too early and make partial ruptures
   which the dense matrix does not have, see test_hmatrix/README.md
*/
static void warn_hmmvp_precision(struct med *medium, int bytes)
{
  if((sizeof(PetscScalar) <= 4) || (bytes == 8))
    return;
  HEADNODE{
    if(bytes == 4)
      fprintf(stderr,"WARNING: hmmvp stores the matrix in SINGLE precision at -hmmvp_tol %g, this computation is in double precision\n",
	      (double)medium->hmmvp_tol);
    else
      fprintf(stderr,"WARNING: hmmvp may store the matrix in SINGLE precision at -hmmvp_tol %g -hmmvp_inorm %i\n",
	      (double)medium->hmmvp_tol,(int)medium->hmmvp_inorm);
    fprintf(stderr,"WARNING: this can change earthquake sequences; use -hmmvp_tol 1e-6 or tighter with -hmmvp_inorm 1 for double precision\n");
  }
}

/* y = A x with hmmvp */
PetscErrorCode MatMult_hmmvp(Mat A, Vec x, Vec y)
{
#ifdef USE_HMMVP_MPI
  hmat_helper_shell_ctx *hctx;
  const PetscScalar *xa;
  PetscScalar *ya;
  PetscInt i,n;
  PetscMPIInt rank;
  PetscFunctionBeginUser;
  PetscCall(MatShellGetContext(A,&hctx));
  PetscCallMPI(MPI_Comm_rank(PetscObjectComm((PetscObject)A),&rank));
  PetscCall(VecScatterBegin(hctx->scat,x,hctx->xall,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecScatterEnd(hctx->scat,x,hctx->xall,INSERT_VALUES,SCATTER_FORWARD));
  /* collective: the root supplies x, every rank computes its blocks,
     y (ball) is valid on the root afterwards */
  PetscCall(VecGetArrayRead(hctx->xall,&xa));
  chmmvp_mpi_mvp(hctx->handle,(rank==0)?(double *)xa:NULL,hctx->ball);
  PetscCall(VecRestoreArrayRead(hctx->xall,&xa));
  if(rank == 0){
    PetscCall(VecGetLocalSize(hctx->xall,&n));
    PetscCall(VecGetArray(hctx->xall,&ya));
    for(i=0;i < n;i++)
      ya[i] = (PetscScalar)hctx->ball[i];
    PetscCall(VecRestoreArray(hctx->xall,&ya));
  }
  PetscCall(VecScatterBegin(hctx->scat,hctx->xall,y,INSERT_VALUES,SCATTER_REVERSE));
  PetscCall(VecScatterEnd(hctx->scat,hctx->xall,y,INSERT_VALUES,SCATTER_REVERSE));
#else
  PetscFunctionBeginUser;
  PetscCall(mult_gathered_on_all(A,x,y,chmmvp_mvp));
#endif
  PetscFunctionReturn(PETSC_SUCCESS);
}
#endif	/* end HMM */

#ifdef USE_HACAPK
/* y = A x with HACApK, which gathers the full y on each rank by itself */
PetscErrorCode MatMult_HACApK(Mat A, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  PetscCall(mult_gathered_on_all(A,x,y,chacapk_mult_Ax_H));
  PetscFunctionReturn(PETSC_SUCCESS);
}
#endif	/* end Haca */

#ifdef USE_BIGWHAM
/*
   BigWham (full-space) driver. BigWham owns its kernel and operates on a
   3N x 3N traction-from-slip operator in each element's local frame; interact's
   compress / rsf operator is the strike-slip -> strike-shear N x N sub-block.
   We assemble BigWham from interact's patch geometry, then in the matvec expand
   the N strike-slip vector to 3N, apply, and extract the strike traction.

   Sign / scale: BigWham returns traction with its own displacement-discontinuity
   sign convention; interact's resolved shear stress has the opposite sign for the
   self term (slip relieves shear). BIGWHAM_STRESS_SIGN folds that in; it is
   verified against the native full-space Okada dense operator (compress with
   -full_space 1) and may need revisiting if BigWham's convention changes.
*/
#ifndef BIGWHAM_STRESS_SIGN
#define BIGWHAM_STRESS_SIGN (-1.0)
#endif


/* y = A x through BigWham, strike-slip -> strike-shear projection */
PetscErrorCode MatMult_bigwham(Mat A, Vec x, Vec y)
{
  hmat_helper_shell_ctx *hctx;
  const PetscScalar *xa;
  PetscScalar *ya;
  PetscInt i,n,lo,hi;
  PetscFunctionBeginUser;
  PetscCall(MatShellGetContext(A,&hctx));
  /* gather the full x onto every rank (BigWham is OpenMP, global vectors) */
  PetscCall(VecScatterBegin(hctx->scat,x,hctx->xall,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecScatterEnd  (hctx->scat,x,hctx->xall,INSERT_VALUES,SCATTER_FORWARD));
  PetscCall(VecGetArrayRead(hctx->xall,&xa));
  n = hctx->nelt;
  for(i=0;i < n;i++){		/* expand N strike-slip -> 3N (e1=strike) */
    hctx->x3[3*i+0] = (double)xa[i];
    hctx->x3[3*i+1] = 0.0;
    hctx->x3[3*i+2] = 0.0;
  }
  PetscCall(VecRestoreArrayRead(hctx->xall,&xa));
  cbigwham_mvp(hctx->handle,hctx->x3,hctx->y3);	      /* 3N -> 3N */
  for(i=0;i < n;i++)		/* extract strike traction (e1) -> N */
    hctx->ball[i] = hctx->bscale * hctx->y3[3*i+0];
  PetscCall(VecGetOwnershipRange(y,&lo,&hi));
  PetscCall(VecGetArray(y,&ya));
  for(i=lo;i < hi;i++)
    ya[i-lo] = (PetscScalar)hctx->ball[i];
  PetscCall(VecRestoreArray(y,&ya));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
  Build (coor,conn) for BigWham 3DR0 rectangles from interact patch geometry,
  assemble the hierarchical matrix, and wrap it in a MATSHELL.

  Corner ordering matches BigWham's local-frame convention (polygon.h:
  tangent1 = v1-v0, tangent2 = v3-v0, normal = t1 x t2), so that with
    v0 = x - l*ts - w*td,  v1 = x + l*ts - w*td,
    v2 = x + l*ts + w*td,  v3 = x - l*ts + w*td,
  BigWham's local e1 = t_strike, e2 = t_dip (l,w are interact HALF lengths).
  Elastic constants come from the same macros the Okada kernel uses, so the
  comparison is consistent.
*/
PetscErrorCode setup_bigwham_matshell(struct med *medium, struct flt *fault,
				      PetscReal scale, int mode,
				      Mat *this_mat, hmat_helper_shell_ctx **hctx_out)
{
  hmat_helper_shell_ctx *hctx;
  Vec xd;
  PetscInt i,k,m,n;
  double *coor; int *conn;
  double E,l,w,ts,td,c;
  void *handle;
  int bm,bn; double comp;
  PetscFunctionBeginUser;
  m = n = medium->nrflt;
  coor = (double *)malloc(sizeof(double)*3*4*(size_t)n); /* 4 corners/patch, not shared */
  conn = (int    *)malloc(sizeof(int)   *4*(size_t)n);
  for(i=0;i < n;i++){
    for(k=0;k < 3;k++){
      ts = (double)fault[i].t_strike[k];
      td = (double)fault[i].t_dip[k];
      c  = (double)fault[i].x[k];
      l  = (double)fault[i].l;
      w  = (double)fault[i].w;
      coor[3*(4*i+0)+k] = c - l*ts - w*td;
      coor[3*(4*i+1)+k] = c + l*ts - w*td;
      coor[3*(4*i+2)+k] = c + l*ts + w*td;
      coor[3*(4*i+3)+k] = c - l*ts + w*td;
    }
    conn[4*i+0] = 4*i+0; conn[4*i+1] = 4*i+1;
    conn[4*i+2] = 4*i+2; conn[4*i+3] = 4*i+3;
  }
  /* = 2 G (1+nu), same constants as Okada */
  E  = (double)medium->elastic.mu2*(1.0+medium->elastic.poisson);	

  if(!medium->full_space)	/* BigWham is an infinite-medium kernel */
    HEADNODE
      fprintf(stderr,"setup_bigwham_matshell: WARNING: BigWham is full-space only; without -full_space 1 the dense reference is the Okada half-space operator and the comparison is not apples-to-apples\n");
  handle = cbigwham_create(coor,3*4*(int)n,conn,4*(int)n,"3DR0-H",E,medium->elastic.poisson,
			   (int)medium->bigwham_nthreads);
  cbigwham_build(handle,(int)medium->bigwham_max_leaf,
		 (double)medium->bigwham_eta,(double)medium->bigwham_eps_aca);
  free(coor); free(conn);
  cbigwham_get_info(handle,&bm,&bn,&comp);
  HEADNODE
    fprintf(stderr,"bigwham %i by %i (3 x %i patches), compression ratio %.5g\n",
	    bm,bn,(int)n,comp);

  hctx = (hmat_helper_shell_ctx *)malloc(sizeof(hmat_helper_shell_ctx));
  hctx->handle = handle;
  hctx->nelt   = n;
  hctx->x3     = (double *)malloc(sizeof(double)*3*(size_t)n);
  hctx->y3     = (double *)malloc(sizeof(double)*3*(size_t)n);
  hctx->ball   = (double *)malloc(sizeof(double)*m);
  hctx->bscale = (double)scale * BIGWHAM_STRESS_SIGN;
  PetscCall(MatCreateShell(PETSC_COMM_WORLD,PETSC_DECIDE,PETSC_DECIDE,m,n,(void *)hctx,this_mat));
  PetscCall(MatShellSetOperation(*this_mat,MATOP_MULT,(void (*)(void))MatMult_bigwham));
  PetscCall(MatCreateVecs(*this_mat,&xd,NULL));
  PetscCall(VecScatterCreateToAll(xd,&hctx->scat,&hctx->xall));
  PetscCall(VecGetOwnershipRange(xd,&hctx->rs,&hctx->re));
  PetscCall(VecDestroy(&xd));
  *hctx_out = hctx;
  PetscFunctionReturn(PETSC_SUCCESS);
}
#endif /* USE_BIGWHAM */

/* 
   unified, backend-independent report of the assembled interaction-matrix
   storage, so every H-matrix backend emits one identically formatted line
   that can be grepped from a run log. "stored" is the GLOBAL number of
   stored scalars (-1 when the backend does not expose a count); dense_ratio
   is m*n/stored, mbytes uses the bytes per number (hmmvp: 4 or 8). The per-backend source of
   the count differs (dense: m*n exactly; hacapk: summed over leaf blocks;
   hmmvp: its own info call; htool/h2opus: MatGetInfo when populated), so the
   numbers are only as accurate as each library's own accounting and are
   specific to the tested build. 
*/
const char *hmat_backend_name(int t)
{
  switch(t){
  case IHMAT_TYPE_DENSE:   return "dense";
  case IHMAT_TYPE_HTOOLS:  return "HTOOL";
  case IHMAT_TYPE_H2OPUS:  return "H2OPUS";
  case IHMAT_TYPE_HACAPK:  return "HACApk";
  case IHMAT_TYPE_HMMVP:   return "HMMVP";
  case IHMAT_TYPE_BIGWHAM: return "BigWham";
  default:                 return "unknown";
  }
}
void report_hmat_storage(struct med *medium, const char *backend,
			 PetscInt m, PetscInt n, long stored, int bytes)
{
  HEADNODE{
    double dense = (double)m * (double)n;
    if(stored > 0)
      fprintf(stderr,"report_hmat_storage: hmat_storage backend %s m %ld n %ld stored_scalars %ld dense_ratio %.6g mbytes %.6g\n",
	      backend,(long)m,(long)n,stored,dense/(double)stored,
	      (double)stored*(double)bytes/1048576.0);
    else
      fprintf(stderr,"report_hmat_storage: hmat_storage backend %s m %ld n %ld stored_scalars NA dense_ratio NA mbytes NA\n",
	      backend,(long)m,(long)n);
  }
}

/* 
   near-field preconditioner radius from the command line, shared by
   interact's solve() and calc_petsc_Isn_matrices:

   -near_pc_rfac f     radius = f * mean over patches of sqrt(area),
                       i.e. f mean patch lengths; works for rectangles,
                       triangles, iquads and 2-D segments alike
   -near_pc_radius r   absolute radius in geometry length units

   returns the radius (<= 0: preconditioner off). aborts if an option
   is present but has no usable value (e.g. an empty shell variable
   left "-near_pc_radius -pc_type ..." on the command line), since the
   PC would otherwise silently run on the dense operator or fail with
   "No method increaseoverlap for Mat of type mpidense"
*/
PetscReal get_near_pc_radius(struct med *medium, struct flt *fault, const char *caller)
{
  PetscReal radius = -1.0, rfac = -1.0, mean_len;
  PetscBool has_r = PETSC_FALSE, has_f = PETSC_FALSE;
  int i;
  PetscOptionsGetReal(NULL,NULL,"-near_pc_radius",&radius,NULL);
  PetscOptionsHasName(NULL,NULL,"-near_pc_radius",&has_r);
  PetscOptionsGetReal(NULL,NULL,"-near_pc_rfac",&rfac,NULL);
  PetscOptionsHasName(NULL,NULL,"-near_pc_rfac",&has_f);
  if(has_r && has_f){
    HEADNODE
      fprintf(stderr,"%s: give either -near_pc_radius or -near_pc_rfac, not both\n",caller);
    MPI_Abort(MPI_COMM_WORLD,-1);
  }
  if((has_r && (radius <= 0.0)) || (has_f && (rfac <= 0.0))){
    HEADNODE
      fprintf(stderr,"%s: -near_pc_radius (%g) or -near_pc_rfac (%g) given but not > 0 (missing value on the command line?)\n",
	      caller,(double)radius,(double)rfac);
    MPI_Abort(MPI_COMM_WORLD,-1);
  }
  if(has_f){
    for(mean_len=0.0,i=0;i < medium->nrflt;i++)
      mean_len += sqrt(fabs((double)fault[i].area));
    mean_len /= (PetscReal)medium->nrflt;
    radius = rfac * mean_len;
    HEADNODE
      fprintf(stderr,"%s: near-field radius %g = %g times mean patch length sqrt(area) %g\n",
	      caller,(double)radius,(double)rfac,(double)mean_len);
  }
  return radius;
}

/* 
   compute the interaction matrix this_mat, times scale, for slip in slip_dir

   receive_mode 0: shear stress in the direction of slip
                1: normal stress
   use_hmatrix     dense or one of the H-matrix packages, IHMAT_TYPE_*
*/
PetscErrorCode calc_petsc_Isn_matrices(struct med *medium, struct flt *fault,
				       PetscInt use_hmatrix,PetscReal scale, int receive_mode,
				       int slip_dir, Mat *this_mat, hmat_helper_shell_ctx *hctx)
{
  /* context */
  struct interact_ctx ictx[1];
  PetscReal   *avalues=NULL;
  PetscInt    n, m, lm,ln,i,j,dn,on, *col_idx=NULL;
  long hmat_stored_global = -1;
  int hmat_bytes = sizeof(double); /* per stored number */
  /* kernel function */
#ifdef USE_PETSC_HMAT		/* htools and H2opus  */
  PetscReal   *coords=NULL,*av=NULL;
  PetscInt k,jj,*ci=NULL;
  MatHtoolKernelFn *kernel = GenKEntries_petsc;
  Mat dtmp;
#endif
#if ( defined(USE_HMMVP) || defined(USE_HACAPK) )
  double *xc=NULL,*yc=NULL,*zc=NULL;
#endif
#ifdef USE_HMMVP
  /* NULL/sentinel initialization: the handles and counts are assigned in
     one use_hmatrix branch and read in another; the runtime guards keep
     that safe, but the compiler cannot prove the correlation
     (-Wmaybe-uninitialized), and a NULL turns any future logic slip
     into a deterministic failure instead of undefined behavior */
  void *hmmvp_handle = NULL;
  long hmmvp_nnz = -1;
  int hmm,hmn;
  int hmmvp_prec = 8;		/* bytes per stored number, 0: not known */
#ifdef USE_HMMVP_MPI
  char hmmvp_fn[STRLEN];
  PetscMPIInt mrank;
  int cret;
#endif
#endif 
#ifdef USE_HACAPK
  void *hacapk_handle = NULL;
#endif
  const PetscInt ndim = 3;
  ictx->medium = medium;
  ictx->fault = fault;
  /* defines how to slip: STRIKE (0), DIP (1), or RAKE (3); the shear
     component of the Is matrix (receive_mode 0) is resolved onto the
     same direction, while the In matrix (receive_mode 1) always
     resolves onto the fault normal */
  ictx->src_slip_mode = slip_dir;
  /*  */
  m = n = medium->nrflt;

  if(receive_mode==0){
    ictx->rec_stress_mode = slip_dir;
  }else{
    ictx->rec_stress_mode = NORMAL;
  }
  if(!use_hmatrix){
    /* dense */
    PetscCall(PetscCalloc(m*sizeof(PetscScalar), &avalues));
    PetscCall(PetscCalloc(n*sizeof(PetscInt), &col_idx));
    for (i=0; i < n; i++) 
      col_idx[i] = i;
  }else{
    set_hmat_defaults_and_options(medium,use_hmatrix);
  }

#ifdef USE_PETSC_HMAT
  if((use_hmatrix==IHMAT_TYPE_HTOOLS)||(use_hmatrix==IHMAT_TYPE_H2OPUS)){	
    coords = (PetscReal *)malloc(sizeof(PetscReal)*ndim*medium->nrflt);
    for(i=0;i < medium->nrflt;i++)		/* all sources or receiveer coordinates  */
      for(k=0;k < ndim;k++)
	coords[i*ndim+k] = fault[i].x[k];
  }
#endif
#if ( defined(USE_HMMVP) || defined(USE_HACAPK) )
  if((use_hmatrix==IHMAT_TYPE_HACAPK)||(use_hmatrix==IHMAT_TYPE_HMMVP)){	
    xc = (double *)malloc(sizeof(double)*m);
    yc = (double *)malloc(sizeof(double)*m);
    zc = (double *)malloc(sizeof(double)*m);
    for(i=0;i < m;i++){
      xc[i] = (double)ictx->fault[i].x[INT_X];
      yc[i] = (double)ictx->fault[i].x[INT_Y];
      zc[i] = (double)ictx->fault[i].x[INT_Z];
    }
  }
#endif
 

  PetscCall(MatCreate(PETSC_COMM_WORLD, this_mat));
  PetscCall(MatSetSizes(*this_mat, PETSC_DECIDE, PETSC_DECIDE, m, n));
 
  PetscCall(MatSetUp(*this_mat));
  PetscCall(MatGetLocalSize(*this_mat, &lm, &ln));
  dn = ln;on = n - ln;
  
  if(use_hmatrix == IHMAT_TYPE_DENSE){
    PetscCall(MatSeqAIJSetPreallocation(*this_mat, n, NULL));
    PetscCall(MatMPIAIJSetPreallocation(*this_mat, dn, NULL, on, NULL));
  }else{
    /* the H-matrix backends below replace *this_mat with their own type
       (MATHTOOL / MATSHELL), so a full dense-row AIJ preallocation here
       (lm*n entries per rank) is allocated and then discarded. At large N
       that throwaway allocation is O(N^2/np) in work and memory and can
       dominate the build (and exhaust memory); preallocate nothing, since
       only the row distribution (lm/ln/rs/re) computed above is needed. */
    PetscCall(MatSeqAIJSetPreallocation(*this_mat, 0, NULL));
    PetscCall(MatMPIAIJSetPreallocation(*this_mat, 0, NULL, 0, NULL));
  }
  PetscCall(MatGetOwnershipRange(*this_mat, &medium->rs, &medium->re));
  medium->rn = medium->re  - medium->rs; /* number of local elements */

  switch(use_hmatrix){
  case IHMAT_TYPE_DENSE :
    HEADNODE
      fprintf(stderr,"calc_petsc_Isn_matrices: creating dense matrix for stress mode %i stress type %i\n",
	      receive_mode,ictx->rec_stress_mode);
    PetscCall(MatSetType(*this_mat, MATDENSE));
    /* 
       assemble dense matrix 
    */
    fprintf(stderr,"calc_petsc_Isn_matrices: core %03i/%03i: assigning dense row %5i to %5i\n",
	    (int)medium->comm_rank,(int)medium->comm_size,(int)medium->rs,(int)medium->re);
    for(j=medium->rs;j <  medium->re;j++){// rupturing faults for this CPU
      GenKEntries_petsc(ndim,1,n,&j, col_idx, avalues,ictx);
      PetscCall(MatSetValues(*this_mat, 1, &j, n, col_idx,avalues, INSERT_VALUES));
    }
    break;
#ifdef USE_PETSC_HMAT
  case IHMAT_TYPE_HTOOLS:
    /* make the matrix */
    HEADNODE
      fprintf(stderr,"calc_petsc_Isn_matrices: creating HTOOL matrix for stress mode %i stress type %i\n",
	      receive_mode,ictx->rec_stress_mode);
    PetscCall(MatSetType(*this_mat, MATHTOOL));
    /* 
       
       H matrix setup HTOOLS
       
    */
    fprintf(stderr,"calc_petsc_Isn_matrices: core %03i/%03i: assigning HTOOL  row %5i to %5i, lm %i ln %i m %i n %i\n",
	    medium->comm_rank,medium->comm_size,medium->rs,medium->re,lm,ln,m,n);
    /* target (row) and source (column) coordinates are the LOCAL
       portions, each ndim entries per point (for our square matrices,
       row and column layouts coincide) */
    PetscCall(MatCreateHtoolFromKernel(PETSC_COMM_WORLD,lm,ln, m, n,ndim,
				       (coords+medium->rs*ndim), (coords+medium->rs*ndim),
				       kernel,(void *)ictx, this_mat));
    break;
  case IHMAT_TYPE_H2OPUS:
    HEADNODE
      fprintf(stderr,"calc_petsc_Isn_matrices: creating H2OPUS matrix for stress mode %i stress type %i\n",
	      receive_mode,ictx->rec_stress_mode);
    PetscCall(MatSetType(*this_mat, MATH2OPUS));
    /* 
       
       H matrix setup H2OPUS
       
    */
    fprintf(stderr,"calc_petsc_Isn_matrices: core %03i/%03i: assigning H2OPUS row %5i to %5i, lm %i ln %i m %i n %i\n",
	    medium->comm_rank,medium->comm_size,medium->rs,medium->re,lm,ln,m,n);

#if defined(PETSC_HAVE_H2OPUS)
    /*
       construct the H2 matrix by hierarchical randomized sampling of an
       assembled dense operator (MatCreateH2OpusFromMat / HARA), NOT from
       the kernel callback. MatCreateH2OpusFromKernel interpolates the
       kernel by Chebyshev polynomials at arbitrary points inside cluster
       bounding boxes, which is incompatible with patch-pair Green's
       functions defined only at element centers: the adaptive
       construction never reaches tolerance and hangs. This mirrors the
       inline path in compress_interaction_matrix.c - a temporary dense
       operator (same local layout) is built, sampled, and discarded.
    */
      
    PetscCall(MatDestroy(this_mat)); /* drop the placeholder created above */

    PetscCall(PetscCalloc(n*sizeof(PetscScalar), &av));
    PetscCall(PetscCalloc(n*sizeof(PetscInt), &ci));
    for(jj=0;jj < n;jj++) ci[jj] = jj;
    /* make a dens matrix */
    PetscCall(MatCreate(PETSC_COMM_WORLD,&dtmp));
    PetscCall(MatSetSizes(dtmp,lm,ln,m,n));
    PetscCall(MatSetType(dtmp,MATDENSE));
    PetscCall(MatSetUp(dtmp));
    for(jj=medium->rs;jj < medium->re;jj++){
      GenKEntries_petsc(ndim,1,n,&jj,ci,av,ictx);
      PetscCall(MatSetValues(dtmp,1,&jj,n,ci,av,INSERT_VALUES));
    }
    PetscCall(MatAssemblyBegin(dtmp,MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(dtmp,MAT_FINAL_ASSEMBLY));
    /* dense finished, now convert */
    PetscCall(MatCreateH2OpusFromMat(dtmp, ndim, coords, PETSC_FALSE,
				     medium->h2opus_eta, medium->h2opus_leafsize,
				     PETSC_DECIDE, PETSC_DECIDE, PETSC_DECIDE, this_mat));
    PetscCall(MatDestroy(&dtmp));
    PetscCall(PetscFree(av));
    PetscCall(PetscFree(ci));

#else
    fprintf(stderr,"calc_petsc_Isn_matrices: H2OPUS requested but PETSc was built without h2opus\n");
    exit(-1);
#endif
    break;
#endif
  case IHMAT_TYPE_HACAPK:
#ifdef USE_HACAPK
    HEADNODE
      fprintf(stderr,"calc_petsc_Isn_matrices: creating HACAPK matrix for stress mode %i stress type %i\n",
	      receive_mode,ictx->rec_stress_mode);
    hacapk_handle = cinit_hacapk_struct((int)m,(void *)ictx);
    cset_hacapk_struct_coord(hacapk_handle,xc,yc,zc);
    /* 
       default settings
    */
    cset_hacapk_eta(hacapk_handle,(double)medium->hacapk_eta); /* override param(51) before the build, eta */
    cset_hacapk_inorm(hacapk_handle,medium->hacapk_inorm);     /* error norm mode */
    cset_hacapk_verbosity(hacapk_handle,medium->hacapk_verb);   /* 0:Only Error 1:STD 2:Dubug */

    fprintf(stderr,"core %03i/%03i: assigning HACApK m %i n %i ztol %g eta %g inorm: %i verb: %i\n",
	    medium->comm_rank,medium->comm_size,m,n,(double)medium->hacapk_ztol,
	    (double)medium->hacapk_eta,medium->hacapk_inorm,medium->hacapk_verb);
    cmake_hacapk_struct_hmat(hacapk_handle,(double)medium->hacapk_ztol);
    PetscCall(create_hmat_shell(hacapk_handle,n,MatMult_HACApK,PETSC_FALSE,ictx,ndim,this_mat));
#endif
    break;
  case IHMAT_TYPE_HMMVP:
    
#ifdef USE_HMMVP
#ifdef USE_HMMVP_MPI
    HEADNODE
      fprintf(stderr,"calc_petsc_Isn_matrices: creating HMMVP matrix for stress mode %i stress type %i MPI mode\n",
	      receive_mode,ictx->rec_stress_mode);
    /*
      MPI path: compress with distributed assembly to a temporary file
      (collective over all ranks), then load it as a distributed
      MpiHmat. The matvec (MatMult_hmmvp) gathers x to the root and
      scatters y back. The file name must be identical on all ranks; we
      derive it from the root pid and broadcast it.
    */
    PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD,&mrank));
    if(mrank == 0)
      snprintf(hmmvp_fn,STRLEN,"/tmp/hmmvp_interact_%d.hm",(int)getpid());
    PetscCallMPI(MPI_Bcast(hmmvp_fn,STRLEN,MPI_CHAR,0,PETSC_COMM_WORLD));
    HEADNODE
      fprintf(stderr,"calc_petsc_Isn_matrices: hmmvp MPI compress to %s (tol %g eta %g)\n",
	      hmmvp_fn,(double)medium->hmmvp_tol,(double)medium->hmmvp_eta);
    cret = chmmvp_compress_to_file((int)m,xc,yc,zc,(double)medium->hmmvp_tol,
				   (double)medium->hmmvp_eta,medium->hmmvp_inorm,(void *)ictx,hmmvp_fn);
    if(cret != 0){
      fprintf(stderr,"hmmvp MPI compression failed\n");
      exit(-1);
    }
    if(mrank == 0)
      hmmvp_prec = chmmvp_file_precision(hmmvp_fn);
    hmmvp_handle = chmmvp_mpi_load(hmmvp_fn,medium->hmmvp_nthreads);
    if(!hmmvp_handle){
      fprintf(stderr,"hmmvp MPI load failed\n");
      exit(-1);
    }
    chmmvp_mpi_get_info(hmmvp_handle,&hmm,&hmn,&hmmvp_nnz);
    /* every rank reads its blocks from the file in chmmvp_mpi_load, which does not wait for the
       others: the root may remove it only when all have done so (without the barrier runs on 2 and
       more ranks stopped now and then with "hmmvp MPI load failed") */
    PetscCallMPI(MPI_Barrier(PETSC_COMM_WORLD));
    if(mrank == 0)
      remove(hmmvp_fn);
  
#else  /* in-memory OpenMP/serial path */
    HEADNODE
      fprintf(stderr,"calc_petsc_Isn_matrices: creating HMMVP matrix for stress mode %i stress type %i OpenMP\n",
	      receive_mode,ictx->rec_stress_mode);
    hmmvp_handle = chmmvp_compress_in_memory((int)m,xc,yc,zc,(double)medium->hmmvp_tol,
					     (double)medium->hmmvp_eta,medium->hmmvp_inorm,medium->hmmvp_nthreads,
					     (void *)ictx);
    if(!hmmvp_handle){
      fprintf(stderr,"hmmvp compression failed\n");
      exit(-1);
    }
    chmmvp_get_info(hmmvp_handle,&hmm,&hmn,&hmmvp_nnz);
    hmmvp_prec = chmmvp_in_memory_precision((double)medium->hmmvp_tol,(int)medium->hmmvp_inorm);
#endif /* USE_HMMVP_MPI */
    HEADNODE
      fprintf(stderr,"hmmvp %i by %i, %ld stored scalars, compression ratio %.5g\n",
	      hmm,hmn,hmmvp_nnz,(double)((double)m*(double)n/(double)hmmvp_nnz));
    warn_hmmvp_precision(medium,hmmvp_prec);
#ifdef USE_HMMVP_MPI
    PetscCall(create_hmat_shell(hmmvp_handle,n,MatMult_hmmvp,PETSC_TRUE,ictx,ndim,this_mat));
#else
    PetscCall(create_hmat_shell(hmmvp_handle,n,MatMult_hmmvp,PETSC_FALSE,ictx,ndim,this_mat));
#endif
#endif /* USE_HMMVP */
    break;
  case IHMAT_TYPE_BIGWHAM:
#ifdef USE_BIGWHAM
    /* BigWham builds its own mesh from the patch geometry, so it needs none of
       the htool coords or the hacapk/hmmvp xc/yc/zc arrays. It overwrites the
       AIJ *this_mat created above with its MATSHELL, like cases 3 and 4.

       the shim only implements the strike-slip -> strike-shear sub-block,
       so reject anything else here (compress_interaction_matrix does the
       same). the scale factor is passed as 1: it is applied once for all
       backends by the MatScale() below, and passing it here as well would
       scale the BigWham operator by scale^2 (only the sign convention
       BIGWHAM_STRESS_SIGN stays inside bscale). */
    if((slip_dir != STRIKE) || (receive_mode != 0)){
      HEADNODE
	fprintf(stderr,"calc_petsc_Isn_matrices: BigWham is only set up for strike slip -> strike shear stress (slip_dir %i receive_mode %i requested)\n",
		slip_dir,receive_mode);
      exit(-1);
    }
    PetscCall(setup_bigwham_matshell(medium,fault,1.0,receive_mode,this_mat,&hctx));
#endif
    break;
  }
  if(use_hmatrix == IHMAT_TYPE_H2OPUS){
    /* 
       this version of h2opus only implements sampling-based
       construction for symmetric matrices (hlru_sym assertion); the
       result therefore approximates the symmetrized operator
    */
    HEADNODE
      fprintf(stderr,"WARNING: H2OPUS only uses symmetric matrices approximation\n");
    PetscCall(MatSetOption(*this_mat, MAT_SYMMETRIC, PETSC_TRUE));
  }else{
    PetscCall(MatSetOption(*this_mat, MAT_SYMMETRIC, PETSC_FALSE));
  }

  
  PetscCall(MatSetFromOptions(*this_mat)); /* needed? */
  PetscCall(MatAssemblyBegin(*this_mat, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(*this_mat, MAT_FINAL_ASSEMBLY));
  /* 
     done, now scale (CHECK IF IMPLEMENTED)
  */
  PetscCall(MatScale(*this_mat,scale));

  /* 
     optional near-field sparse preconditioner matrix (same idea as in
     interact's solve()): -near_pc_radius r or -near_pc_rfac f (see
     get_near_pc_radius) evaluates the kernel for
     all source-receiver pairs closer than r and stores them, scaled, in
     the distributed AIJ matrix medium->Pnear with the row layout of
     *this_mat. callers can pass it to KSPSetOperators() as the
     preconditioning matrix. the pair search is a plain N^2/np distance
     test, which is cheap next to the Green's function evaluations.
     only the most recently built operator's Pnear is kept (an existing
     one is destroyed), so with Is and In the caller has to save it in
     between. EXPERIMENTAL
  */
  {
    PetscReal r2;
    PetscInt ii,jj,nn,*pcol;
    PetscScalar *pval;
    MatInfo pinfo;
    medium->near_pc_radius = get_near_pc_radius(medium,fault,"calc_petsc_Isn_matrices");
    if(medium->Pnear)
      PetscCall(MatDestroy(&medium->Pnear));
    medium->Pnear = NULL;
    if(medium->near_pc_radius > 0.0){
      r2 = medium->near_pc_radius * medium->near_pc_radius;
      PetscCall(MatCreate(PETSC_COMM_WORLD, &(medium->Pnear)));
      PetscCall(MatSetSizes(medium->Pnear, lm, ln, m, n));
      PetscCall(MatSetType(medium->Pnear, MATAIJ));
      PetscCall(MatSeqAIJSetPreallocation(medium->Pnear, 64, NULL));
      PetscCall(MatMPIAIJSetPreallocation(medium->Pnear, 64, NULL, 64, NULL));
      PetscCall(MatSetOption(medium->Pnear, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
      PetscCall(MatSetUp(medium->Pnear));
      PetscCall(PetscCalloc(n*sizeof(PetscInt), &pcol));
      PetscCall(PetscCalloc(n*sizeof(PetscScalar), &pval));
      for(ii=medium->rs;ii < medium->re;ii++){
	nn = 0;
	for(jj=0;jj < n;jj++){
	  if(distance_squared_3d(fault[ii].x,fault[jj].x) < r2){
	    pcol[nn] = jj;
	    nn++;
	  }
	}
	for(jj=0;jj < nn;jj++){
	  GenKEntries_petsc(ndim,1,1,&ii,(pcol+jj),(pval+jj),ictx);
	  pval[jj] *= scale;
	}
	PetscCall(MatSetValues(medium->Pnear, 1, &ii, nn, pcol, pval, INSERT_VALUES));
      }
      PetscCall(PetscFree(pcol));
      PetscCall(PetscFree(pval));
      PetscCall(MatAssemblyBegin(medium->Pnear, MAT_FINAL_ASSEMBLY));
      PetscCall(MatAssemblyEnd(medium->Pnear, MAT_FINAL_ASSEMBLY));
      PetscCall(MatGetInfo(medium->Pnear, MAT_GLOBAL_SUM, &pinfo));
      HEADNODE
	fprintf(stderr,"calc_petsc_Isn_matrices: near-field preconditioner matrix, radius %g: %.0f nonzeros, %.1f per row, %.3f%% of dense\n",
		(double)medium->near_pc_radius,pinfo.nz_used,pinfo.nz_used/(double)m,
		100.0*pinfo.nz_used/((double)m*(double)n));
    }
  }

  /* 
     unified H-matrix storage report: collect a GLOBAL stored-scalar count
     from whichever source the active backend exposes, then emit one common
     line (see report_hmat_storage above). This is post-assembly so the
     htool/h2opus structure is finalized. Collective calls (Allreduce,
     MatGetInfo, MatView) run on all ranks; the print itself is head-node only.
  */
  {

    if(use_hmatrix == IHMAT_TYPE_DENSE)
      hmat_stored_global = (long)m * (long)n;
#ifdef USE_HACAPK
    if(use_hmatrix == IHMAT_TYPE_HACAPK){
      /* cget_hacapk_nnz returns this rank's leaf-block storage; sum for global */
      long hloc = cget_hacapk_nnz(hacapk_handle), hglob = 0;
      PetscCallMPI(MPI_Allreduce(&hloc,&hglob,1,MPI_LONG,MPI_SUM,PETSC_COMM_WORLD));
      hmat_stored_global = hglob;
    }
#endif
#ifdef USE_HMMVP
    if(use_hmatrix == IHMAT_TYPE_HMMVP){
      hmat_stored_global = hmmvp_nnz; /* already the global count on the head node */
      if(hmmvp_prec > 0)
	hmat_bytes = hmmvp_prec;
    }
#endif
#ifdef USE_PETSC_HMAT
    if((use_hmatrix==IHMAT_TYPE_HTOOLS)||(use_hmatrix==IHMAT_TYPE_H2OPUS)){
      /* htool/h2opus implement neither MatGetInfo (calling it errors here) nor
	 a C accessor for their stored size, and their detailed info does not
	 survive capture to a string viewer, so the unified line below reports
	 stored_scalars NA for these backends. Emit PETSc's own
	 hierarchical-matrix info view to stderr instead (compression ratio,
	 space saving, epsilon, eta, compressor, ...), which otherwise appears
	 only with -mat_view on the command line; read the ratio from that
	 adjacent line. The exact fields depend on the PETSc build and version. */
      PetscCall(PetscViewerPushFormat(PETSC_VIEWER_STDERR_WORLD, PETSC_VIEWER_ASCII_INFO));
      PetscCall(MatView(*this_mat, PETSC_VIEWER_STDERR_WORLD));
      PetscCall(PetscViewerPopFormat(PETSC_VIEWER_STDERR_WORLD));
    }
#endif
    report_hmat_storage(medium, hmat_backend_name(use_hmatrix), m, n, hmat_stored_global, hmat_bytes);
  }

  /* free things */
  if(use_hmatrix==IHMAT_TYPE_DENSE ){
    PetscCall(PetscFree(avalues));
    PetscCall(PetscFree(col_idx));
  }
#ifdef USE_PETSC_HMAT
  if((use_hmatrix==IHMAT_TYPE_HTOOLS) || (use_hmatrix==IHMAT_TYPE_H2OPUS))
    free(coords);
#endif
#if ( defined(USE_HMMVP) || defined(USE_HACAPK) )
  if((use_hmatrix==IHMAT_TYPE_HACAPK)||(use_hmatrix==IHMAT_TYPE_HMMVP)){
    free(xc);free(yc);free(zc);
  }
#endif
#if !PetscDefined(HAVE_OPENMP)
  PetscFunctionReturn(PETSC_SUCCESS);
#else
  return 0;
#endif
}

#ifdef USE_PETSC_HMAT		/* htools and H2opus  */
/* 
   
   the approach with the KDtree never worked for H2OPUS, leave here for now

 */
void setup_kdtree(int ndim,int m,PetscReal *coords,struct flt *fault,struct med *medium)
{
  PetscLogDouble t0,t1;
  int i,j,k;
  kd_node    nearest_x;
  double     target_x[3], sep_x;
  /* H2OPUS setup */
  PetscPrintf(PETSC_COMM_WORLD,"kdtree setup for H2OPUS %i nodes\n",m);
  PetscTime(&t0);
  /*  */
  KDTreeCreate(ndim,&medium->kdtree);
  KDTreeSetPoints(medium->kdtree,medium->nrflt);
    
  KDTreeGetPoints(medium->kdtree,&m,&medium->kd_nodes);
  for (i=0; i < medium->nrflt; i++) {
    medium->kd_nodes[i].index = i;
    for (k=0; k < ndim; k++) { /* speed up later, could use fault
				  structure itself for sort */
      medium->kd_nodes[i].x[k] = coords[i*ndim+k];
    }
  }
  KDTreeSetup(medium->kdtree);
  PetscTime(&t1);
  PetscPrintf(PETSC_COMM_WORLD,"kdtree setup for H2OPUS done: %1.4e sec (%i)\n",t1-t0,medium->nrflt);

  /* check if nodal locations are found */
  for (i=0; i < medium->nrflt; i++){
    for(j=0;j<ndim;j++)
      target_x[j] = fault[i].x[j];
    KDTreeFindNearest(medium->kdtree,target_x,&nearest_x,&sep_x);
    if((nearest_x->index != i)||(sep_x > EPS_COMP_PREC)){
      fprintf(stderr,"KD error: orig index %i - found index %i - sep: %g\n",i,nearest_x->index,sep_x);
      exit(-1);
    }
  }

}

#endif


/* 
   default settings of the H-matrix packages, used below and in the help text

   tolerances: on the safe side for earthquake sequences, relative errors
   of the product below 1e-7 for uniform slip (2-D up to 20000, 3-D up to
   16000 cells). errors of about 1e-6 (HTOOL at 1e-4; hmmvp in single
   precision, i.e. at more than 1.2e-6) gave partial ruptures which the
   dense matrix does not have, for a 2-D antiplane fault near their onset.
   looser values save memory and time, mostly in 3-D: test them against the
   dense matrix on the sequence itself, see test_hmatrix/README.md
*/
#define HTOOL_EPSILON_DEF "1e-6"
#define HTOOL_ETA_DEF "3"	/* near 100, partial pivoting can fail for the large blocks of this kernel */
#define HTOOL_COMPRESSOR_DEF "sympartialACA" /* PETSc's default SVD was 6 times slower to build at the same accuracy (BP5, 4000 cells) */
#define HACAPK_ZTOL_DEF 1e-8	/* 1e-4 has an error of 5e-4 for BP5 with 4000 cells */
#define HACAPK_ETA_DEF 2.0
#define HACAPK_INORM_DEF 3	/* relative to the whole matrix; 1 is an absolute threshold, thus depends on the scale */
#define HMMVP_TOL_DEF 1e-6
#define HMMVP_ETA_DEF 3.0
#define HMMVP_INORM_DEF 1	/* relative to each block; 3, relative to the whole matrix, drops weak far-field
				   blocks, with 100 to 10000 times the error for uniform slip: not for cycles */
#define BIGWHAM_EPS_ACA_DEF 1e-8 /* as for the others, not tested */
#define BIGWHAM_ETA_DEF 3.0
#define BIGWHAM_LEAF_DEF 32
#define H2OPUS_ETA_DEF 0.6
#define H2OPUS_LEAFSIZE_DEF 32
#define H2OPUS_BASISORD_DEF 8

/* help text on the interaction matrix, for all programs which use calc_petsc_Isn_matrices */
void print_hmat_help(void)
{
  fprintf(stderr,"interaction matrix (default values in brackets)\n");
  fprintf(stderr,"  -use_hmatrix <0..5>     0 dense 1 HTOOL 2 H2OPUS 3 HACApK 4 hmmvp 5 BigWham\n");
  fprintf(stderr,"  hmmvp:  -hmmvp_tol <val>      tolerance (%g; above 1.2e-6 stored in single precision)\n",(double)HMMVP_TOL_DEF);
  fprintf(stderr,"          -hmmvp_inorm <int>    tolerance relative to 1: each block, 3: the whole matrix, not for cycles (%i)\n",HMMVP_INORM_DEF);
  fprintf(stderr,"          -hmmvp_eta <val>      admissibility (%g)\n",(double)HMMVP_ETA_DEF);
  fprintf(stderr,"          -hmmvp_nthreads <int> threads (1)\n");
  fprintf(stderr,"  HACApK: -hacapk_ztol <val>    tolerance (%g)\n",(double)HACAPK_ZTOL_DEF);
  fprintf(stderr,"          -hacapk_inorm <int>   tolerance 1: absolute, 3: relative to the whole matrix (%i)\n",HACAPK_INORM_DEF);
  fprintf(stderr,"          -hacapk_eta <val>     admissibility (%g)\n",(double)HACAPK_ETA_DEF);
  fprintf(stderr,"          -hacapk_verb <int>    output 0: errors, 1: standard, 2: debug (0)\n");
  fprintf(stderr,"  HTOOL:  -mat_htool_epsilon <val>  tolerance, relative to each block (%s)\n",HTOOL_EPSILON_DEF);
  fprintf(stderr,"          -mat_htool_eta <val>      admissibility (%s)\n",HTOOL_ETA_DEF);
  fprintf(stderr,"          -mat_htool_compressor <sympartialACA|partialACA|fullACA|SVD> (%s)\n",HTOOL_COMPRESSOR_DEF);
  fprintf(stderr,"  H2OPUS: -eta <val> (%g), -leafsize <int> (%i), -basisord <int> (%i); one rank, symmetric approximation\n",
	  (double)H2OPUS_ETA_DEF,H2OPUS_LEAFSIZE_DEF,H2OPUS_BASISORD_DEF);
  fprintf(stderr,"  BigWham (whole space): -bigwham_eps_aca <val> (%g), -bigwham_eta <val> (%g), -bigwham_leaf <int> (%i),\n",
	  (double)BIGWHAM_EPS_ACA_DEF,(double)BIGWHAM_ETA_DEF,BIGWHAM_LEAF_DEF);
  fprintf(stderr,"          -bigwham_nthreads <int> (1)\n");
  fprintf(stderr,"  advice (measured cases: test_hmatrix/README.md):\n");
  fprintf(stderr,"    - dense below about 2000 cells, else hmmvp; for many cells in 3-D HTOOL and HACApK build faster\n");
  fprintf(stderr,"    - tolerances of different packages do not mean the same error\n");
  fprintf(stderr,"    - matrix errors of 1e-6 can change an earthquake sequence: before using a looser tolerance than\n");
  fprintf(stderr,"      the default compare the sequence with that of the dense matrix\n");
}

#ifdef USE_PETSC_HMAT
/* set a PETSc option unless the user has given it */
static PetscErrorCode set_option_default(const char *name, const char *value)
{
  PetscBool given;
  PetscFunctionBeginUser;
  PetscCall(PetscOptionsHasName(NULL,NULL,name,&given));
  if(!given)
    PetscCall(PetscOptionsSetValue(NULL,name,value));
  PetscFunctionReturn(PETSC_SUCCESS);
}
#endif

/* 
   defaults and command line options of the package hmat (IHMAT_TYPE_*),
   which might be different from medium->use_hmatrix. stops if the package
   is not compiled in
*/
PetscErrorCode set_hmat_defaults_and_options(struct med *medium, int hmat)
{
  PetscBool compiled = PETSC_FALSE;
  PetscFunctionBeginUser;
  HEADNODE
    fprintf(stderr,"set_hmat_defaults_and_options: initializing for %s\n",hmat_backend_name(hmat));
  switch(hmat){
#ifdef USE_PETSC_HMAT
  case IHMAT_TYPE_HTOOLS:
    compiled = PETSC_TRUE;
    PetscCall(set_option_default("-mat_htool_epsilon",HTOOL_EPSILON_DEF));
    PetscCall(set_option_default("-mat_htool_eta",HTOOL_ETA_DEF));
    PetscCall(set_option_default("-mat_htool_compressor",HTOOL_COMPRESSOR_DEF));
    PetscCall(set_option_default("-pc_type","none"));
    break;
  case IHMAT_TYPE_H2OPUS:
    compiled = PETSC_TRUE;
    medium->h2opus_eta = H2OPUS_ETA_DEF;
    medium->h2opus_leafsize = H2OPUS_LEAFSIZE_DEF;
    medium->h2opus_basisord = H2OPUS_BASISORD_DEF;
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-eta",&medium->h2opus_eta,NULL));
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-leafsize",&medium->h2opus_leafsize,NULL));
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-basisord",&medium->h2opus_basisord,NULL));
    break;
#endif
#ifdef USE_HACAPK
  case IHMAT_TYPE_HACAPK:
    compiled = PETSC_TRUE;
    medium->hacapk_ztol = HACAPK_ZTOL_DEF;
    medium->hacapk_eta = HACAPK_ETA_DEF;
    medium->hacapk_inorm = HACAPK_INORM_DEF;
    medium->hacapk_verb = 0;
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-hacapk_ztol",&medium->hacapk_ztol,NULL));
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-hacapk_eta",&medium->hacapk_eta,NULL));
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-hacapk_inorm",&medium->hacapk_inorm,NULL));
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-hacapk_verb",&medium->hacapk_verb,NULL));
    break;
#endif
#ifdef USE_HMMVP
  case IHMAT_TYPE_HMMVP:
    compiled = PETSC_TRUE;
    medium->hmmvp_tol = HMMVP_TOL_DEF;
    medium->hmmvp_eta = HMMVP_ETA_DEF;
    medium->hmmvp_inorm = HMMVP_INORM_DEF;
    medium->hmmvp_nthreads = 1;
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-hmmvp_tol",&medium->hmmvp_tol,NULL));
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-hmmvp_eta",&medium->hmmvp_eta,NULL));
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-hmmvp_inorm",&medium->hmmvp_inorm,NULL));
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-hmmvp_nthreads",&medium->hmmvp_nthreads,NULL));
    break;
#endif
#ifdef USE_BIGWHAM
  case IHMAT_TYPE_BIGWHAM:
    compiled = PETSC_TRUE;
    medium->bigwham_eps_aca = BIGWHAM_EPS_ACA_DEF;
    medium->bigwham_eta = BIGWHAM_ETA_DEF;
    medium->bigwham_max_leaf = BIGWHAM_LEAF_DEF;
    medium->bigwham_nthreads = 1;
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-bigwham_eps_aca",&medium->bigwham_eps_aca,NULL));
    PetscCall(PetscOptionsGetReal(NULL,NULL,"-bigwham_eta",&medium->bigwham_eta,NULL));
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-bigwham_leaf",&medium->bigwham_max_leaf,NULL));
    PetscCall(PetscOptionsGetInt(NULL,NULL,"-bigwham_nthreads",&medium->bigwham_nthreads,NULL));
    break;
#endif
  default:
    break;
  }
  if(!compiled){
    HEADNODE
      fprintf(stderr,"set_hmat_defaults_and_options: -use_hmatrix %i (%s) is not known or not compiled in, see config/makefile.petsc\n",
	      hmat,hmat_backend_name(hmat));
    exit(-1);
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* time nsolve GMRES(no PC) solves A x = b with fresh random b each time;
   returns average per-solve seconds, total iterations, last reason */
PetscErrorCode time_solves(Mat A, Mat P, PetscInt nsolve, PetscReal *solve_s,
			   PetscInt *its_total, KSPConvergedReason *reason)
{
  KSP ksp;
  PC pc;
  Vec b,x;
  PetscRandom rnd;
  PetscReal t0,t1;
  PetscInt i,it;
  PetscFunctionBegin;
  *its_total = 0; *solve_s = 0.0; *reason = KSP_CONVERGED_ITERATING;
  PetscCall(KSPCreate(PETSC_COMM_WORLD,&ksp));
  PetscCall(KSPSetOperators(ksp,A,(P)?(P):(A))); /* P: optional preconditioning matrix */
  PetscCall(KSPSetType(ksp,KSPGMRES));
  PetscCall(KSPGetPC(ksp,&pc));
  PetscCall(PCSetType(pc,PCNONE));
  PetscCall(KSPSetTolerances(ksp,1e-6,PETSC_DEFAULT,PETSC_DEFAULT,10000));
  PetscCall(KSPSetFromOptions(ksp)); /* -ksp_rtol etc. can override */
  PetscCall(MatCreateVecs(A,&x,&b));
  PetscCall(PetscRandomCreate(PETSC_COMM_WORLD,&rnd));
  for(i=0;i < nsolve;i++){
    PetscCall(VecSetRandom(b,rnd));
    PetscCall(VecZeroEntries(x));
    PetscCallMPI(MPI_Barrier(PETSC_COMM_WORLD));
    PetscCall(PetscTime(&t0));
    PetscCall(KSPSolve(ksp,b,x));
    PetscCallMPI(MPI_Barrier(PETSC_COMM_WORLD));
    PetscCall(PetscTime(&t1));
    *solve_s += (t1-t0);
    PetscCall(KSPGetIterationNumber(ksp,&it));
    *its_total += it;
    PetscCall(KSPGetConvergedReason(ksp,reason));
  }
  if(nsolve > 0)
    *solve_s /= (PetscReal)nsolve;
  PetscCall(PetscRandomDestroy(&rnd));
  PetscCall(VecDestroy(&x));
  PetscCall(VecDestroy(&b));
  PetscCall(KSPDestroy(&ksp));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* deterministic, rank-layout independent test vector for the accuracy
   reference: entry i depends only on the global index */
PetscErrorCode fill_accuracy_x0(Vec x)
{
  PetscInt i,rs,re;
  PetscScalar *v;
  PetscFunctionBegin;
  PetscCall(VecGetOwnershipRange(x,&rs,&re));
  PetscCall(VecGetArray(x,&v));
  for(i=rs;i < re;i++)
    v[i-rs] = (PetscScalar)(sin((double)(i+1)) + 0.3*cos(3.0*(double)i));
  PetscCall(VecRestoreArray(x,&v));
  PetscFunctionReturn(PETSC_SUCCESS);
}

#endif	/* end use Petsc */
