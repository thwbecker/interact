#include <petscksp.h>
#include "petscts.h"
#include "rsf.h"

/* mode descriptions */
#define IHMAT_TYPE_DENSE 0
#define IHMAT_TYPE_HTOOLS 1
#define IHMAT_TYPE_H2OPUS 2
#define IHMAT_TYPE_HACAPK 3
#define IHMAT_TYPE_HMMVP 4
#define IHMAT_TYPE_BIGWHAM 5

PetscErrorCode rsf_finalize_catalog(struct rsf_out_ctx *);
PetscErrorCode rsf_init_catalog(struct rsf_out_ctx *,struct interact_ctx *,
				struct rsf_solve_settings *,PetscReal ,PetscReal ,
				Vec ,PetscReal );
PetscErrorCode rsf_ODE_RHSFunction(TS, PetscReal, Vec, Vec, void*);
PetscErrorCode rsf_TS_Monitor(TS, PetscInt, PetscReal, Vec, void*);
PetscErrorCode rsf_init_stations(struct rsf_out_ctx *);
/* rsf_checkpoint.c */
FILE *rsf_open_output(struct rsf_out_ctx *, const char *);
void rsf_cut_file(const char *, PetscInt64);
PetscErrorCode rsf_global_max_slip_rate(Vec, struct rsf_out_ctx *, PetscReal *);
PetscErrorCode rsf_checkpoint_setup(TS, Vec, struct rsf_out_ctx *);
PetscErrorCode rsf_checkpoint_if_due(TS, PetscInt, Vec, struct rsf_out_ctx *);
PetscErrorCode rsf_restore_output(struct rsf_out_ctx *);
PetscErrorCode rsf_checkpoint_final(TS, Vec, struct rsf_out_ctx *);
PetscErrorCode rsf_write_checkpoint(TS, Vec, struct rsf_out_ctx *);
PetscErrorCode rsf_read_checkpoint(const char *, Vec, struct rsf_out_ctx *, PetscReal *, PetscReal *, PetscInt *);
PetscReal get_near_pc_radius(struct med *, struct flt *, const char *);
PetscErrorCode time_solves(Mat , Mat , PetscInt , PetscReal *,PetscInt *, KSPConvergedReason *);
PetscErrorCode rsf_domain_check(TS, PetscReal, Vec, PetscBool*);
/* shared between the explicit and IMEX paths (rsf_engine.c) */
PetscReal rsf_state_rate_bd(PetscReal, PetscReal, PetscReal, PetscReal, PetscInt, struct rsf_vars *,
			    PetscReal *, PetscReal *);
PetscReal rsf_state_rate(PetscInt, PetscReal, PetscReal, struct interact_ctx *,
			 PetscReal *, PetscReal *);
PetscErrorCode rsf_compute_vel_and_stressing(Vec, PetscReal, struct interact_ctx *);
/* rsf_ve.c: visco-elastic hereditary stressing (Prony/h-state machinery) */
PetscErrorCode rsf_ve_setup(struct interact_ctx *, Vec, PetscReal);
PetscErrorCode rsf_ve_apply_sink(struct interact_ctx *, Vec, PetscReal);
PetscErrorCode rsf_ve_monitor(TS, PetscInt, PetscReal, Vec, void *);
/* fully dynamic extension, src/rsf_solve/rsf_fd.c */
PetscErrorCode rsf_fd_setup(struct interact_ctx *, PetscReal, PetscReal);
PetscErrorCode rsf_fd_monitor(TS, PetscInt, PetscReal, Vec, void *);
PetscErrorCode rsf_fd_postevent(TS, struct interact_ctx *, PetscReal, Vec);
PetscErrorCode fd3d_setup_from_geometry(struct interact_ctx *, struct fd_vars *);
PetscErrorCode rsf_fd_initial(TS, struct interact_ctx *, Vec, PetscBool);
PetscErrorCode rsf_fd_track_rupture(struct interact_ctx *, PetscReal, PetscBool *);
PetscErrorCode rsf_fd_finalize(struct interact_ctx *);
int rsf_fd_record_width(struct fd_vars *);
/* rsf_fd_output.c */
struct fd_state;
PetscErrorCode fd_stations_open(struct fd_vars *, int);
void fd_stations_close(struct fd_vars *);
PetscErrorCode fd_snapshot_options(struct fd_vars *);
PetscErrorCode fd_snapshot_open(struct fd_vars *);
void fd_snapshot_write(struct fd_vars *, const struct fd_state *, double);
PetscErrorCode fd_snapshot_close(struct fd_vars *);
/* IMEX (ARKIMEX) variant, -imex (rsf_imex.c) */
PetscErrorCode rsf_IMEX_RHSFunction(TS, PetscReal, Vec, Vec, void*);
PetscErrorCode rsf_IMEX_IFunction(TS, PetscReal, Vec, Vec, Vec, void*);
PetscErrorCode rsf_IMEX_IJacobian(TS, PetscReal, Vec, Vec, PetscReal, Mat, Mat, void*);
PetscErrorCode rsf_IMEX_setup(TS, struct interact_ctx *, Mat *);
PetscErrorCode rsf_IMEX_set_stage_solver(TS);

PetscErrorCode print_petsc_matrix(Mat , PetscInt , PetscInt ,char *);
/* kernel function */


PetscErrorCode GenKEntries_petsc(PetscInt , PetscInt , PetscInt ,const PetscInt *,
				 const PetscInt *, PetscScalar *, void *);

void report_hmat_storage(struct med *, const char *,PetscInt , PetscInt , long, int );
PetscReal vel_from_rsf(PetscReal, PetscReal, PetscReal, PetscReal,PetscReal,
		       PetscReal *, PetscReal *, PetscReal *,struct med *);
PetscReal rsf_patch_velocity(const PetscScalar *, PetscReal, struct med *);
PetscReal rsf_patch_shear_stress(const PetscScalar *, struct rsf_vars *);
PetscErrorCode rsf_loading_rate(Mat, Vec, Vec, PetscBool);
const char *hmat_backend_name(int );

PetscErrorCode interact_petsc_initialize(int *, char ***);
PetscErrorCode calc_petsc_Isn_matrices(struct med *, struct flt *,PetscInt ,PetscReal, int, int, Mat *,hmat_helper_shell_ctx *);
PetscErrorCode set_hmat_defaults_and_options(struct med *,int);
void print_hmat_help(void);

PetscErrorCode fill_accuracy_x0(Vec );

#ifdef USE_PETSC_HMAT
PetscScalar GenKEntries_h2opus(PetscInt, PetscReal [], PetscReal [], void *);

#if PETSC_VERSION_LT(3,22,0)
/* 
   compatibility with older PETSc: the Mat*Kernel callback types were
   function-pointer typedefs before the 3.22 rename to function-type
   *Fn typedefs; define the function-type names so declarations like
   "MatHtoolKernelFn *kernel" work for both
*/
typedef PetscErrorCode MatHtoolKernelFn(PetscInt, PetscInt, PetscInt, const PetscInt *, const PetscInt *, PetscScalar *, void *);
typedef PetscScalar MatH2OpusKernelFn(PetscInt, PetscReal[], PetscReal[], void *);
#endif


void setup_kdtree(int ,int ,PetscReal *,struct flt *,struct med *);

#endif


#ifdef USE_HACAPK
/* 
   HACApK support via the C interface in HACApK/v.1.0.0/C_interface:
   index-based kernel (a natural fit for patch-pair Green's functions,
   unlike interpolation-based approaches), wrapped as a PETSc MATSHELL
   so all comparison and timing machinery works unchanged.
   build the library there first (make in that directory, or ar the
   objects into libhacapk.a) and set HACAPK_DEFINES/HACAPK_LIBS, see
   makefile.petsc
*/
#include "HACApK_c_interface.h"
extern void chacapk_mult_Ax_H(void *, double *, double *);
PetscErrorCode MatMult_HACApK(Mat , Vec , Vec );

#endif

#ifdef USE_HMMVP
/* 
   hmmvp (A.M. Bradley) support via hmmvp_c_shim.cpp, wrapped as a
   MATSHELL like HACApK, see petsc_matrix_operations.c. first the
   version in memory (serial or OpenMP threads), then the one with MPI
*/
extern void *chmmvp_compress_in_memory(int, double *, double *, double *,
				       double, double, int, int, void *);
extern void chmmvp_mvp(void *, double *, double *);
extern void chmmvp_get_info(void *, int *, int *, long *);
extern void chmmvp_delete(void *);
extern int  chmmvp_in_memory_precision(double, int);
extern int  chmmvp_file_precision(const char *);
/* MPI interface (distributed assembly to file + MpiHmat matvec). These
   MUST be declared here: without the prototypes C assumes chmmvp_mpi_load
   returns int and truncates the 64-bit MpiHmat* handle to 32 bits, which
   then segfaults on first use. */
extern int   chmmvp_compress_to_file(int, double *, double *, double *,
				     double, double, int, void *, const char *);
extern void *chmmvp_mpi_load(const char *, int);
extern void  chmmvp_mpi_mvp(void *, double *, double *);
extern void  chmmvp_mpi_get_info(void *, int *, int *, long *);
extern void  chmmvp_mpi_delete(void *);


PetscErrorCode MatMult_hmmvp(Mat , Vec , Vec );
#endif

#if ( defined(USE_HMMVP) || defined(USE_HACAPK) )
/* diagonal cache for the MATSHELL H-matrix operators (petsc_matrix_operations.c),
   needed for MatGetDiagonal and hence PCJACOBI */
void fill_hmat_shell_diagonal(hmat_helper_shell_ctx *, struct interact_ctx *, int);
PetscErrorCode MatGetDiagonal_hmat_shell(Mat , Vec );
#endif

#ifdef USE_BIGWHAM
/* BigWham full-space H-matrix shim (src/la_and_geo/bigwham_shim.cc). BigWham
   owns its kernel, so create takes a mesh (coor,conn) + elastic constants, not
   a kernel callback. matvec/diagonal are length 3*n_elements (natural order). */
extern void *cbigwham_create(const double *, int, const int *, int,
			     const char *, double, double, int);
extern void  cbigwham_build(void *, int, double, double);
extern void  cbigwham_mvp(void *, const double *, double *);
extern void  cbigwham_get_diagonal(void *, double *);
extern void  cbigwham_get_info(void *, int *, int *, double *);
extern void  cbigwham_delete(void *);
/* interact-side BigWham driver (petsc_interact.c) */
PetscErrorCode MatMult_bigwham(Mat, Vec, Vec);
PetscErrorCode setup_bigwham_matshell(struct med *, struct flt *, PetscReal, int,
				      Mat *, hmat_helper_shell_ctx **);
#endif


