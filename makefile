################################################################################
#
#
#  (C) Thorsten Becker, thwbecker@post.harvard.edu, 1999-2026 with
#	contributions from Dave May, and using a range of other source
#	codes including from Okada and Nikhoo & Walter - see the
#	respective source files for detailed references.
#
# 	As of 05/2026, some additions by Claude Code. 
#
#  makefile for interact, rsf_solve, and related programs
#
#
#################################################################################
#
# read through this makefile to make changes adjusting to your
# environment (especially the PGPLOT support has to be adapted or
# commented out. so far the sun makefiles have no PGPLOT, the SGI and
# LINUX files have PGPLOT support).
#
# Then type "make" and "interact -h" after succesful compilation for
# the help page for interact. Also see README.md
# 
# for calc_eigen_from_cart_stress you need EISPACK in the modified
# form as supplied in the myeispack.tar.gz file.  Extract this files
# to the location as specified at the end of the makefile.gcc (by
# default eispack/) and run "make" in that directory to create the
# modified EISPACK libraries first
#
#
# WARNING:
#
# If you change the flags, type "make dist_clean" and "make all". This will create a new
# C function prototype files (if you have cproto!) and recompile everything. "make clean" will leave
# prototypes in place, see below
#
# A list of flags follows:
#
#  -DUSE_DOUBLE_PRECISION    for double precision, if left 
#                            away, uses single prec.
#                            
#  -DBINARY_PATCH_EVENT_FILE for binary output of single 
#                            event files in interact (smaller file)
#
#  -DTWO_DIM	             limit the analysis to a 2-D plane strain case
#
#  -DNO_OPENING_MODES        for restricted operation in 
#                            strike and dip direction only (saves memory)
#
#  -DLATENCY=0.5             define this to allow for a 
#                            certain period of time before patches 
#                            can be reactivated (didn't do much good)
#
#  -DNO_COHESION             remove all references to a non-zero 
#                            cohesion (improved speed)
#
#  -DCHECK_CI_ONE_WAY        normally, randomize_strike and other programs will
#                            check if the self-interaction is smaller than the Coulomb
#			     stress change on other patches for positive 
#    			     feedback loops for pairs of
#                            patches. if this switch is set, will also remove the patch
#                            when condition is only met one way
#
#  -DALLOW_NON_3DQUAD_GEOM   allows for different fault element types, so far rectangular and 
#                            point source are implemented. if all faults are rectangular, leave
#		  	     away for improved speed 
#
#
#  -DUSE_NUMREC_SVD          use SVD decomposition and backsubstitution from Numerical
#                            recipes. Default is from LAPACK since numerical reps
#                            didn't work for -O:fast=ip27 compilation on IRIX systems
#                            If this is not set, you will have to specify the flags
#                            for the inclusion of LAPACK in the makefile.gcc files.
#
#  -DUSE_GEOPROJECT use geoproject and produce code that allows for
#                            I/O - Flag should be set in
#                            makefile.geoproject using geographic
#                            coordinates and projections. for this to
#                            work, you will have to have GMT
#                            (www.gmt.soest.hawaii.edu) installed -
#                            THIS USES GMT < VERSION 5 - this is set
#                            in makefile.geoproject which is commented
#                            out by default
# 		             
#
#  -DUSE_PETSC               use the Petsc libraries and run the code in parallel
# 			     possible LU solvers are
# 				-pc_factor_mat_solver_type scalapack -mat_type scalapack
#  				-pc_factor_mat_solver_type elemental -mat_type elemental
# 		             iterative solvers: in our tests (one configuration each of a
# 		             single planar fault and a UCERF-type network, both at N ~ 265k),
# 		             convergence depended strongly on the fault geometry:
# 		               - single, smooth fault surfaces converged quickly with, e.g.,
# 		                   -ksp_type bcgs  -pc_type none -ksp_rtol 1.0e-6
# 		                   -ksp_type gmres -pc_type none -ksp_rtol 1.0e-6
# 		               - fault networks (many interacting surfaces) appear to make the
# 		                 operator strongly non-normal: short-restart GMRES stagnated
# 		                 with and without Jacobi (near-uniform meshes have a near
# 		                 constant diagonal, so Jacobi acts as a scalar scaling), and
# 		                 BiCGstab diverged. GMRES with a long restart and a moderate
# 		                 tolerance did make steady progress, e.g.
# 		                   -ksp_type gmres -ksp_gmres_restart 6000 -ksp_rtol 1.0e-4
# 		                 (restart memory per rank is restart * local_rows * 8 bytes).
# 		             other geometries and sizes may behave differently; when in doubt,
# 		             check -ksp_converged_reason and the true residual. cycle runs
# 		             (rsf_solve) only apply the operator forward and are unaffected.
#
# 		             process binding: on the shared-memory hosts we tested, unbound
# 		             runs showed up to about 2.5x per-rank compute spread from
# 		             scheduler migrations, which MPI collectives turn into waiting
# 		             time; mpirun -bind-to core removed the migrations (a residual
# 		             1.1-1.2x spread from per-core turbo behavior remains) and also
# 		             improved rank-pair bandwidth through better placement. Binding
# 		             is recommended for the MPI-only binaries (interact, rsf_solve,
# 		             compress_interaction_matrix). Do not bind ranks to single cores
# 		             when a rank runs threads (e.g. hmmvp OpenMP mode with
# 		             -hmmvp_nthreads > 1); use a map-by spec that grants each rank
# 		             several cores instead. Behavior may differ on other hosts and
# 		             schedulers; the utility script mpi_tcp_test.sh measures both
# 		             the placement and the transport on a given machine.
#                            for this to work, you will have to have  $(PETSC_DIR) and $(PETSC_ARCH) defined
#
# to run in parallel for example
# for a direct solve 
#  mpirun -bind-to core -np 8 interact -pc_factor_mat_solver_type scalapack -mat_type scalapack
#
# for an iterative solve
# mpirun -bind-to core -np 8 interact-pc_type none -ksp_type gmres -ksp_gmres_restart 6000 -ksp_rtol 1e-4
#
# to debug:
# mpirun -np 1 valgrind --tool=memcheck -q --num-callers=20 --log-file=pmia.%p.log interact -fpetsc -malloc=off
#
# ____________________________________________________________________________________________________
#
# 		              NOTE: CERTAIN PROGRAMS USE petsc_settings.yaml FOR DEFAULTS 
# ____________________________________________________________________________________________________

#
# src is the main source directory, within it includes with the header files
#
# src/green 		holds Green's function routines
# src/linear_algebra 	linear algebra and type of routines
# src/geometry		geometry, mesh morphology routines and small helper functions
# src/interact		routines specifically used for the interact program 
# src/util		helper routines for post-processing and the like, some soatial statistics
# serc/testing		testing rotuines for subsets and the like
# src/block 		is for the routines used for geodetic block modeling in Becker et al. (2005)
# src/relax		is for the visco-elasticity routines
#
VPATH = src src/rsf_solve src/green src/linear_algebra src/util src/block src/testing/ src/testing/rsf_solve src/interact src/geometry src/relax 

LOCAL_INCLUDES = -Isrc/includes/ -Isrc/util/ -Isrc/block/

#  Example settings:
#
MY_PRECISION = -DUSE_DOUBLE_PRECISION
#
# if we want to test the HBI version of the triangular stress routine
# -DUSE_HBI_TDDEF
#
# if we want to use the TGF triangle (NOT TESTED yet)
# -DINT_USE_TGF_TRIANGLE
#TGF_LIB = tgf/objects/libtgf.a
#
TGF_LIB = 
# here, the important flag is ALLOW_NON_3DQUAD_GEOM (used as a flag to have the pure Okada version run faster (?))
COMMON_DEFINES =  -DBINARY_PATCH_EVENT_FILE -DCHECK_CI_ONE_WAY -DALLOW_NON_3DQUAD_GEOM 
#
#
MAIN_DEFINES = $(COMMON_DEFINES) 

#
#
# directory for object files
ODIR = objects
# directory for binaries
BDIR = bin

# make sure directories exist
$(shell mkdir -p $(ODIR) $(BDIR))

#
# choice of Okada routine
OKROUTINE = $(ODIR)/dc3dmod.o	# my modified version
OKROUTINE_DEBUG = $(ODIR)/dc3dmod.dbg.o	# my modified version
#OKROUTINE = $(ODIR)/dc3d_original_double.o	# original, changed to double

# 
# include the machine dependent flags
# 
#include config/makefile.gcc   # for GNU, without Petsc
include config/makefile.gcc_petsc # with Petsc

#include config/makefile.icc
#include config/makefile.mixed_mkl
#include config/makefile.mixed
#include config/makefile.icc_frontera
#include config/makefile.petsc
#
# add this for pgplot support, otherwise comment it out
# you will use runtime plotting capabilities for interact earthquake sequences
#include config/makefile.pgplot
#
# add this for slatec NNLS routine support, otherwise comment it out
# you will use NNLS solving capabilities
#include config/makefile.slatec

ifndef MPILD
MPILD = $(LD)
endif
#
# external type libraries for h matrices outside of Petsc mainly -
# i.e. can use petsc without these if so desired
#
EXT_HMAT_LIBS = $(HACAPK_LIBS) $(HMMVP_LIBS) $(BIGWHAM_LIBS)
EXT_HMAT_OBJS =  $(HMMVP_OBJS) $(BIGWHAM_OBJS)
PETSC_OBJS = $(ODIR)/petsc_matrix_operations.o $(EXT_HMAT_OBJS)
#
# add this for superlu support, otherwise comment it out
# you will loose sparse matrix SuperLU LU solver capabilities
#include config/makefile.superlu
#
GEO_TOOLS=
# add this for geoprojection support, will override GEO_TOOLS
#include config/makefile.geoproject

# add up all define flags
DEFINE_FLAGS = $(MAIN_DEFINES) $(SLATEC_DEFINES) $(PETSC_DEFINES) \
	$(PGPLOT_DEFINES) $(SUPERLU_DEFINES) $(GEOPROJECT_DEFINES)
# defines and pgplot flags
FLAGS = $(DEFINE_FLAGS) $(PGPLOT_INCLUDES) $(SLATEC_INCLUDES) $(LOCAL_INCLUDES) \
	$(SUPERLU_INCLUDES) $(GEOPROJECT_INCLUDES) $(PETSC_INCLUDES) 
# C and FORTRAN compiler specific flags, add them to the 
# other flags
# optional FFTW backend for the fully dynamic tables: set
#   FFTW_DEFINES = -DUSE_FFTW -I<fftw include dir>
#   FFTW_LIBS    = -L<fftw lib dir> -lfftw3
# in the machine config; the built-in power-of-two FFT is used otherwise
FFTW_DEFINES ?=
FFTW_LIBS ?=
CFLAGS =   $(FLAGS) $(SCARGS)   $(MACHINE_DEFINES) $(FFTW_DEFINES)
FFLAGS =   $(FLAGS) $(SFARGS)   $(MACHINE_DEFINES)  $(OPENMP_FLAGS)
F90FLAGS = $(FLAGS) $(SF90ARGS) $(MACHINE_DEFINES)


#
# list of object files
#
# solve mode dependend, ie. one for each mode of accesing the
# interaction matrix (improved speed, one would hope)
SMD_OBJS = $(ODIR)/solve_mode_dependent_1.o	\
	$(ODIR)/solve_mode_dependent_2.o	\
	$(ODIR)/solve_mode_dependent_3.o	\
	$(ODIR)/solve_mode_dependent_4.o 

#
# matrix solver 
#
MATRIX_SOLVER_OBJS = $(ODIR)/numrec_svd_routines.o $(ODIR)/nnls_lawson.o	\
	$(ODIR)/nnls.o $(ODIR)/svd.o $(ODIR)/solve.o		\
	$(ODIR)/lusolve.o $(ODIR)/sparse_solve.o \
	$(ODIR)/ilaenv_wrapper.o

MATRIX_SOLVER_OBJS_DEBUG = $(MATRIX_SOLVER_OBJS:.o=.dbg.o)

#
# triangular dislocation routines
#

TRI_GREEN_OBJS = $(ODIR)/tdstresshs.o  $(ODIR)/tddisphs.o   $(ODIR)/tdstress_hbi.o 

TRI_GREEN_OBJS_DEBUG = $(TRI_GREEN_OBJS:.o=.dbg.o)

# list of objects for patch i/o. these also include
# all object files that deal with interaction coefficients
# since we might want to check for fatal interaction 
# setups. 
#
PATCH_IO_OBJS = $(ODIR)/divide_fault_in_patches.o $(ODIR)/sparse.o	\
	$(ODIR)/sparse_nr.o $(ODIR)/randomize_list.o			\
	$(ODIR)/print_patch_geometry.o $(SMD_OBJS) $(ODIR)/llgeo.o	\
	$(ODIR)/geometry.o $(ODIR)/fltcopy.o		\
	$(ODIR)/check_interaction.o $(ODIR)/eval_2dsegment.o		\
	$(ODIR)/eval_okada.o $(ODIR)/tdd_coeff.o $(ODIR)/rhs.o		\
	$(ODIR)/eval_green.o $(ODIR)/eval_triangle_nw.o			\
	$(ODIR)/eval_iquad.o $(ODIR)/eval_triangle_tgf.o \
	$(ODIR)/interact_matrix_assembly.o  $(ODIR)/kdtree.o   $(ODIR)/mysincos.o 	\
	$(OKROUTINE) $(ODIR)/fracture_criterion.o			\
	$(ODIR)/myopen.o  $(ODIR)/randgen.o \
	$(ODIR)/string_compare.o  $(TRI_GREEN_OBJS)

PATCH_IO_OBJS_DEBUG = $(PATCH_IO_OBJS:.o=.dbg.o)
PATCH_IO_OBJS_SGL = $(PATCH_IO_OBJS:.o=.sgl.o)
#
#
#
# objects for the main input routines of interact
# by some chance, the solver routines are referenced, too
#
# will go to libinput.a
#
INPUT_OBJS = $(ODIR)/read_boundary_conditions.o $(ODIR)/read_fltdat.o \
	$(ODIR)/read_geometry.o $(ODIR)/init.o $(ODIR)/help_and_comments.o	\
	$(ODIR)/output.o $(ODIR)/input.o $(ODIR)/matrixio.o			\
	$(ODIR)/calc_spatial_correlation.o	$(ODIR)/stress_aux.o		\
	$(ODIR)/quake.o  $(ODIR)/restart.o $(POBJS)
INPUT_OBJS_SGL = $(INPUT_OBJS:.o=.sgl.o)
INPUT_OBJS_DEBUG = $(INPUT_OBJS:.o=.dbg.o)

#
# list of objects for the main program, interact
INTERACT_OBJS = $(ODIR)/rupture.o $(ODIR)/interact_main.o \
	$(ODIR)/adjust_time_step.o  $(ODIR)/terminate.o \
	$(ODIR)/calc_stress.o $(MATRIX_SOLVER_OBJS)
# debug version
INTERACT_OBJS_DEBUG = $(INTERACT_OBJS:.o=.dbg.o)
# single prec version
INTERACT_OBJS_SGL = $(INTERACT_OBJS:.o=.sgl.o)


#
# objects for rsf_solve
# the rsf_* sources live in src/rsf_solve/ (VPATH); rsf_fd.o and fd_fft.o
# are the fully dynamic extension, inert unless -fd_mode is given
# 3-D dynamic phases, by part of the method
FD3D_OBJS = $(ODIR)/fd3d_kernels.o $(ODIR)/fd3d_tables.o $(ODIR)/fd3d_march.o $(ODIR)/fd3d_layer.o $(ODIR)/fd3d_surf.o \
	$(ODIR)/fd3d_pair.o $(ODIR)/fd3d_multi.o $(ODIR)/fd3d_msurf.o $(ODIR)/fd3d_strips.o
FD_OBJS = $(ODIR)/fd_opts.o $(ODIR)/fd_fit.o $(ODIR)/fd_fft.o $(ODIR)/fd_kernels.o $(ODIR)/fd_hpdwn.o $(ODIR)/fd_hpcdh.o $(ODIR)/tdd_coeff.o $(ODIR)/fd_series_coeffs.o \
	$(ODIR)/fd_tables.o $(ODIR)/fd_segments.o $(ODIR)/fd_march.o $(ODIR)/fd_band.o $(FD3D_OBJS)
RSF_SOLVE_OBJS = $(ODIR)/rsf_solve.o $(ODIR)/rsf_engine.o $(ODIR)/rsf_imex.o \
	$(ODIR)/rsf_init.o $(ODIR)/rsf_output.o $(ODIR)/rsf_checkpoint.o $(ODIR)/rsf_ve.o \
	$(ODIR)/rsf_fd.o $(ODIR)/rsf_fd_output.o $(FD_OBJS) $(VE_OBJS)

#
# objects for randomflt
RANDOMFLT_OBJS = $(ODIR)/randomflt.o $(ODIR)/compare_fault.o	\
	$(ODIR)/tritri.o $(ODIR)/far_enough.o
#
# objects for generate_random_2d
GENERATE_RANDOM_2D_OBJS = $(ODIR)/generate_random_2d.o $(ODIR)/compare_fault.o	\
	$(ODIR)/tritri.o $(ODIR)/far_enough.o

#
# objects for randomize_strike
RANDOMIZE_STRIKE_OBJS = $(ODIR)/randomize_strike.o \
	$(ODIR)/tritri.o $(ODIR)/far_enough.o	\
	$(ODIR)/compare_fault.o
#
# objects for the GPS velocity/crustal block inversion program
# blockinvert
BLOCKINVERT_OBJS = $(ODIR)/block_read_bflt.o \
	$(ODIR)/block_matrix.o $(ODIR)/block_read_euler.o	\
	$(ODIR)/read_stress_observations.o $(ODIR)/block_read_gps.o $(ODIR)/svd.o \
	$(ODIR)/eigensystem.o $(ODIR)/block_solve.o $(ODIR)/solve.o $(ODIR)/nnls.o		\
	$(ODIR)/levmarq_numrec.o $(ODIR)/block_output.o  $(ODIR)/numrec_svd_routines.o \
	$(ODIR)/block_stress.o $(ODIR)/block_levmarq.o

BLOCKINVERT_SPH_OBJS = $(ODIR)/block_read_bflt.sph.o \
	$(ODIR)/solve.o  $(ODIR)/nnls.o  $(ODIR)/svd.o	 \
	$(ODIR)/block_read_euler.sph.o  $(ODIR)/lusolve.o \
	$(ODIR)/block_matrix.sph.o $(ODIR)/numrec_svd_routines.o	\
	$(ODIR)/block_read_gps.sph.o $(ODIR)/nnls_lawson.o \
	$(ODIR)/read_stress_observations.sph.o	\
	$(ODIR)/block_solve.sph.o 	$(ODIR)/ilaenv_wrapper.o	\
	$(ODIR)/eigensystem.o 	 \
	$(ODIR)/levmarq_numrec.o $(ODIR)/block_output.sph.o  \
	$(ODIR)/block_stress.sph.o $(ODIR)/block_levmarq.o 

FSTRESS2HOR_OBJS = $(ODIR)/block_read_gps.sph.o $(ODIR)/svd.o $(ODIR)/numrec_svd_routines.o \
	$(ODIR)/block_output.o $(ODIR)/block_matrix.o	$(ODIR)/ilaenv_wrapper.o \
	$(ODIR)/eigensystem.o $(ODIR)/block_read_bflt.o  \
	$(ODIR)/block_stress.o $(ODIR)/block_solve.o	

# visco-elastic Prony machinery
#
VE_OBJS = $(ODIR)/prony_kernel.o 

#
# 
# include dependencies for all source codes
#
GEN_P_INC = src/includes/interact.h src/includes/precision_single.h \
	src/includes/precision_double.h src/includes/fortran_constants.h \
	src/includes/structures.h src/includes/macros.h \
	src/includes/auto_proto.h src/includes/auto_proto.sgl.h \
	src/includes/fortran_proto.h src/includes/rsf.h \
	src/includes/filenames.h src/includes/properties.h \
	src/block/blockinvert.h src/block/blockinvert_structures.h \
	src/includes/constants.h

LIBLIST = $(ODIR)/libpatchio.a $(ODIR)/libinput.a $(EISPACK_DIR)/libmyeis.a $(TGF_LIB)
LIBLIST_DEBUG = $(ODIR)/libpatchio.dbg.a $(ODIR)/libinput.dbg.a $(EISPACK_DIR)/libmyeis.a $(TGF_LIB)
LIBLIST_SGL = 	$(ODIR)/libpatchio.sgl.a $(ODIR)/libinput.sgl.a

OLD_MATRIX_LIBS =	 $(SLATEC_LIBS) $(SUPERLU_LIBS)  

#
# libraries, also linker flags
#
LIBS = $(MY_LIBDIR_SPEC)$(ODIR)/    -linput -lpatchio  $(TGF_LIB) $(MATHLIBS) 

LIBS_SGL = $(MY_LIBDIR_SPEC)$(ODIR)/     -linput.sgl -lpatchio.sgl $(TGF_LIB)  $(MATHLIBS) 

LIBS_DEBUG = $(MY_LIBDIR_SPEC)$(ODIR)/     -linput.dbg -lpatchio.dbg $(TGF_LIB)  $(MATHLIBS) 

#
# list of all programs in groups
#

all:  libraries main_prog tools converters geom_converters

really_all: all debug_libraries  rsf_testing relax testing $(BDIR)/$(INTERACT_BINARY_NAME).sgl  \
	analysis geographic_tools $(BDIR)/$(INTERACT_BINARY_NAME).dbg
#	pgplot_progs block_tools

main_prog: $(BDIR)/$(INTERACT_BINARY_NAME) $(BDIR)/rsf_solve


tools: misc_tools random_geom_tools random_prop_tools

misc_tools: $(BDIR)/makefault $(BDIR)/calc_interaction_matrix $(BDIR)/calc_design_matrix \
		$(BDIR)/project_stress $(BDIR)/calc_eigen_from_cart_stress   \
	$(BDIR)/check_feedback $(BDIR)/fit_simple_stress_from_cart  $(BDIR)/petsc_simple_solve \
	$(BDIR)/calc_cart_from_eigen_stress $(BDIR)/compress_interaction_matrix \
	$(BDIR)/sort_events $(BDIR)/generate_slipdia

random_geom_tools:  $(BDIR)/randomflt  $(BDIR)/generate_random_2d \
	$(BDIR)/randomize_strike 

random_prop_tools: $(BDIR)/create_random_stress_file \
	$(BDIR)/create_random_mu_file $(BDIR)/calc_stress_stat

relax: $(BDIR)/relax_fault $(BDIR)/relax_fault_ve $(BDIR)/ve_sp_cycle 

block_tools: $(BDIR)/block_checkflt $(BDIR)/block_evaluate_solution 

geographic_tools: $(GEO_TOOLS) 

analysis: $(BDIR)/mspectral
#$(BDIR)/patch2geom : geomview, outdated

converters: $(BDIR)/patch2xyz   $(BDIR)/patch2vtk $(BDIR)/patch2bc \
	$(BDIR)/patch2vertices $(BDIR)/patch2group $(BDIR)/patch2area  \
	$(BDIR)/patch2xyzvec # $(BDIR)/patch2poly3d $(BDIR)/patch2dis3d

geom_converters: $(BDIR)/points2patch $(BDIR)/tri2patch  $(BDIR)/patchquad2patchtri 

#testing:  $(ODIR)/test_triangle_stress $(ODIR)/test_triangle_stress $(ODIR)/noda_crack_test

testing:	$(BDIR)/noda_crack_test $(BDIR)/ve_check $(BDIR)/ve_laplace_check \
	$(BDIR)/ve_layered_check $(BDIR)/ve_pom_compare $(BDIR)/ve_pom_compare2 \
	$(BDIR)/ve_uniform_3d

# tests of the rsf_solve extensions (src/testing/rsf_solve)
rsf_testing: $(BDIR)/test_fd_fft $(BDIR)/test_fd_rsf $(BDIR)/test_fd_hplap $(BDIR)/test_fd_hpdwn $(BDIR)/test_fd_hpdwn_batch $(BDIR)/test_fd_dense $(BDIR)/test_fd_tables $(BDIR)/test_fd_segments $(BDIR)/fd_dynamic $(BDIR)/fd3d_test

# 3-D extension (standalone so far): kernels, tables, marcher and its test driver
$(BDIR)/fd3d_test: $(ODIR)/fd3d_test.o $(ODIR)/fd3d_h6_checks.o $(FD3D_OBJS) $(ODIR)/fd_fit.o $(ODIR)/fd_fft.o $(ODIR)/fd_opts.o $(GEN_P_INC)
	$(CC) $(ODIR)/fd3d_test.o $(ODIR)/fd3d_h6_checks.o $(FD3D_OBJS) $(ODIR)/fd_fit.o $(ODIR)/fd_fft.o $(ODIR)/fd_opts.o -o $(BDIR)/fd3d_test $(FFTW_LIBS) $(MATHLIBS) -lm $(LDFLAGS)

# explicit header dependencies of the fully dynamic sources (the generic
# pattern rules only depend on the .c file and GEN_P_INC), so that a change
# to an fd header rebuilds the objects that include it
# (all of rsf_solve: an object with an older struct fd_vars reads wrong members without any message)
FD_HEADERS = src/includes/fd.h src/includes/fd_march.h src/includes/fd_tables.h src/includes/fd3d.h src/includes/fd3d_internal.h \
	src/includes/fd_segments.h src/includes/fd_fft.h src/includes/fd_kernels.h \
	src/includes/fd_opts.h src/includes/fd_fit.h src/includes/fd_hpcdh.h src/includes/fd_hpdwn.h
$(RSF_SOLVE_OBJS) $(ODIR)/fd_dynamic.o \
	$(ODIR)/test_fd_fft.o $(ODIR)/test_fd_dense.o $(ODIR)/test_fd_rsf.o $(ODIR)/test_fd_hplap.o $(ODIR)/test_fd_hpdwn.o $(ODIR)/test_fd_hpdwn_batch.o $(ODIR)/test_fd_tables.o $(ODIR)/test_fd_segments.o \
	$(FD3D_OBJS) $(ODIR)/fd3d_test.o $(ODIR)/fd3d_h6_checks.o: $(FD_HEADERS)

$(BDIR)/fd_dynamic: $(ODIR)/fd_dynamic.o $(FD_OBJS) $(GEN_P_INC)
	$(CC) $(ODIR)/fd_dynamic.o $(FD_OBJS) -o $(BDIR)/fd_dynamic $(FFTW_LIBS) $(MATHLIBS) $(LDFLAGS)

$(BDIR)/test_fd_fft: $(ODIR)/test_fd_fft.o $(ODIR)/fd_fft.o $(GEN_P_INC)
	$(CC) $(ODIR)/test_fd_fft.o $(ODIR)/fd_fft.o -o $(BDIR)/test_fd_fft $(FFTW_LIBS) -lm $(LDFLAGS)

$(BDIR)/test_fd_hpdwn_batch: $(ODIR)/test_fd_hpdwn_batch.o $(FD_OBJS) $(GEN_P_INC)
	$(CC) $(ODIR)/test_fd_hpdwn_batch.o $(FD_OBJS) -o $(BDIR)/test_fd_hpdwn_batch $(FFTW_LIBS) $(MATHLIBS) $(LDFLAGS)

# includes fd_hpcdh.c, so it is linked without FD_OBJS
$(BDIR)/test_fd_hplap: $(ODIR)/test_fd_hplap.o $(ODIR)/fd_opts.o $(ODIR)/tdd_coeff.o
	$(CC) $(ODIR)/test_fd_hplap.o $(ODIR)/fd_opts.o $(ODIR)/tdd_coeff.o -o $(BDIR)/test_fd_hplap $(MATHLIBS) $(LDFLAGS)

$(BDIR)/test_fd_rsf: $(ODIR)/test_fd_rsf.o $(FD_OBJS) $(GEN_P_INC)
	$(CC) $(ODIR)/test_fd_rsf.o $(FD_OBJS) -o $(BDIR)/test_fd_rsf $(FFTW_LIBS) $(MATHLIBS) $(LDFLAGS)

$(BDIR)/test_fd_hpdwn: $(ODIR)/test_fd_hpdwn.o $(FD_OBJS) $(GEN_P_INC)
	$(CC) $(ODIR)/test_fd_hpdwn.o $(FD_OBJS) -o $(BDIR)/test_fd_hpdwn $(FFTW_LIBS) $(MATHLIBS) $(LDFLAGS)

$(BDIR)/test_fd_dense: $(ODIR)/test_fd_dense.o $(FD_OBJS) $(GEN_P_INC)
	$(CC) $(ODIR)/test_fd_dense.o $(FD_OBJS) -o $(BDIR)/test_fd_dense $(FFTW_LIBS) $(MATHLIBS) $(LDFLAGS)

$(BDIR)/test_fd_tables: $(ODIR)/test_fd_tables.o $(FD_OBJS) $(GEN_P_INC)
	$(CC) $(ODIR)/test_fd_tables.o $(FD_OBJS) -o $(BDIR)/test_fd_tables $(FFTW_LIBS) $(MATHLIBS) $(LDFLAGS)

$(BDIR)/test_fd_segments: $(ODIR)/test_fd_segments.o $(ODIR)/fd_segments.o $(GEN_P_INC)
	$(CC) $(ODIR)/test_fd_segments.o $(ODIR)/fd_segments.o -o $(BDIR)/test_fd_segments -lm $(LDFLAGS)


matrix_test_progs: $(BDIR)/test_sparse $(BDIR)/test_optimize $(BDIR)/test_solvers \
	$(BDIR)/ex_dense

pgplot_progs:  $(BDIR)/plotevents $(BDIR)/read_bin_events 

#
# some special targets
#

clean: 
	rm -rf $(ODIR)/*.o $(ODIR)/*.a  

dist_clean:		
	rm -rf  $(ODIR)/*.o $(ODIR)/*.a $(BDIR)/* src/includes/auto_proto.h src/includes/auto_proto.sgl.h


# individual programs

$(BDIR)/$(INTERACT_BINARY_NAME): $(OBJ) $(GEN_P_INC) $(LIBLIST) $(PETSC_OBJS) $(INTERACT_OBJS)
	$(MPILD) $(OBJ) -o $(BDIR)/$(INTERACT_BINARY_NAME)  $(INTERACT_OBJS) $(PETSC_OBJS) \
	$(EXT_HMAT_LIBS) $(PETSC_LIBS) $(LIBS) $(PGLIBS) $(OLD_MATRIX_LIBS)   $(LDFLAGS)

$(BDIR)/$(INTERACT_BINARY_NAME).sgl: $(OBJ_SGL) $(GEN_P_INC)  $(PETSC_OBJS) \
	$(LIBLIST_SGL) $(INTERACT_OBJS_SGL)
	$(MPILD) $(OBJ_SGL) -o $(BDIR)/$(INTERACT_BINARY_NAME).sgl $(INTERACT_OBJS_SGL) \
		$(PETSC_OBJS) $(PETSC_LIBS) $(EXT_HMAT_LIBS) $(LIBS_SGL) $(PGLIBS)  \
		$(OLD_MATRIX_LIBS)   $(LDFLAGS) 

$(BDIR)/$(INTERACT_BINARY_NAME).dbg: $(OBJ_DEBUG) $(GEN_P_INC)  $(PETSC_OBJS) $(LIBLIST_DEBUG) \
	$(INTERACT_OBJS_DEBUG)
	$(MPILD) $(OBJ_DEBUG) -o $(BDIR)/$(INTERACT_BINARY_NAME).dbg $(INTERACT_OBJS_DEBUG) \
		$(PETSC_OBJS) $(PETSC_LIBS) $(EXT_HMAT_LIBS) $(LIBS_DEBUG) $(PGLIBS)  \
		$(OLD_MATRIX_LIBS)   $(LDFLAGS) 


$(BDIR)/ve_check: $(ODIR)/ve_check.o $(VE_OBJS) $(GEN_P_INC)  $(LIBLIST)   
	$(MPILD) $(ODIR)/ve_check.o $(VE_OBJS) $(MY_LIBDIR_SPEC)$(ODIR)/  \
	-o $(BDIR)/ve_check $(LIBS)  $(LDFLAGS)

$(BDIR)/ve_uniform_3d: $(ODIR)/ve_uniform_3d.o $(VE_OBJS) $(GEN_P_INC)  $(LIBLIST)
	$(MPILD) $(ODIR)/ve_uniform_3d.o $(VE_OBJS) $(MY_LIBDIR_SPEC)$(ODIR)/  \
	-o $(BDIR)/ve_uniform_3d $(LIBS)  $(LDFLAGS)

$(BDIR)/ve_laplace_check: $(ODIR)/ve_laplace_check.o $(VE_OBJS) $(GEN_P_INC) $(LIBLIST) 
	$(MPILD) $(ODIR)/ve_laplace_check.o $(VE_OBJS) $(MY_LIBDIR_SPEC)$(ODIR)/  \
	-o $(BDIR)/ve_laplace_check $(LIBS)  $(LDFLAGS)

$(BDIR)/relax_fault_ve: $(ODIR)/relax_fault_ve.o $(VE_OBJS) $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/relax_fault_ve.o $(VE_OBJS) $(MY_LIBDIR_SPEC)$(ODIR)/  \
	-o $(BDIR)/relax_fault_ve $(LIBS)  $(LDFLAGS)

$(BDIR)/ve_sp_cycle: $(ODIR)/ve_sp_cycle.o $(VE_OBJS) $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/ve_sp_cycle.o $(VE_OBJS) $(MY_LIBDIR_SPEC)$(ODIR)/  \
	-o $(BDIR)/ve_sp_cycle $(LIBS)  $(LDFLAGS)

$(BDIR)/ve_layered_check: $(ODIR)/ve_layered_check.o $(VE_OBJS) $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/ve_layered_check.o $(VE_OBJS) $(MY_LIBDIR_SPEC)$(ODIR)/ \
	-o $(BDIR)/ve_layered_check $(LIBS)  $(LDFLAGS)

$(BDIR)/ve_pom_compare2: $(ODIR)/ve_pom_compare2.o $(VE_OBJS) $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/ve_pom_compare2.o $(VE_OBJS) $(MY_LIBDIR_SPEC)$(ODIR)/ \
	-o $(BDIR)/ve_pom_compare2 $(LIBS)  $(LDFLAGS)

$(BDIR)/ve_pom_compare: $(ODIR)/ve_pom_compare.o $(VE_OBJS) $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/ve_pom_compare.o $(VE_OBJS) $(MY_LIBDIR_SPEC)$(ODIR)/ \
	-o $(BDIR)/ve_pom_compare $(LIBS)  $(LDFLAGS)

$(BDIR)/relax_fault: $(OBJ) $(GEN_P_INC) $(LIBLIST) $(PETSC_OBJS)   $(ODIR)/relax_fault.o
	$(MPILD) $(OBJ) -o $(BDIR)/relax_fault  $(ODIR)/relax_fault.o $(PETSC_OBJS)  \
	$(EXT_HMAT_LIBS) $(PETSC_LIBS) $(LIBS) $(PGLIBS) $(OLD_MATRIX_LIBS)   $(LDFLAGS)

$(ODIR)/test_triangle_stress: $(T2OBJ) $(GEN_P_INC)  $(LIBLIST)  $(TRI_GREEN_OBJS)
	$(MPILD) $(LDFLAGS) $(T2OBJ) $(TRI_GREEN_OBJS) -o $(BDIR)/test_triangle_stress \
	  $(TRI_GREEN_OBJS) $(PETSC_LIBS) $(LIBS) $(PGLIBS)    $(OLD_MATRIX_LIBS)  $(LDFLAGS)

$(BDIR)/randomflt: $(RANDOMFLT_OBJS)  $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(RANDOMFLT_OBJS) \
	-o $(BDIR)/randomflt $(LIBS)  $(LDFLAGS)

$(BDIR)/generate_random_2d: $(GENERATE_RANDOM_2D_OBJS)  $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)  $(GENERATE_RANDOM_2D_OBJS) \
	-o $(BDIR)/generate_random_2d $(LIBS) $(LDFLAGS)

$(BDIR)/patchquad2patchtri: $(ODIR)/patchquad2patchtri.o $(GEN_P_INC) $(ODIR)/read_geometry.o \
	 $(LIBLIST) 
	$(MPILD) $(ODIR)/read_geometry.o \
		$(ODIR)/libpatchio.a $(ODIR)/patchquad2patchtri.o \
		-o $(BDIR)/patchquad2patchtri  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS)  $(LDFLAGS)  

$(BDIR)/patch2xyz: $(ODIR)/patch2xyz.o $(GEN_P_INC) $(ODIR)/read_geometry.o \
	 $(LIBLIST) 
	$(MPILD)  $(ODIR)/read_geometry.o \
		$(ODIR)/libpatchio.a $(ODIR)/patch2xyz.o \
		-o $(BDIR)/patch2xyz  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS)  $(LDFLAGS) 

$(BDIR)/patch2area: $(ODIR)/patch2area.o $(GEN_P_INC) $(ODIR)/read_geometry.o \
	 $(LIBLIST) 
	$(MPILD)  $(ODIR)/read_geometry.o \
		$(ODIR)/libpatchio.a $(ODIR)/patch2area.o \
		-o $(BDIR)/patch2area  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS)  $(LDFLAGS) 

$(BDIR)/patch2xyzvec: $(ODIR)/patch2xyzvec.o $(GEN_P_INC) \
	$(ODIR)/read_geometry.o $(LIBLIST) 
	$(MPILD)  $(ODIR)/read_geometry.o \
		$(ODIR)/libpatchio.a $(ODIR)/patch2xyzvec.o \
		-o $(BDIR)/patch2xyzvec  $(LIBS) \
	 $(OLD_MATRIX_LIBS) $(PGLIBS)  $(LDFLAGS)

$(BDIR)/patch2poly3d: $(ODIR)/patch2poly3d.o $(GEN_P_INC) $(ODIR)/read_geometry.o $(LIBLIST)
	$(MPILD) $(LDFLAGS)  $(ODIR)/read_geometry.o \
		$(ODIR)/libpatchio.a $(ODIR)/patch2poly3d.o \
		-o $(BDIR)/patch2poly3d \
		$(PETSC_LIBS) $(LIBS) $(PGLIBS)    $(OLD_MATRIX_LIBS) 

$(BDIR)/patch2dis3d: $(ODIR)/patch2dis3d.o $(GEN_P_INC) \
	$(ODIR)/read_geometry.o $(LIBLIST) 
	$(MPILD) $(LDFLAGS)  $(ODIR)/read_geometry.o $(ODIR)/patch2dis3d.o \
		-o $(BDIR)/patch2dis3d  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS)

$(BDIR)/points2patch: $(ODIR)/points2patch.o  $(ODIR)/fit_plane.o $(ODIR)/libpatchio.a $(GEN_P_INC)  \
	 $(LIBLIST) 
	$(MPILD) $(ODIR)/points2patch.o $(ODIR)/libpatchio.a \
		$(ODIR)/fit_plane.o \
		-o $(BDIR)/points2patch  $(LIBS)  $(MATHLIBS) $(LDFLAGS)   

$(BDIR)/create_random_stress_file: $(ODIR)/create_random_stress_file.o \
	$(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/create_random_stress_file.o \
		-o $(BDIR)/create_random_stress_file  \
	$(LIBS)   $(OLD_MATRIX_LIBS) $(PGLIBS) $(LDFLAGS)

$(BDIR)/calc_stress_stat: $(ODIR)/calc_stress_stat.o $(ODIR)/read_geometry.o \
	$(GEN_P_INC)  $(LIBLIST) $(ODIR)/calc_spatial_correlation.o
	$(MPILD)   $(ODIR)/read_geometry.o \
		$(ODIR)/libpatchio.a $(ODIR)/calc_spatial_correlation.o \
		$(ODIR)/calc_stress_stat.o -o $(BDIR)/calc_stress_stat  \
	$(LIBS)   $(OLD_MATRIX_LIBS) $(PGLIBS) $(LDFLAGS)  

$(BDIR)/create_random_mu_file: $(ODIR)/create_random_mu_file.o \
	 $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)  $(ODIR)/create_random_mu_file.o \
		 -o $(BDIR)/create_random_mu_file  \
	$(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS) $(LDFLAGS)  

$(BDIR)/tri2patch: $(ODIR)/tri2patch.o $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)   $(ODIR)/tri2patch.o \
		-o $(BDIR)/tri2patch  $(LIBS)  $(LDFLAGS)


$(BDIR)/patch2geom: $(ODIR)/read_geometry.o $(ODIR)/patch2geom.o $(GEN_P_INC) \
	 $(LIBLIST) 
	$(MPILD)   $(ODIR)/read_geometry.o  $(ODIR)/patch2geom.o \
		-o $(BDIR)/patch2geom  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS) $(LDFLAGS)

$(BDIR)/patch2vtk: $(ODIR)/read_geometry.o $(ODIR)/patch2vtk.o $(GEN_P_INC) \
	 $(LIBLIST) 
	$(MPILD) $(ODIR)/read_geometry.o  $(ODIR)/patch2vtk.o \
		-o $(BDIR)/patch2vtk  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS)  $(LDFLAGS) 

$(BDIR)/patch2bc: $(ODIR)/patch2bc.o $(ODIR)/read_geometry.o $(GEN_P_INC)  \
	$(LIBLIST) 
	$(MPILD)  $(ODIR)/read_geometry.o \
		$(ODIR)/patch2bc.o -o $(BDIR)/patch2bc  $(LIBS) \
		  $(OLD_MATRIX_LIBS) $(PGLIBS)	  $(LDFLAGS)

$(BDIR)/patch2vertices:  $(ODIR)/read_geometry.o $(ODIR)/patch2vertices.o \
	$(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)    $(ODIR)/read_geometry.o $(ODIR)/patch2vertices.o \
		-o $(BDIR)/patch2vertices  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS) $(LDFLAGS)

$(BDIR)/patch2group:   $(ODIR)/patch2group.o $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)   $(ODIR)/patch2group.o \
		-o $(BDIR)/patch2group  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS)  $(LDFLAGS)

$(BDIR)/randomize_strike: $(RANDOMIZE_STRIKE_OBJS)  $(GEN_P_INC)
	$(MPILD)  $(RANDOMIZE_STRIKE_OBJS) \
	-o $(BDIR)/randomize_strike $(LIBS) $(LDFLAGS)


$(BDIR)/makefault: $(ODIR)/makefault.o   $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)  $(ODIR)/makefault.o  \
	-o $(BDIR)/makefault $(LIBS)  $(LDFLAGS)

$(BDIR)/sort_events: $(ODIR)/sort_events.o $(ODIR)/myopen.o $(GEN_P_INC)  $(LIBLIST) 
	$(LD) $(LDFLAGS)  $(ODIR)/sort_events.o  $(ODIR)/myopen.o \
	-o $(BDIR)/sort_events $(LIBS)

$(BDIR)/check_feedback:  $(ODIR)/check_feedback.o  $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)  $(ODIR)/check_feedback.o \
		-o $(BDIR)/check_feedback  $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS) $(LDFLAGS) 

$(BDIR)/mspectral: $(ODIR)/mspectral.o  src/includes/interact.h $(ODIR)/myopen.o $(ODIR)/period.o
	$(LD) $(LDFLAGS)  $(ODIR)/mspectral.o $(ODIR)/myopen.o $(ODIR)/period.o \
		-o $(BDIR)/mspectral  $(LIBS)

$(BDIR)/calc_interaction_matrix:  $(ODIR)/calc_interaction_matrix.o $(GEN_P_INC) $(LIBLIST)
	 $(MPILD)  $(ODIR)/calc_interaction_matrix.o  \
	-o $(BDIR)/calc_interaction_matrix $(LIBS)  \
		$(PGLIBS) $(OLD_MATRIX_LIBS)  $(LDFLAGS)

$(ODIR)/hmmvp_c_shim.o: hmmvp_c_shim.cpp
	$(MPICXX) -std=c++14 $(OPTIM_FLAGS) \
	-fPIC $(HMMVP_INC) $(DEFINE_FLAGS) -c $< -o $(ODIR)/hmmvp_c_shim.o

# BigWham shim (only built when BIGWHAM_OBJS is non-empty, see config/makefile.petsc).
# C++17 because BigWham/IL require it.
$(ODIR)/bigwham_shim.o: bigwham_shim.cc
	$(MPICXX) -std=c++17 $(OPTIM_FLAGS) \
	-fPIC $(BIGWHAM_INC) $(DEFINE_FLAGS) -c $< -o $(ODIR)/bigwham_shim.o

$(BDIR)/compress_interaction_matrix: $(ODIR)/compress_interaction_matrix.o \
	 $(ODIR)/interact_matrix_assembly.o $(PETSC_OBJS) \
	$(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)   $(ODIR)/compress_interaction_matrix.o \
	$(PETSC_OBJS) 	 $(ODIR)/interact_matrix_assembly.o  \
	-o $(BDIR)/compress_interaction_matrix $(LIBS) $(PETSC_LIBS) \
	$(EXT_HMAT_LIBS) $(PGLIBS)   $(LDFLAGS)

$(BDIR)/petsc_simple_solve: $(ODIR)/petsc_simple_solve.o  \
	$(ODIR)/interact_matrix_assembly.o  $(GEN_P_INC) $(LIBLIST) $(PETSC_OBJS)
	$(MPILD)   $(ODIR)/petsc_simple_solve.o $(PETSC_OBJS)    \
	 $(ODIR)/interact_matrix_assembly.o  \
	-o $(BDIR)/petsc_simple_solve $(LIBS) $(PETSC_LIBS) \
	$(EXT_HMAT_LIBS) $(PGLIBS)   $(LDFLAGS)

$(BDIR)/rsf_solve: $(RSF_SOLVE_OBJS)  \
	$(ODIR)/interact_matrix_assembly.o  $(PETSC_OBJS) $(GEN_P_INC) $(LIBLIST)   
	$(MPILD)   $(RSF_SOLVE_OBJS) $(PETSC_OBJS)  \
	 $(ODIR)/interact_matrix_assembly.o  \
	-o $(BDIR)/rsf_solve $(LIBS) $(PETSC_LIBS)  $(EXT_HMAT_LIBS) $(LDFLAGS)


$(BDIR)/calc_design_matrix: $(ODIR)/calc_design_matrix.o  \
	 $(GEN_P_INC) \
	 $(LIBLIST) 
	$(MPILD)  $(ODIR)/calc_design_matrix.o   \
	 \
	-o $(BDIR)/calc_design_matrix $(LIBS)  \
		$(PGLIBS) $(OLD_MATRIX_LIBS) $(LDFLAGS)


$(BDIR)/test_sparse: $(ODIR)/test_sparse.o  $(GEN_P_INC)  $(LIBLIST) 
	$(LD) $(LDFLAGS)  $(ODIR)/test_sparse.o  \
	-o $(BDIR)/test_sparse  $(OLD_MATRIX_LIBS) $(PGLIBS) $(LIBS)

$(BDIR)/test_optimize: $(ODIR)/test_optimize.o $(ODIR)/optimize.o  \
	$(GEN_P_INC)  $(LIBLIST) 
	$(LD) $(LDFLAGS)  $(ODIR)/test_optimize.o \
	 $(ODIR)/optimize.o  \
	-o $(BDIR)/test_optimize $(LIBS)  $(OLD_MATRIX_LIBS) $(PGLIBS)

$(BDIR)/test_solvers: $(ODIR)/test_solvers.o $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(LDFLAGS)  $(ODIR)/test_solvers.o \
	-o $(BDIR)/test_solvers $(PETSC_LIBS) $(LIBS)  \
	$(OLD_MATRIX_LIBS) $(PGLIBS) 

$(BDIR)/ex_dense: $(ODIR)/ex_dense_v2.o $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(LDFLAGS)  $(ODIR)/ex_dense_v2.o \
	-o $(BDIR)/ex_dense $(PETSC_LIBS) $(LIBS)  \
	$(OLD_MATRIX_LIBS) $(PGLIBS) 

$(BDIR)/project_stress: $(ODIR)/project_stress.o $(ODIR)/mysincos.o \
	$(ODIR)/llgeo.o $(ODIR)/geometry.o  $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)  $(ODIR)/project_stress.o  $(ODIR)/llgeo.o \
	$(ODIR)/mysincos.o $(ODIR)/geometry.o \
	-o $(BDIR)/project_stress $(LIBS) $(LDFLAGS)

$(BDIR)/generate_slipdia: $(ODIR)/generate_slipdia.o $(ODIR)/mysincos.o \
	$(ODIR)/llgeo.o $(ODIR)/geometry.o  $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/generate_slipdia.o  $(ODIR)/llgeo.o \
	$(ODIR)/mysincos.o $(ODIR)/geometry.o \
	-o $(BDIR)/generate_slipdia $(LIBS) $(LDFLAGS)

$(BDIR)/calc_eigen_from_cart_stress: $(ODIR)/calc_eigen_from_cart_stress.o $(ODIR)/mysincos.o \
		$(ODIR)/llgeo.o $(ODIR)/geometry.o  $(ODIR)/eigensystem.o \
		$(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/calc_eigen_from_cart_stress.o  $(ODIR)/llgeo.o \
		$(ODIR)/mysincos.o $(ODIR)/geometry.o $(ODIR)/eigensystem.o \
		-o $(BDIR)/calc_eigen_from_cart_stress $(LIBS) $(EISPACK_LIB) \
		 $(LDFLAGS)

$(BDIR)/calc_cart_from_eigen_stress: $(ODIR)/calc_cart_from_eigen_stress.o $(ODIR)/mysincos.o \
		$(ODIR)/llgeo.o $(ODIR)/geometry.o  $(ODIR)/eigensystem.o \
		$(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/calc_cart_from_eigen_stress.o  $(ODIR)/llgeo.o \
		$(ODIR)/mysincos.o $(ODIR)/geometry.o $(ODIR)/eigensystem.o \
		-o $(BDIR)/calc_cart_from_eigen_stress $(LIBS) $(EISPACK_LIB) \
		$(LDFLAGS)

$(BDIR)/fit_simple_stress_from_cart: $(ODIR)/fit_simple_stress_from_cart.o $(ODIR)/mysincos.o \
		$(ODIR)/llgeo.o $(ODIR)/geometry.o  $(ODIR)/eigensystem.o \
		$(GEN_P_INC)  $(LIBLIST) 
	$(MPILD)  $(ODIR)/fit_simple_stress_from_cart.o  $(ODIR)/llgeo.o \
		$(ODIR)/mysincos.o $(ODIR)/geometry.o $(ODIR)/eigensystem.o \
		-o $(BDIR)/fit_simple_stress_from_cart $(LIBS) $(EISPACK_LIB) \
		 $(LDFLAGS)

$(BDIR)/plotevents: $(ODIR)/plotevents.o $(ODIR)/plotting.o \
	$(ODIR)/plotting_palette.o $(ODIR)/mysincos.o $(ODIR)/llgeo.o \
	$(ODIR)/geometry.o $(GEN_P_INC)  $(LIBLIST) 
	$(MPILD) $(ODIR)/plotevents.o $(ODIR)/llgeo.o \
		$(ODIR)/geometry.o $(ODIR)/plotting_palette.o \
		$(ODIR)/myopen.o $(ODIR)/plotting.o \
		-o  $(BDIR)/plotevents  $(PGLIBS) $(LIBS) $(LDFLAGS)

$(BDIR)/read_bin_events: $(ODIR)/read_bin_events.o $(GEN_P_INC)  \
	 $(LIBLIST) 
	$(MPILD) $(ODIR)/read_bin_events.o \
		-o  $(BDIR)/read_bin_events $(LIBS) $(PGLIBS) \
		 $(OLD_MATRIX_LIBS)  $(LDFLAGS) 


$(BDIR)/blockinvert_sph: $(GEN_P_INC)  $(GEOPROJECT_OBJS) $(LIBLIST) \
		$(BLOCKINVERT_SPH_OBJS)  $(ODIR)/blockinvert.sph.o  
	$(MPILD)  $(BLOCKINVERT_SPH_OBJS) $(ODIR)/blockinvert.sph.o  \
		$(MY_LIBDIR_SPEC)$(ODIR)/ $(MATHLIB)   $(GEOPROJECT_OBJS) \
		-o  $(BDIR)/blockinvert_sph  $(LIBS)		\
		$(PETSC_LIBS)	$(GEOPROJECT_LIBS) \
		 $(EISPACK_LIB) $(PGLIBS) 	\
		$(MATHLIBS)  $(OLD_MATRIX_LIBS)  $(LDFLAGS)

$(BDIR)/fstress2hor: $(GEN_P_INC)  $(LIBLIST) $(GEOPROJECT_OBJS)\
		$(FSTRESS2HOR_OBJS) $(ODIR)/fstress2hor.o
	$(MPILD)  $(FSTRESS2HOR_OBJS) $(ODIR)/fstress2hor.o	\
			$(MY_LIBDIR_SPEC)$(ODIR)/ $(GEOPROJECT_OBJS)	\
		-o  $(BDIR)/fstress2hor   -linput -lpatchio		\
		$(GEOPROJECT_LIBS)					\
		$(MATHLIBS)   $(TGF_LIB) $(EISPACK_LIB) $(LDFLAGS)

$(BDIR)/fit_mean_stress: $(GEN_P_INC)  $(LIBLIST) $(GEOPROJECT_OBJS)\
		$(FSTRESS2HOR_OBJS) $(ODIR)/fit_mean_stress.o
	$(MPILD) $(FSTRESS2HOR_OBJS) $(ODIR)/fit_mean_stress.o	\
			$(MY_LIBDIR_SPEC)$(ODIR)/ $(GEOPROJECT_OBJS)	\
		-o  $(BDIR)/fit_mean_stress   -linput -lpatchio		\
		$(GEOPROJECT_LIBS)	$(TGF_LIB)				\
		$(MATHLIBS)     $(EISPACK_LIB)  $(LDFLAGS) 

$(BDIR)/fstress2eig: $(GEN_P_INC)  $(LIBLIST) $(GEOPROJECT_OBJS)\
		$(FSTRESS2HOR_OBJS) $(ODIR)/fstress2eig.o
	$(MPILD)  $(FSTRESS2HOR_OBJS) $(ODIR)/fstress2eig.o	\
			$(MY_LIBDIR_SPEC)$(ODIR)/ $(GEOPROJECT_OBJS)	\
		-o  $(BDIR)/fstress2eig   -linput -lpatchio		\
		$(GEOPROJECT_LIBS)					\
		$(MATHLIBS)    $(TGF_LIB) $(EISPACK_LIB) $(LDFLAGS)

$(BDIR)/block_evaluate_solution: $(GEN_P_INC)  $(GEOPROJECT_OBJS) $(LIBLIST)	\
		$(BLOCK_EVALUATE_SOLUTION_OBJS) 		\
		 $(ODIR)/block_evaluate_solution.o
	$(MPILD)  $(BLOCK_EVALUATE_SOLUTION_OBJS)		\
		$(ODIR)/block_evaluate_solution.o 	\
			$(MY_LIBDIR_SPEC)$(ODIR)/ $(GEOPROJECT_OBJS)	\
		-o  $(BDIR)/block_evaluate_solution   -linput -lpatchio	\
		$(GEOPROJECT_LIBS)					\
		$(MATHLIBS)  $(TGF_LIB)  $(EISPACK_LIB) $(LDFLAGS)

$(BDIR)/block_checkflt: $(GEN_P_INC)  $(GEOPROJECT_OBJS) $(LIBLIST) \
		$(BLOCKINVERT_SPH_OBJS) $(ODIR)/block_checkflt.o
	$(MPILD) $(BLOCKINVERT_SPH_OBJS) $(ODIR)/block_checkflt.o	\
			$(MY_LIBDIR_SPEC)$(ODIR)/ $(GEOPROJECT_OBJS)			\
		-o  $(BDIR)/block_checkflt   -linput -lpatchio		\
		$(GEOPROJECT_LIBS) $(PETSC_LIBS)				\
		$(MATHLIBS)     $(TGF_LIB) $(EISPACK_LIB)  $(PGLIBS) $(LDFLAGS) 

$(BDIR)/geo_okada: $(ODIR)/geo_okada.o  $(GEN_P_INC)  \
	$(GEOPROJECT_OBJS) $(LIBLIST) $(GEOPROJECT_LIBS)
	$(MPILD)  $(ODIR)/geo_okada.o $(MY_LIBDIR_SPEC)$(ODIR)/ $(GEOPROJECT_OBJS) \
		-o  $(BDIR)/geo_okada   $(LIBS)   \
		$(GEOPROJECT_LIBS)	$(MATHLIBS)    $(LDFLAGS)

#
# C function prototyper
#

proto: 	src/includes/auto_proto.h src/includes/auto_proto.sgl.h


PROTO_SRC = $(filter-out src/rsf_%.c src/petsc_%.c,$(wildcard src/*.c)) \
	src/interact/*.c src/linear_algebra/*.c src/block/*.c src/testing/*.c \
	src/green/*.c src/util/*.c src/geometry/*.c src/relax/*.c

src/includes/auto_proto.h:
	rm -f src/includes/auto_proto.h 2> /dev/null;\
	touch src/includes/auto_proto.h;\
	cproto -E "$(CC) -E" $(DEFINE_FLAGS)  $(GEOPROJECT_INCLUDES) $(LOCAL_INCLUDES) $(PETSC_INCLUDES) \
		$(PGPLOT_DEFINES) $(PGPLOT_INCLUDES) $(MY_PRECISION) \
		$(SLATEC_INCLUDES)  $(SUPERLU_INCLUDES)  -f2 -q $(PROTO_SRC) 2> /dev/null | \
		grep -v "void main("  | grep -v "int main(" | grep -v Petsc > tmp.h; \
		mv tmp.h src/includes/auto_proto.h

src/includes/auto_proto.sgl.h:
	rm -f src/includes/auto_proto.sgl.h 2> /dev/null;\
	touch src/includes/auto_proto.sgl.h;\
	cproto -E "$(CC) -E" $(DEFINE_FLAGS)  $(GEOPROJECT_INCLUDES) $(LOCAL_INCLUDES) $(PETSC_INCLUDES) \
		$(PGPLOT_DEFINES) $(PGPLOT_INCLUDES)  \
		$(SLATEC_INCLUDES)  $(SUPERLU_INCLUDES)  -f2 -q $(PROTO_SRC) 2> /dev/null  | \
		grep -v "void main("  | grep -v "int main(" | grep -v Petsc > tmp.h;\
	mv tmp.h src/includes/auto_proto.sgl.h



#
# libraries
#
libraries: $(LIBLIST)
debug_libraries: $(LIBLIST_DEBUG)

tgf/objects/libtgf.a:
	cd tgf; make ; cd -

$(EISPACK_DIR)/libmyeis.a:
	cd $(EISPACK_DIR); make ; cd -

$(SLATEC_DIR)/libslatec_dbl.a:
	cd $(SLATEC_DIR); make ; cd -

$(SLATEC_DIR)/libslatec_sgl.a:
	cd $(SLATEC_DIR); make ; cd -

$(ODIR)/libpatchio.a: $(PATCH_IO_OBJS)
	$(AR) rv $(ODIR)/libpatchio.a $(PATCH_IO_OBJS)

$(ODIR)/libinput.a: $(INPUT_OBJS)
	$(AR) rv $(ODIR)/libinput.a $(INPUT_OBJS)

$(ODIR)/libpatchio.sgl.a: $(PATCH_IO_OBJS_SGL)
	$(AR) rv $(ODIR)/libpatchio.sgl.a $(PATCH_IO_OBJS_SGL)

$(ODIR)/libinput.sgl.a: $(INPUT_OBJS_SGL)
	$(AR) rv $(ODIR)/libinput.sgl.a $(INPUT_OBJS_SGL)

$(ODIR)/libpatchio.dbg.a: $(PATCH_IO_OBJS_DEBUG)
	$(AR) rv $(ODIR)/libpatchio.dbg.a $(PATCH_IO_OBJS_DEBUG)

$(ODIR)/libinput.dbg.a: $(INPUT_OBJS_DEBUG)
	$(AR) rv $(ODIR)/libinput.dbg.a $(INPUT_OBJS_DEBUG)

#
# Noda multi-point receiver evaluation test (Eshelby crack)
#
$(BDIR)/noda_crack_test: $(T3OBJ) $(GEN_P_INC)  $(LIBLIST) $(ODIR)/noda_crack_test.o  $(TRI_GREEN_OBJS)
	$(MPILD) $(LDFLAGS) $(ODIR)/noda_crack_test.o  $(TRI_GREEN_OBJS) -o $(BDIR)/noda_crack_test \
	$(PETSC_LIBS) $(LIBS) $(PGLIBS)    $(OLD_MATRIX_LIBS)  $(LDFLAGS)


#
# source code
#
#
#
# files with special compiler options
#
#
$(ODIR)/numrec_svd_routines.o: numrec_svd_routines.F $(GEN_P_INC)
	$(F77) -c  $(FFLAGS) $< $(MY_PRECISION) $(OPTIM_FLAGS) \
	-o $(ODIR)/numrec_svd_routines.o

$(ODIR)/numrec_svd_routines.dbg.o: numrec_svd_routines.F $(GEN_P_INC)
	$(F77) -c  $(FFLAGS) $< $(MY_PRECISION) $(DEBUG_FLAGS) \
	-o $(ODIR)/numrec_svd_routines.dbg.o

$(ODIR)/numrec_svd_routines.sgl.o: numrec_svd_routines.F $(GEN_P_INC)
	$(F77) -c  $(FFLAGS) $(OPTIM_FLAGS) $< -o $(ODIR)/numrec_svd_routines.sgl.o

#
# other specialities
#
$(ODIR)/solve_mode_dependent_1.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -c $< \
	-DCOMP_MODE_1 $(MY_PRECISION) $(OPTIM_FLAGS)  -o  $(ODIR)/solve_mode_dependent_1.o
$(ODIR)/solve_mode_dependent_2.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -c $< \
	-DCOMP_MODE_2 $(MY_PRECISION) $(OPTIM_FLAGS)   -o  $(ODIR)/solve_mode_dependent_2.o
$(ODIR)/solve_mode_dependent_3.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -c $< \
	-DCOMP_MODE_3 $(MY_PRECISION) $(OPTIM_FLAGS)  -o  $(ODIR)/solve_mode_dependent_3.o
$(ODIR)/solve_mode_dependent_4.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -c $< \
	-DCOMP_MODE_4 $(MY_PRECISION) $(OPTIM_FLAGS)  -o  $(ODIR)/solve_mode_dependent_4.o
# debug
$(ODIR)/solve_mode_dependent_1.dbg.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -c $< \
	-DCOMP_MODE_1 $(MY_PRECISION) $(DEBUG_FLAGS)  -o  $(ODIR)/solve_mode_dependent_1.dbg.o
$(ODIR)/solve_mode_dependent_2.dbg.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -c $< \
	-DCOMP_MODE_2 $(MY_PRECISION) $(DEBUG_FLAGS)   -o  $(ODIR)/solve_mode_dependent_2.dbg.o
$(ODIR)/solve_mode_dependent_3.dbg.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -c $< \
	-DCOMP_MODE_3 $(MY_PRECISION) $(DEBUG_FLAGS)  -o  $(ODIR)/solve_mode_dependent_3.dbg.o
$(ODIR)/solve_mode_dependent_4.dbg.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -c $< \
	-DCOMP_MODE_4 $(MY_PRECISION) $(DEBUG_FLAGS)  -o  $(ODIR)/solve_mode_dependent_4.dbg.o
#
# single prec (leave out my_precision)
$(ODIR)/solve_mode_dependent_1.sgl.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS) -c $< \
	-DCOMP_MODE_1  -o  $(ODIR)/solve_mode_dependent_1.sgl.o
$(ODIR)/solve_mode_dependent_2.sgl.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS) -c $< \
	-DCOMP_MODE_2  -o  $(ODIR)/solve_mode_dependent_2.sgl.o
$(ODIR)/solve_mode_dependent_3.sgl.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS)  $(OPTIM_FLAGS)  -c $< \
	-DCOMP_MODE_3  -o  $(ODIR)/solve_mode_dependent_3.sgl.o
$(ODIR)/solve_mode_dependent_4.sgl.o: solve_mode_dependent.c $(GEN_P_INC)
	$(CC) $(CFLAGS)  $(OPTIM_FLAGS) -c $< \
	-DCOMP_MODE_4  -o  $(ODIR)/solve_mode_dependent_4.sgl.o
#
# spherical versions of the blockinvert code
$(ODIR)/blockinvert.sph.o:	blockinvert.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL -c $< $(MY_PRECISION) \
	-o  $(ODIR)/blockinvert.sph.o
$(ODIR)/block_matrix.sph.o:	block_matrix.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< $(MY_PRECISION) -o  \
	$(ODIR)/block_matrix.sph.o
$(ODIR)/read_stress_observations.sph.o:	read_stress_observations.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< $(MY_PRECISION) -o  \
	$(ODIR)/read_stress_observations.sph.o
$(ODIR)/block_read_gps.sph.o:	block_read_gps.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< $(MY_PRECISION) -o  \
	$(ODIR)/block_read_gps.sph.o
$(ODIR)/block_output.sph.o:	block_output.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< $(MY_PRECISION) -o  \
	$(ODIR)/block_output.sph.o
$(ODIR)/block_solve.sph.o:	block_solve.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< $(MY_PRECISION) -o  \
	$(ODIR)/block_solve.sph.o
$(ODIR)/block_read_bflt.sph.o:	block_read_bflt.c $(GEN_P_INC)
	$(CC) $(CFLAGS)  $(OPTIM_FLAGS) -DBLOCK_SPHERICAL  -c $< $(MY_PRECISION) -o  \
	$(ODIR)/block_read_bflt.sph.o
$(ODIR)/block_stress.sph.o:	block_stress.c $(GEN_P_INC)
	$(CC) $(CFLAGS)  $(OPTIM_FLAGS) -DBLOCK_SPHERICAL  -c $< $(MY_PRECISION) -o  \
	$(ODIR)/block_stress.sph.o
$(ODIR)/block_read_euler.sph.o:	block_read_euler.c $(GEN_P_INC)
	$(CC) $(CFLAGS)  $(OPTIM_FLAGS) -DBLOCK_SPHERICAL  -c $< $(MY_PRECISION) -o  \
	$(ODIR)/block_read_euler.sph.o
#
# single
$(ODIR)/blockinvert.sph.sgl.o:	blockinvert.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL -c $<  -o  $(ODIR)/blockinvert.sph.sgl.o
$(ODIR)/block_matrix.sph.sgl.o:	block_matrix.c $(GEN_P_INC)
	$(CC) $(CFLAGS) -DBLOCK_SPHERICAL  -c $< -o  $(ODIR)/block_matrix.sph.sgl.o
$(ODIR)/read_stress_observations.sph.sgl.o:	read_stress_observations.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< -o  $(ODIR)/read_stress_observations.sph.sgl.o
$(ODIR)/block_read_gps.sph.sgl.o:	block_read_gps.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< -o  $(ODIR)/block_read_gps.sph.sgl.o
$(ODIR)/block_output.sph.sgl.o:	block_output.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< -o  $(ODIR)/block_output.sph.sgl.o
$(ODIR)/block_solve.sph.sgl.o:	block_solve.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< -o  $(ODIR)/block_solve.sph.sgl.o
$(ODIR)/block_read_bflt.sph.sgl.o:	block_read_bflt.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< -o  $(ODIR)/block_read_bflt.sph.sgl.o
$(ODIR)/block_stress.sph.sgl.o:	block_stress.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< -o  $(ODIR)/block_stress.sph.sgl.o
$(ODIR)/block_read_euler.sph.sgl.o:	block_read_euler.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -DBLOCK_SPHERICAL  -c $< -o  $(ODIR)/block_read_euler.sph.sgl.o
$(ODIR)/terminate.o:	terminate.c $(GEN_P_INC)
	$(MPICC) $(OPTIM_FLAGS)  $(CFLAGS)  $(MY_PRECISION) -c $< -o $(ODIR)/terminate.o
$(ODIR)/test_solvers.o:	test_solvers.c $(GEN_P_INC)
	$(MPICC)  $(OPTIM_FLAGS) $(CFLAGS)  $(MY_PRECISION) -c $< -o $(ODIR)/test_solvers.o
$(ODIR)/ex_dense.o:	ex_dense.c $(GEN_P_INC)
	$(MPICC)  $(OPTIM_FLAGS) $(CFLAGS)  $(MY_PRECISION) -c $< -o $(ODIR)/ex_dense.o
$(ODIR)/ex_dense_v2.o:	ex_dense_v2.c $(GEN_P_INC)
	$(MPICC)  $(OPTIM_FLAGS) $(CFLAGS)  $(MY_PRECISION) -c $< -o $(ODIR)/ex_dense_v2.o



#
# some generic rules with normal dependencies
#
# the dense tables of the 2-D fully dynamic extension are built, and their history products
# evaluated, with OpenMP threads; rsf_fd.o reports the thread count
$(ODIR)/fd_tables.o: CFLAGS += $(OPENMP_FLAGS)
$(ODIR)/rsf_fd.o: CFLAGS += $(OPENMP_FLAGS)
$(ODIR)/fd_march.o: CFLAGS += $(OPENMP_FLAGS)
$(ODIR)/fd_hpdwn.o: CFLAGS += $(OPENMP_FLAGS)
$(ODIR)/fd_hpcdh.o: CFLAGS += $(OPENMP_FLAGS)
# complex products without C99 Annex G's inf/nan recovery in the fully dynamic code: the
# compiler otherwise checks every product for NaN and calls __muldc3, which keeps the FFT and
# convolution loops from vectorising (13 percent of a dynamic phase; results bit-identical, since
# the formula of a product is the same). Added only if the compiler accepts the flag.
FD_CX_FLAGS := $(shell $(CC) -fcx-limited-range -x c -c /dev/null -o /dev/null > /dev/null 2>&1 && echo -fcx-limited-range)
$(ODIR)/fd_fft.o $(ODIR)/fd_march.o $(FD3D_OBJS) $(ODIR)/fd_hpdwn.o $(ODIR)/fd_hpcdh.o $(ODIR)/rsf_fd.o: CFLAGS += $(FD_CX_FLAGS)

$(ODIR)/%.o:	%.c $(GEN_P_INC)
	$(CC) $(CFLAGS)  $(OPTIM_FLAGS)  $(MY_PRECISION) -c $< -o $(ODIR)/$*.o

$(ODIR)/%.o:	%.f $(GEN_P_INC)
	$(F77) $(FFLAGS) $(OPTIM_FLAGS)  $(MY_PRECISION) -c $< -o $(ODIR)/$*.o

$(ODIR)/%.o:	%.F $(GEN_P_INC)
	$(F77) $(FFLAGS) $(OPTIM_FLAGS)  $(MY_PRECISION) -c $<  -o $(ODIR)/$*.o

$(ODIR)/%.o:	%.f90 $(GEN_P_INC)
	$(F90)   $(F90FLAGS) $(OPTIM_FLAGS)  $(MY_PRECISION) -c $<  -o $(ODIR)/$*.o

# debug versions
$(ODIR)/%.dbg.o:	%.c $(GEN_P_INC)
	$(CC) $(CFLAGS)  $(DEBUG_FLAGS)  $(MY_PRECISION) -c $< -o $(ODIR)/$*.dbg.o

$(ODIR)/%.dbg.o:	%.f $(GEN_P_INC)
	$(F77) $(FFLAGS) $(DEBUG_FLAGS)  $(MY_PRECISION) -c $< -o $(ODIR)/$*.dbg.o

$(ODIR)/%.dbg.o:	%.F $(GEN_P_INC)
	$(F77) $(FFLAGS) $(DEBUG_FLAGS)  $(MY_PRECISION) -c $<  -o $(ODIR)/$*.dbg.o

$(ODIR)/%.dbg.o:	%.f90 $(GEN_P_INC)
	$(F90)   $(F90FLAGS) $(DEBUG_FLAGS)  $(MY_PRECISION) -c $<  -o $(ODIR)/$*.dbg.o

# single prec versions
$(ODIR)/%.sgl.o:	%.c $(GEN_P_INC)
	$(CC) $(CFLAGS) $(OPTIM_FLAGS)  -c $< -o $(ODIR)/$*.sgl.o

$(ODIR)/%.sgl.o:	%.f $(GEN_P_INC)
	$(F77) $(FFLAGS)  $(OPTIM_FLAGS) -c $< -o $(ODIR)/$*.sgl.o

$(ODIR)/%.sgl.o:	%.F $(GEN_P_INC)
	$(F77) $(FFLAGS)  $(OPTIM_FLAGS) -c $<  -o $(ODIR)/$*.sgl.o

$(ODIR)/%.sgl.o:	%.f90 $(GEN_P_INC)
	$(F90)  $(F90FLAGS)  $(OPTIM_FLAGS) -c $<  -o $(ODIR)/$*.sgl.o
