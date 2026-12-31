/*
  hmmvp_c_shim.cpp: minimal C interface to hmmvp (A.M. Bradley,
  https://github.com/ambrad/hmmvp, EPL-1.0) for use from
  compress_interaction_matrix.c (-use_hmatrix 4)

  - the GreensFn subclass calls interact's index based ckernel_func
    (the same kernel that fills the dense matrix and drives the
    HACApK construction), converting hmmvp's 1-based block index sets
    to 0-based entries
  - the tolerance is relative to each block (inorm 1, tm_brem_fro) or
    to the whole matrix (else, tm_mrem_fro), see new_compressor
  - build with -std=c++14 (hmmvp uses pre-C++17 dynamic exception
    specifications) and the hmmvp include paths, link
    -lhmmvp_omp -lstdc++ -fopenmp (see makefile.petsc)

  compile example:
    mpicxx -std=c++14 -O2 -I$(HMMVP_DIR)/hmmvp/include \
       -I$(HMMVP_DIR)/util/include -c hmmvp_c_shim.cpp
*/
/* OpenMPI >= 5 and MPICH >= 4 removed the deprecated MPI C++ bindings,
   so mpi.h (pulled in transitively by the hmmvp MPI headers) must not
   include mpicxx.h. hmmvp and this shim use only the C MPI API. These
   guards must precede any (transitive) <mpi.h> include. */
#define OMPI_SKIP_MPICXX 1
#define MPICH_SKIP_MPICXX 1

#ifdef USE_HMMVP_MPI
#  ifndef UTIL_MPI
#    define UTIL_MPI
#  endif
#endif

#include <vector>
#include <cstdio>
#include <limits>
#include <mutex>
#include "Compress.hpp"
#include "Hmat.hpp"
#include "HmatIo.hpp"
#ifdef USE_HMMVP_MPI
#  include "MpiHmat.hpp"
#endif

extern "C" {
  /* interact's per-entry kernel (0-based), defined in
     compress_interaction_matrix.c */
  double ckernel_func(int, int, void *);

  void *chmmvp_compress_in_memory(int, double *, double *, double *,
				  double, double, int, int, void *);
  void chmmvp_mvp(void *, double *, double *);
  void chmmvp_get_info(void *, int *, int *, long *);
  void chmmvp_delete(void *);
  int chmmvp_in_memory_precision(double, int);
  int chmmvp_file_precision(const char *);

  /* MPI interface (distributed assembly to file + MpiHmat matvec) */
  int   chmmvp_compress_to_file(int, double *, double *, double *,
				double, double, int, void *, const char *);
  void *chmmvp_mpi_load(const char *, int);
  void  chmmvp_mpi_mvp(void *, double *, double *);
  void  chmmvp_mpi_get_info(void *, int *, int *, long *);
  void  chmmvp_mpi_delete(void *);
}

namespace {
class InteractGF : public hmmvp::GreensFn {
public:
  InteractGF(void *ctx) : kctx(ctx) {}
  virtual bool Call(const hmmvp::CompressBlockInfo &cbi,
		    const std::vector<hmmvp::UInt> &rs,
		    const std::vector<hmmvp::UInt> &cs, double *B) const {
    /* 
       B is column-major with the fast index on rs; hmmvp indices are
       1-based. kernel calls MUST be serialized: interact's Green's
       function chain is not thread safe (the Okada dc3d routines use
       COMMON blocks) and hmmvp's threaded compression calls this
       concurrently. the mutex costs construction the kernel-call
       parallelism (ACA algebra still threads); the MVP never calls
       the kernel and threads freely. NOTE: dc3d.F now carries
       THREADPRIVATE COMMON blocks (compile with -fopenmp), making
       the rectangular Okada chain thread safe - the mutex is
       therefore DISABLED; re-enable it if unaudited element types
       (e.g. triangles) are used with threading:
       std::lock_guard<std::mutex> lock(kmutex);
    */
    for (std::size_t ic = 0; ic < cs.size(); ic++)
      for (std::size_t ir = 0; ir < rs.size(); ir++)
	*B++ = ckernel_func((int)rs[ir] - 1, (int)cs[ic] - 1, kctx);
    return true;
  }
private:
  void *kctx;
  mutable std::mutex kmutex;
};

/* cluster tree of n points x,y,z with admissibility eta */
hmmvp::Hd *new_clusters(int n, const double *x, const double *y, const double *z, double eta)
{
  hmmvp::Matrix<double> D(3, n);
  for (int i = 0; i < n; i++) {
    D(1, i + 1) = x[i];
    D(2, i + 1) = y[i];
    D(3, i + 1) = z[i];
  }
  return hmmvp::NewHd(D, NULL, eta);
}

/* compressor with the tolerance tol. inorm 1: relative to the norm of each
   block (tm_brem_fro); otherwise to that of the whole matrix (tm_mrem_fro,
   the hmmvp default), which stores less (factors of about 1.5 to 4) but
   loses weak far-field blocks and needs an estimate of the matrix norm.
   the tolerance also decides if the matrix is stored in single or double
   precision, see chmmvp_file_precision */
hmmvp::Compressor *new_compressor(hmmvp::Hd *hd, hmmvp::GreensFn *gf, double tol, int inorm)
{
  hmmvp::Compressor *c = hmmvp::NewCompressor(hd, gf);
  c->SetOutputLevel(0);		/* no output of hmmvp's own from each rank */
  if (inorm == 1) {
    c->SetTolMethod(hmmvp::Compressor::tm_brem_fro);
  } else {
    c->SetTolMethod(hmmvp::Compressor::tm_mrem_fro);
    c->SetBfroEstimate(c->EstimateBfro()); /* reliable, as the diagonal dominates */
  }
  c->SetTol(tol);
  c->AvoidRedundantGfCalls(true);
  return c;
}
}

/*
  build the H matrix in memory for n points with coordinates x,y,z,
  tolerance tol with the norm inorm, admissibility eta (hmmvp default
  3), nthreads OpenMP threads, and the interact kernel context kctx; returns an opaque hmmvp::Hmat handle (NULL on error)
*/
void *chmmvp_compress_in_memory(int n, double *x, double *y, double *z,
				double tol, double eta, int inorm, int nthreads,
				void *kctx)
{
  try {
    hmmvp::Hd *hd = new_clusters(n, x, y, z, eta);
    InteractGF gf(kctx);
    hmmvp::Compressor *c = new_compressor(hd, &gf, tol, inorm);
    c->SetOmpNthreads(nthreads);
    hmmvp::Hmat *hm = c->CompressInMemory(1, nthreads);
    hmmvp::DeleteCompressor(c);
    hmmvp::DeleteHd(hd);
    return (void *)hm;
  } catch (const std::exception &e) {
    std::fprintf(stderr, "chmmvp_compress_in_memory: exception: %s\n",
		 e.what());
    return NULL;
  } catch (...) {
    std::fprintf(stderr, "chmmvp_compress_in_memory: unknown exception\n");
    return NULL;
  }
}

/* y = A x with full (global) vectors */
void chmmvp_mvp(void *hm, double *x, double *y)
{
  ((hmmvp::Hmat *)hm)->Mvp(x, y, 1);
}

/* matrix dimensions and number of stored scalars (for the
   compression ratio) */
void chmmvp_get_info(void *hm, int *m, int *n, long *nnz)
{
  hmmvp::Hmat *h = (hmmvp::Hmat *)hm;
  *m = (int)h->GetM();
  *n = (int)h->GetN();
  *nnz = (long)h->GetNnz();
}

void chmmvp_delete(void *hm)
{
  hmmvp::DeleteHmat((hmmvp::Hmat *)hm);
}

/* precision of the stored numbers, 4 or 8 bytes. hmmvp uses single
   precision for the whole matrix when the tolerance is not tighter than
   10 times the single precision epsilon, about 1.2e-6 (Compressor::FinalizeTol) */

/* file written by chmmvp_compress_to_file: as noted in its header; 0 on error */
int chmmvp_file_precision(const char *hmat_fn)
{
  hmmvp::Blint m, n, realp, nb;
  double tol;
  try {
    hmmvp::HmatInfo(std::string(hmat_fn), m, n, realp, nb, tol);
  } catch (...) {
    return 0;
  }
  return (realp == 1) ? 4 : 8;
}

/* matrix in memory: hmmvp does not tell, so this repeats its rule for the
   block-relative norm (inorm 1); 0 (not known) for the matrix-relative one,
   where the limit depends on the norm of the matrix */
int chmmvp_in_memory_precision(double tol, int inorm)
{
  if (inorm != 1)
    return 0;
  return (tol < 10 * std::numeric_limits<float>::epsilon()) ? 8 : 4;
}

/* =====================================================================
   MPI interface

   hmmvp's MPI model differs from the in-memory OpenMP one: compression
   is MPI-distributed and written to a file (Compressor::CompressToFile,
   collective over MPI_COMM_WORLD), and the matvec is done by
   hmmvp::MpiHmat<double>, which loads that file. In MpiHmat::Mvp the
   full input x need be valid only on the root and the full output y is
   valid only on the root after the call (compute is distributed across
   ranks). The default permutation makes the root x/y use the same
   ordering as the serial Hmat, i.e. the geometry (PETSc global) order.

   All ranks must call chmmvp_compress_to_file and chmmvp_mpi_mvp
   collectively. MPI_Init is assumed already done (PETSc does it).
   ===================================================================== */

/* build the H matrix with MPI-distributed assembly and write it to
   hmat_fn (collective); returns 0 on success, -1 on error */
int chmmvp_compress_to_file(int n, double *x, double *y, double *z,
			    double tol, double eta, int inorm, void *kctx,
			    const char *hmat_fn)
{
  try {
    hmmvp::Hd *hd = new_clusters(n, x, y, z, eta);
    InteractGF gf(kctx);
    hmmvp::Compressor *c = new_compressor(hd, &gf, tol, inorm);
    c->CompressToFile(hmat_fn);	/* collective; MPI-distributed blocks */
    hmmvp::DeleteCompressor(c);
    hmmvp::DeleteHd(hd);
#ifdef USE_HMMVP_MPI
    /* hmmvp's parallel compressor has each worker rank write its blocks to a
       scratch file named "<hmat_fn>_<rank>" (Compressor::GetTmpFilename), which
       the root concatenates into <hmat_fn> over MPI but never unlinks. Remove
       our own scratch file here so it does not accumulate in /tmp. */
    {
      int wrank = 0;
      MPI_Comm_rank(MPI_COMM_WORLD, &wrank);
      if (wrank > 0) {
        char tmpfn[1024];
        std::snprintf(tmpfn, sizeof(tmpfn), "%s_%d", hmat_fn, wrank);
        std::remove(tmpfn);
      }
    }
#endif
    return 0;
  } catch (const std::exception &e) {
    std::fprintf(stderr, "chmmvp_compress_to_file: exception: %s\n", e.what());
    return -1;
  } catch (...) {
    std::fprintf(stderr, "chmmvp_compress_to_file: unknown exception\n");
    return -1;
  }
}

#ifdef USE_HMMVP_MPI
/* load the on-disk H matrix into a distributed MpiHmat (collective);
   nthreads>1 only matters for a hybrid MPI-OpenMP build */
void *chmmvp_mpi_load(const char *hmat_fn, int nthreads)
{
  try {
    return (void *)new hmmvp::MpiHmat<double>(std::string(hmat_fn), 1, nthreads);
  } catch (const std::exception &e) {
    std::fprintf(stderr, "chmmvp_mpi_load: exception: %s\n", e.what());
    return NULL;
  } catch (...) {
    std::fprintf(stderr, "chmmvp_mpi_load: unknown exception\n");
    return NULL;
  }
}

/* y = A x (collective). x need be valid only on the root; y must be
   allocated to the full length m on every rank and is valid on the
   root after the call. */
void chmmvp_mpi_mvp(void *hm, double *x, double *y)
{
  ((hmmvp::MpiHmat<double> *)hm)->Mvp(x, y, 1);
}

void chmmvp_mpi_get_info(void *hm, int *m, int *n, long *nnz)
{
  hmmvp::MpiHmat<double> *h = (hmmvp::MpiHmat<double> *)hm;
  *m = (int)h->GetM();
  *n = (int)h->GetN();
  *nnz = (long)h->GetNnz();
}

void chmmvp_mpi_delete(void *hm)
{
  delete (hmmvp::MpiHmat<double> *)hm;
}
#else
/* non-MPI build: provide stubs so the symbols resolve but fail loudly */
void *chmmvp_mpi_load(const char *, int)
{ std::fprintf(stderr, "chmmvp_mpi_load: built without USE_HMMVP_MPI\n"); return NULL; }
void chmmvp_mpi_mvp(void *, double *, double *)
{ std::fprintf(stderr, "chmmvp_mpi_mvp: built without USE_HMMVP_MPI\n"); }
void chmmvp_mpi_get_info(void *, int *m, int *n, long *nnz)
{ *m = *n = 0; *nnz = 0; }
void chmmvp_mpi_delete(void *) {}
#endif
