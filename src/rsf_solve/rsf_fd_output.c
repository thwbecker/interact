/*
   output from inside the dynamic phases of rsf_solve (-fd_mode 1), where the QD integrator and with it
   the monitor and series files of rsf_output.c do not see the steps:

   - stations (-fd_stations): text files fd_phase_<n>_st<element>.dat, every step
   - snapshots of all elements (-fd_snapshot_dt, off by default): fd_phase_<n>_snap.bin, for movies of
     single events (fully_dynamic/subduction2d/movie_event.py) and the waves around the fault
     (wavefield_2d.py)
*/
#include <stdint.h>
#include "interact.h"
#include "properties.h"
#ifdef USE_PETSC
#include "petsc_prototypes.h"
#include "rsf.h"
#include "fd.h"
#include "fd_march.h"

#define FD_SNAP_MAGIC 0x46445331	/* 'FDS1' */
#define FD_SNAP_NFIELD 4

/* open the station files of the phase that starts (rank 0) and find the stations' cells among the N of the marcher */
PetscErrorCode fd_stations_open(struct fd_vars *fd, int N)
{
  PetscMPIInt rank;
  int a, i;
  char fn[128];
  PetscFunctionBeginUser;
  PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD,&rank));
  for(a = 0;a < fd->nstat;a++){
    fd->fstat[a] = NULL;
    if(rank == 0){
      snprintf(fn,sizeof(fn),"fd_phase_%ld_st%ld.dat",(long)fd->nphase + 1,(long)fd->stat[a]);
      fd->fstat[a] = fopen(fn,"w");
      PetscCheck(fd->fstat[a],PETSC_COMM_SELF,PETSC_ERR_FILE_OPEN,"rsf_fd: cannot write %s",fn);
    }
    fd->sstat[a] = -1;
    for(i = 0;i < N;i++)
      if(fd->g_of_s[i] == fd->stat[a])
        fd->sstat[a] = i;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* close the station files at the end of a phase */
void fd_stations_close(struct fd_vars *fd)
{
  int a;
  for(a = 0;a < fd->nstat;a++)
    if(fd->fstat[a]){
      fclose(fd->fstat[a]);
      fd->fstat[a] = NULL;
    }
}

/* options of the snapshots: interval [s], and the largest slip rate below which none are written, so that the
   slow end of a phase does not fill the file */
PetscErrorCode fd_snapshot_options(struct fd_vars *fd)
{
  PetscFunctionBeginUser;
  fd->snap_dt = 0.0;
  fd->snap_vmin = 1e-2;
  fd->snap_f = NULL;
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_snapshot_dt",&fd->snap_dt,NULL));
  PetscCall(PetscOptionsGetReal(NULL,NULL,"-fd_snapshot_vmin",&fd->snap_vmin,NULL));
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* start the snapshot file of a phase (rank 0): int32 magic, number of elements, number of fields, then records of
   double time since the switch [s] and float32 slip rate [m/s], shear stress [MPa], normal stress [MPa], slip since
   the switch [m] of all elements, in the order and with the signs of the geometry file */
PetscErrorCode fd_snapshot_open(struct fd_vars *fd)
{
  char fn[128];
  int32_t hdr[3];
  PetscFunctionBeginUser;
  if((fd->snap_dt <= 0.0) || (fd->mpi_rank != 0))
    PetscFunctionReturn(PETSC_SUCCESS);
  snprintf(fn,sizeof(fn),"fd_phase_%ld_snap.bin",(long)fd->nphase + 1);
  fd->snap_f = fopen(fn,"wb");
  PetscCheck(fd->snap_f,PETSC_COMM_SELF,PETSC_ERR_FILE_OPEN,"rsf_fd: cannot write %s",fn);
  hdr[0] = FD_SNAP_MAGIC;
  hdr[1] = fd->sys->N;
  hdr[2] = FD_SNAP_NFIELD;
  fwrite(hdr,sizeof(int32_t),3,fd->snap_f);
  fd->snap_next = 0.0;
  PetscCall(PetscMalloc1((size_t)FD_SNAP_NFIELD*fd->sys->N,&fd->snap_buf));
  PetscFunctionReturn(PETSC_SUCCESS);
}
/* write a snapshot if one is due */
void fd_snapshot_write(struct fd_vars *fd, const struct fd_state *st, double vmax)
{
  int i,g,N = fd->sys->N;
  float *b = fd->snap_buf;
  if((!fd->snap_f) || (st->t < fd->snap_next) || (vmax < fd->snap_vmin))
    return;
  for(i = 0;i < N;i++){
    g = (int)fd->g_of_s[i];
    b[g]       = (float)st->V[i];
    b[N + g]   = (float)(st->tau[i]/1e6);
    b[2*N + g] = (float)(st->sigma[i]/1e6);
    b[3*N + g] = (float)st->delta[i];
  }
  fwrite(&st->t,sizeof(double),1,fd->snap_f);
  fwrite(b,sizeof(float),(size_t)FD_SNAP_NFIELD*N,fd->snap_f);
  while(fd->snap_next <= st->t)
    fd->snap_next += fd->snap_dt;
}
/* end of a phase */
PetscErrorCode fd_snapshot_close(struct fd_vars *fd)
{
  PetscFunctionBeginUser;
  if(fd->snap_f){
    fclose(fd->snap_f);
    fd->snap_f = NULL;
    PetscCall(PetscFree(fd->snap_buf));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
#endif
