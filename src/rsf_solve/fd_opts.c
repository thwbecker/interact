/* the settings of the fully dynamic code (fd_opts.h): defaults and the test drivers' parser */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fd_opts.h"

struct fd_opts fd_opt = {
  FD_HP_CDH,              /* hp_method */
  0.0,                    /* hp_mem */
  0,                      /* hpcdh_every */
  4,                      /* hpdwn_q */
  1.5,                    /* hpdwn_win */
  25.0,                   /* hpdwn_eva */
  18.0,                   /* hpdwn_wit */
  0.0,                    /* hpdwn_mem */
  1e-7,                   /* ctol */
  0,                      /* force_dense */
  0,                      /* poly_full */
  -1,                     /* ct_explicit */
  1,                      /* reorder */
  0,                      /* profile */
  0                       /* verbose */
};

/* one option and its value (every option takes one); returns 1 if the name is one of fd_opts */
static int fd_opts_one(const char *arg, const char *val)
{
  if(!strcmp(arg, "-fd_hp_method")){
    fd_opt.hp_method = (val && !strcmp(val, "dwn")) ? FD_HP_DWN : FD_HP_CDH;
    return 1;
  }
#define FD_OPT_I(n, f) if(!strcmp(arg, n)){ fd_opt.f = val ? atoi(val) : 1; return 1; }
#define FD_OPT_D(n, f) if(!strcmp(arg, n)){ fd_opt.f = val ? atof(val) : 0.0; return 1; }
  FD_OPT_D("-fd_ctol", ctol)
  FD_OPT_D("-fd_hp_mem", hp_mem)
  FD_OPT_I("-fd_hpcdh_every", hpcdh_every)
  FD_OPT_I("-fd_hpdwn_q", hpdwn_q)
  FD_OPT_D("-fd_hpdwn_win", hpdwn_win)
  FD_OPT_D("-fd_hpdwn_eva", hpdwn_eva)
  FD_OPT_D("-fd_hpdwn_wit", hpdwn_wit)
  FD_OPT_D("-fd_hpdwn_mem", hpdwn_mem)
  FD_OPT_I("-fd_force_dense", force_dense)
  FD_OPT_I("-fd_poly_full", poly_full)
  FD_OPT_I("-fd_ct_explicit", ct_explicit)
  FD_OPT_I("-fd_reorder", reorder)
  FD_OPT_I("-fd_profile", profile)
  FD_OPT_I("-fd_verbose", verbose)
#undef FD_OPT_I
#undef FD_OPT_D
  return 0;
}

int fd_opts_args(int argc, char **argv)
{
  int i, k;
  k = 1;
  for(i = 1; i < argc; i++){
    if(!strncmp(argv[i], "-fd_", 4) && fd_opts_one(argv[i], i + 1 < argc ? argv[i + 1] : NULL)){
      i++;                                      /* every option takes a value */
      continue;
    }
    argv[k++] = argv[i];
  }
  argv[k] = NULL;
  return k;
}
