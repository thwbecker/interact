/* the settings of the fully dynamic code (fd_opts.h): defaults, one table of names, and the
   parsers for rsf_solve (by name, rsf_fd.c) and the test drivers (fd_opts_args) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fd_opts.h"

struct fd_opts fd_opt = {
  FD_HP_CDH, 0.0, 0, 4, 1.5, 25.0, 18.0, 0.0,       /* half-plane tables */
  1e-7, 0, 0, -1, 1, 1,                           /* 2-D tables: ctol, dense, full, explicit, hp_keep, tail */
  1, 0, 0,                                        /* 2-D marching: reorder, profile, verbose */
  0, 0.5, 1, 1, 1e-10, 1,                          /* 3-D: nk, kdamp, active, dp, dp_tol, corners */
  -1, 1, 0, 1, 0.0, 0.0,                           /* strips and surfaces */
  0, 0.0, "",                                     /* h6step test */
  0, 0, 0, 0,                                     /* diagnostics */
  12, 0                                           /* sig_maxit, hpcdh_nohead */
};

#define FD_OI 0                 /* int */
#define FD_OD 1                 /* double */
#define FD_OS 2                 /* string */
#define FD_OM 3                 /* -fd_hp_method */
#define FD_OL 4                 /* -fd_strips_solver */
struct fd_opt_entry {
  const char *name;
  int kind;
  void *p;
};
static const struct fd_opt_entry fd_opt_table[] = {
  {"-fd_hp_method", FD_OM, &fd_opt.hp_method},
  {"-fd_hp_mem", FD_OD, &fd_opt.hp_mem},
  {"-fd_hpcdh_every", FD_OI, &fd_opt.hpcdh_every},
  {"-fd_hpcdh_nohead", FD_OI, &fd_opt.hpcdh_nohead},
  {"-fd_sig_maxit", FD_OI, &fd_opt.sig_maxit},
  {"-fd_hpdwn_q", FD_OI, &fd_opt.hpdwn_q},
  {"-fd_hpdwn_win", FD_OD, &fd_opt.hpdwn_win},
  {"-fd_hpdwn_eva", FD_OD, &fd_opt.hpdwn_eva},
  {"-fd_hpdwn_wit", FD_OD, &fd_opt.hpdwn_wit},
  {"-fd_hpdwn_mem", FD_OD, &fd_opt.hpdwn_mem},
  {"-fd_ctol", FD_OD, &fd_opt.ctol},
  {"-fd_force_dense", FD_OI, &fd_opt.force_dense},
  {"-fd_poly_full", FD_OI, &fd_opt.poly_full},
  {"-fd_ct_explicit", FD_OI, &fd_opt.ct_explicit},
  {"-fd_hp_keep", FD_OI, &fd_opt.hp_keep},
  {"-fd_tail", FD_OI, &fd_opt.tail},
  {"-fd_reorder", FD_OI, &fd_opt.reorder},
  {"-fd_profile", FD_OI, &fd_opt.profile},
  {"-fd_verbose", FD_OI, &fd_opt.verbose},
  {"-fd3d_nk", FD_OI, &fd_opt.fd3d_nk},
  {"-fd3d_kdamp", FD_OD, &fd_opt.fd3d_kdamp},
  {"-fd3d_active", FD_OI, &fd_opt.fd3d_active},
  {"-fd3d_dp", FD_OI, &fd_opt.fd3d_dp},
  {"-fd3d_dp_tol", FD_OD, &fd_opt.fd3d_dp_tol},
  {"-fd3d_corners", FD_OI, &fd_opt.fd3d_corners},
  {"-fd_strips_solver", FD_OL, &fd_opt.strips_solver},
  {"-fd_strips_trim", FD_OI, &fd_opt.strips_trim},
  {"-fd_surf_jacobi", FD_OI, &fd_opt.surf_jacobi},
  {"-fd_surf_aa", FD_OI, &fd_opt.surf_aa},
  {"-fd_msurf_cut", FD_OD, &fd_opt.msurf_cut},
  {"-fd_msurf_taper", FD_OD, &fd_opt.msurf_taper},
  {"-fd3d_h6_junction", FD_OI, &fd_opt.fd3d_h6_junction},
  {"-fd3d_h6_gap", FD_OD, &fd_opt.fd3d_h6_gap},
  {"-fd3d_dump", FD_OS, fd_opt.fd3d_dump},
  {"-fd3d_debug", FD_OI, &fd_opt.fd3d_debug},
  {"-fd_debug_iters", FD_OI, &fd_opt.debug_iters},
  {"-fd_strips_diag", FD_OI, &fd_opt.strips_diag},
  {"-fd3d_dp_diag", FD_OI, &fd_opt.fd3d_dp_diag},
};
#define FD_NOPT ((int)(sizeof(fd_opt_table)/sizeof(fd_opt_table[0])))

/* the name of setting k, NULL beyond the last */
const char *fd_opts_name(int k)
{
  return (k >= 0 && k < FD_NOPT) ? fd_opt_table[k].name : NULL;
}

/* set one setting by its option name; 1 done, 0 not a name of the table, -1 value not known */
int fd_opts_set(const char *name, const char *val)
{
  int k;
  const struct fd_opt_entry *o;
  for(k = 0; k < FD_NOPT; k++)
    if(!strcmp(name, fd_opt_table[k].name))
      break;
  if(k == FD_NOPT)
    return 0;
  o = &fd_opt_table[k];
  if(o->kind == FD_OI)
    *(int *)o->p = (val && val[0]) ? atoi(val) : 1;
  else if(o->kind == FD_OD)
    *(double *)o->p = (val && val[0]) ? atof(val) : 0.0;
  else if(o->kind == FD_OS){
    snprintf((char *)o->p, 256, "%s", val ? val : "");
  }else if(o->kind == FD_OM){
    if(val && !strcmp(val, "dwn"))
      *(int *)o->p = FD_HP_DWN;
    else if(val && !strcmp(val, "cdh"))
      *(int *)o->p = FD_HP_CDH;
    else
      return -1;
  }else{
    if(val && !strcmp(val, "lu"))
      *(int *)o->p = 0;
    else if(val && !strcmp(val, "circ"))
      *(int *)o->p = 1;
    else if(val && !strcmp(val, "bj"))
      *(int *)o->p = 2;
    else
      return -1;
  }
  return 1;
}

/* the test drivers' own switches (case variants, reference stations, ...): "-name value" pairs of
   their command lines that are not settings of fd_opts, looked up with fd_arg */
#define FD_NARG 64
static int fd_narg = 0;
static const char *fd_arg_name[FD_NARG], *fd_arg_val[FD_NARG];

/* the value given for a driver's switch, NULL if it was not given */
const char *fd_arg(const char *name)
{
  int k;
  for(k = 0; k < fd_narg; k++)
    if(!strcmp(name, fd_arg_name[k]))
      return fd_arg_val[k];
  return NULL;
}

/* -name with name a lower-case letter followed by letters, digits or _ (not a negative number or
   the placeholder "-") */
static int fd_is_option(const char *a)
{
  int i;
  if(a[0] != '-' || a[1] < 'a' || a[1] > 'z')
    return 0;
  for(i = 2; a[i]; i++)
    if(!((a[i] >= 'a' && a[i] <= 'z') || (a[i] >= '0' && a[i] <= '9') || a[i] == '_'))
      return 0;
  return 1;
}

/* a test driver's command line: settings go to fd_opts, other "-name value" pairs to fd_arg, the rest stays in argv; returns the
   new argc */
int fd_opts_args(int argc, char **argv)
{
  int i, k;
  k = 1;
  for(i = 1; i < argc; i++){
    if(fd_is_option(argv[i]) && i + 1 < argc){
      if(fd_opts_set(argv[i], argv[i + 1]) == 0 && fd_narg < FD_NARG){
        fd_arg_name[fd_narg] = argv[i];
        fd_arg_val[fd_narg] = argv[i + 1];
        fd_narg++;
      }
      i++;                                      /* every option takes a value on a driver's line */
      continue;
    }
    argv[k++] = argv[i];
  }
  argv[k] = NULL;
  return k;
}
