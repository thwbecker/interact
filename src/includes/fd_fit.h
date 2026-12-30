/* quadratic fit of a stretch of a lag series (src/rsf_solve/fd_fit.c) */
#ifndef FD_FIT_H
#define FD_FIT_H
int fd_quad_fit(const double *w, int a, int b, double tol, double lnorm, double *cf);
#endif
