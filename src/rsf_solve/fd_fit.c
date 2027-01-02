/* fit of the lag series of the compressed fully dynamic tables, 2-D (fd_tables.c) and 3-D (fd3d_*.c), see fd_fit.h */
#include <math.h>
#include "fd_fit.h"

/* least-squares quadratic through w[a..b] (index l is lag l + 1) in a local basis, converted to the
   coefficients cf of 1, y, y^2 with y = (l + 1)/lnorm; 0 if a point misses by more than tol */
int fd_quad_fit(const double *w, int a, int b, double tol, double lnorm, double *cf)
{
  double lm, h, t, A[3][4], f, piv, al, be, y, r;
  double e[3];
  int l, i, j, k, ip;
  lm = 0.5*(a + b);
  h = 0.5*(b - a);
  for(i = 0; i < 3; i++)
    for(j = 0; j < 4; j++)
      A[i][j] = 0.0;
  for(l = a; l <= b; l++){
    t = (l - lm)/h;
    A[0][0] += 1.0;
    A[0][1] += t;
    A[0][2] += t*t;
    A[1][2] += t*t*t;
    A[2][2] += t*t*t*t;
    A[0][3] += w[l];
    A[1][3] += t*w[l];
    A[2][3] += t*t*w[l];
  }
  A[1][0] = A[0][1];
  A[1][1] = A[0][2];
  A[2][0] = A[0][2];
  A[2][1] = A[1][2];
  for(k = 0; k < 3; k++){                       /* Gauss with partial pivoting */
    ip = k;
    for(i = k + 1; i < 3; i++)
      if(fabs(A[i][k]) > fabs(A[ip][k]))
        ip = i;
    for(j = 0; j < 4; j++){
      f = A[k][j];
      A[k][j] = A[ip][j];
      A[ip][j] = f;
    }
    piv = A[k][k];
    if(piv == 0.0)
      return 0;
    for(i = k + 1; i < 3; i++){
      f = A[i][k]/piv;
      for(j = k; j < 4; j++)
        A[i][j] -= f*A[k][j];
    }
  }
  for(k = 2; k >= 0; k--){
    f = A[k][3];
    for(j = k + 1; j < 3; j++)
      f -= A[k][j]*e[j];
    e[k] = f/A[k][k];
  }
  /* t = al y + be */
  al = lnorm/h;
  be = -(lm + 1.0)/h;
  cf[0] = e[0] + e[1]*be + e[2]*be*be;
  cf[1] = e[1]*al + 2.0*e[2]*al*be;
  cf[2] = e[2]*al*al;
  for(l = a; l <= b; l++){                      /* verify the form that is evaluated */
    y = (l + 1)/lnorm;
    r = cf[0] + cf[1]*y + cf[2]*y*y - w[l];
    if(fabs(r) > tol)
      return 0;
  }
  return 1;
}
