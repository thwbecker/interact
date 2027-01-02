/* 3-D fully dynamic extension, stress of rectangular slip elements in a whole space (Tada, 2006); see fd3d.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "fd3d.h"
#include "fd_fit.h"
#include "fd_opts.h"
#include "fd3d_internal.h"

/* ---------------- Tada (2006) Appendix A ---------------- */
/* Heaviside step (0 at 0) and sign, as in fd_kernels.c */
double fd3d_H(double x)
{
  return x > 0.0 ? 1.0 : 0.0;
}
/* sign of x, 0 at 0 */
double fd3d_sgn(double x)
{
  return x > 0.0 ? 1.0 : (x < 0.0 ? -1.0 : 0.0);
}
/* square root of the positive part (the kernels' sqrt(t^2 - r^2/c^2) before the arrival) */
double fd3d_sq(double a)
{
  return a > 0.0 ? sqrt(a) : 0.0;
}

/* the auxiliary functions g1 .. g4 of Tada (2006), Appendix A, for wave speed c (cL or cT) */
static double g1(double x1, double x2, double x3, double t, double c)
{
  double chi1 = sqrt(x1*x1 + x3*x3), R = sqrt(x1*x1 + x2*x2 + x3*x3), s = fd3d_sq(t*t - chi1*chi1/(c*c));
  double A = 2.0*fd3d_H(x2)*fd3d_H(t - chi1/c) - fd3d_sgn(x2)*fd3d_H(t - R/c);
  return s*s*s*A + (x2*(2.0*R*R + chi1*chi1)/(2.0*R*R*R)*t*t*t - 3.0*x2*chi1*chi1/(2.0*c*c*R)*t)*fd3d_H(t - R/c);
}
/* g2, g3, g4: further time functions of Tada (2006) for a quadrant of slip, wave speed c, as g1 */
static double g2(double x1, double x2, double x3, double t, double c)
{
  double chi1 = sqrt(x1*x1 + x3*x3), R = sqrt(x1*x1 + x2*x2 + x3*x3);
  double A = 2.0*fd3d_H(x2)*fd3d_H(t - chi1/c) - fd3d_sgn(x2)*fd3d_H(t - R/c);
  return fd3d_sq(t*t - chi1*chi1/(c*c))*A + x2/R*t*fd3d_H(t - R/c);
}
/* g3: the arctangent terms */
static double g3(double x1, double x2, double x3, double t, double c)
{
  double chi1 = sqrt(x1*x1 + x3*x3), R = sqrt(x1*x1 + x2*x2 + x3*x3);
  double A = 2.0*fd3d_H(x2)*fd3d_H(t - chi1/c) - fd3d_sgn(x2)*fd3d_H(t - R/c);
  return atan(fd3d_sq(t*t - chi1*chi1/(c*c))/(x1/c))*A + atan(x2/x1)*fd3d_H(t - R/c);
}
/* g4: the cubic in time after the arrival at distance R */
static double g4(double R, double t, double c)
{
  return (t*t*t - R*R/(c*c)*t)*fd3d_H(t - R/c);
}

/* L_31/1 of Tada (2006): the 31 stress of a quadrant of unit slip rate along x1 (the strike-slip
   traction on the fault plane), the building block of the square-element ramp response */
double fd3d_L31(double x1, double x2, double x3, double t, double cL, double cT)
{
  double p = cT/cL, chi1 = sqrt(x1*x1 + x3*x3), chi2 = sqrt(x2*x2 + x3*x3), R = sqrt(x1*x1 + x2*x2 + x3*x3);
  double c3 = cT*cT*cT, chi1_2 = chi1*chi1, chi1_4 = chi1_2*chi1_2, chi1_6 = chi1_4*chi1_2, R5 = R*R*R*R*R;
  double v = fd3d_H(x1)*fd3d_H(x2)*fd3d_H(t - fabs(x3)/cT) - (g3(x1, x2, x3, t, cT) + g3(x2, x1, x3, t, cT))/(2.0*M_PI) - 2.0*c3*x1*(3.0*x3*x3 - x1*x1)/(3.0*M_PI*chi1_6)*(g1(x1, x2, x3, t, cL) - g1(x1, x2, x3, t, cT));
  if(x3 != 0.0)
    v += - c3*x1*x2*x3*x3/(M_PI*R5*chi1_2)*(g4(R, t, cL) - g4(R, t, cT)) - 2.0*cT*x1*x3*x3/(M_PI*chi1_4)*(p*p*g2(x1, x2, x3, t, cL) - g2(x1, x2, x3, t, cT));
  v += cT*x2/(2.0*M_PI*chi2*chi2)*g2(x2, x1, x3, t, cT);
  return v;
}

/* full quadrant Green's functions (Tada 2006, A18-A27): L_ij/1 (slip along x1) and
   L_ij/3 (opening), returned as s[6] = (11, 22, 33, 12, 31, 32) */
static double g5(double R, double t, double c)
{
  return (t - R/c)*fd3d_H(t - R/c);
}
/* all six components L_ij/1 (slip along x1) of the quadrant response, s = (11, 22, 33, 12, 31, 32) */
void fd3d_L1_all(double x1, double x2, double x3, double t, double cL, double cT, double s[6])
{
  double p = cT/cL, chi1 = sqrt(x1*x1 + x3*x3), chi2 = sqrt(x2*x2 + x3*x3), R = sqrt(x1*x1 + x2*x2 + x3*x3);
  double c3 = cT*cT*cT, chi1_2 = chi1*chi1, R5 = R*R*R*R*R, pi = M_PI;
  double dg1 = g1(x1, x2, x3, t, cL) - g1(x1, x2, x3, t, cT), dg4 = g4(R, t, cL) - g4(R, t, cT);
  double g2L = g2(x1, x2, x3, t, cL), g2T = g2(x1, x2, x3, t, cT), g2sT = g2(x2, x1, x3, t, cT);
  s[0] = -2.0*c3*x3*(3.0*x1*x1 - x3*x3)/(3.0*pi*chi1_2*chi1_2*chi1_2)*dg1 - c3*x1*x1*x2*x3/(pi*R5*chi1_2)*dg4 - cT*x3/(pi*chi1_2)*((1.0 - 2.0*p*p + 2.0*p*p*x1*x1/chi1_2)*g2L + (1.0 - 2.0*x1*x1/chi1_2)*g2T);
  s[3] = c3*x1*x3/(pi*R5)*dg4 - cT*x3/(2.0*pi*chi2*chi2)*g2sT;
  s[1] = c3*x2*x3/(pi*R5)*dg4 - (1.0 - 2.0*p*p)*cT*x3/(pi*chi1_2)*g2L;
  s[4] = fd3d_L31(x1, x2, x3, t, cL, cT);
  s[5] = c3/(pi*R5)*(x3*x3 - R*R/3.0)*dg4 + cT/(pi*R)*(2.0*p*p/3.0*g5(R, t, cL) - g5(R, t, cT)/6.0);
  s[2] = 2.0*c3*x3*(3.0*x1*x1 - x3*x3)/(3.0*pi*chi1_2*chi1_2*chi1_2)*dg1 - c3*x2*x3*x3*x3/(pi*R5*chi1_2)*dg4 - cT*x3/(pi*chi1_2)*((1.0 - 2.0*p*p + 2.0*p*p*x3*x3/chi1_2)*g2L + (1.0 - 2.0*x3*x3/chi1_2)*g2T);
}
/* L_11/3: the 11 stress of a quadrant of unit opening rate (used for L_11/3 and L_22/3) */
static double L11_3(double x1, double x2, double x3, double t, double cL, double cT)
{
  double p = cT/cL, chi1 = sqrt(x1*x1 + x3*x3), chi2 = sqrt(x2*x2 + x3*x3), R = sqrt(x1*x1 + x2*x2 + x3*x3);
  double c3 = cT*cT*cT, chi1_2 = chi1*chi1, R5 = R*R*R*R*R, pi = M_PI;
  double dg1 = g1(x1, x2, x3, t, cL) - g1(x1, x2, x3, t, cT), dg4 = g4(R, t, cL) - g4(R, t, cT);
  return (1.0 - 2.0*p*p)/p*fd3d_H(x1)*fd3d_H(x2)*fd3d_H(t - fabs(x3)/cL) - (1.0 - 2.0*p*p)/(2.0*pi*p)*(g3(x1, x2, x3, t, cL) + g3(x2, x1, x3, t, cL)) - 2.0*c3*x1*(3.0*x3*x3 - x1*x1)/(3.0*pi*chi1_2*chi1_2*chi1_2)*dg1 - c3*x1*x2*x3*x3/(pi*R5*chi1_2)*dg4 - 2.0*cT*x1*x3*x3/(pi*chi1_2*chi1_2)*(p*p*g2(x1, x2, x3, t, cL) - g2(x1, x2, x3, t, cT)) + (1.0 - 2.0*p*p)*cT*x2/(pi*chi2*chi2)*g2(x2, x1, x3, t, cL);
}
/* all six components L_ij/3 (opening) of the quadrant response, by L11_3 and symmetry with fd3d_L1_all */
void fd3d_L3_all(double x1, double x2, double x3, double t, double cL, double cT, double s[6])
{
  double p = cT/cL, chi1 = sqrt(x1*x1 + x3*x3), chi2 = sqrt(x2*x2 + x3*x3), R = sqrt(x1*x1 + x2*x2 + x3*x3);
  double c3 = cT*cT*cT, R5 = R*R*R*R*R, pi = M_PI, dg4 = g4(R, t, cL) - g4(R, t, cT), a[6], b[6];
  s[0] = L11_3(x1, x2, x3, t, cL, cT);
  s[1] = L11_3(x2, x1, x3, t, cL, cT);
  s[3] = c3/(pi*R5)*(x3*x3 - R*R/3.0)*dg4 + cT/(pi*R)*((1.0 - 4.0*p*p/3.0)*g5(R, t, cL) - 2.0/3.0*g5(R, t, cT));
  fd3d_L1_all(x1, x2, x3, t, cL, cT, a);
  s[4] = a[2];          /* L_31/3 = L_33/1 */
  fd3d_L1_all(x2, x1, x3, t, cL, cT, b);
  s[5] = b[2];          /* L_32/3 by symmetry */
  s[2] = 1.0/p*fd3d_H(x1)*fd3d_H(x2)*fd3d_H(t - fabs(x3)/cL) - 1.0/(2.0*pi*p)*(g3(x1, x2, x3, t, cL) + g3(x2, x1, x3, t, cL)) + 2.0*c3*x1*(3.0*x3*x3 - x1*x1)/(3.0*pi*pow(chi1, 6))*(g1(x1, x2, x3, t, cL) - g1(x1, x2, x3, t, cT)) + 2.0*c3*x2*(3.0*x3*x3 - x2*x2)/(3.0*pi*pow(chi2, 6))*(g1(x2, x1, x3, t, cL) - g1(x2, x1, x3, t, cT)) + c3*x1*x2*x3*x3/(pi*R5)*(1.0/(chi1*chi1) + 1.0/(chi2*chi2))*dg4 + cT*x1/(pi*chi1*chi1)*((2.0*(1.0 - p*p) + 2.0*p*p*x3*x3/(chi1*chi1))*g2(x1, x2, x3, t, cL) - 2.0*x3*x3/(chi1*chi1)*g2(x1, x2, x3, t, cT)) + cT*x2/(pi*chi2*chi2)*((2.0*(1.0 - p*p) + 2.0*p*p*x3*x3/(chi2*chi2))*g2(x2, x1, x3, t, cL) - 2.0*x3*x3/(chi2*chi2)*g2(x2, x1, x3, t, cT));
}
/* the stress tensor of a rectangle |x1| <= a1, |x2| <= a2 of unit slip rate (comp 1, 2: along x1,
   x2; 3: opening) since t = 0, as the signed sum of its four corner quadrants */
static void rect_tensor0(double x1, double x2, double x3, double t, double a1, double a2, double cL, double cT, double rho, int comp, double s[6])
{
  double mu = rho*cT*cT, q[6];
  int k, i1, i2;
  double c1;
  double c2;
  double sg;
  double r[6];
  for(k = 0; k < 6; k++)
    s[k] = 0.0;
  for(i1 = 0; i1 < 2; i1++)
    for(i2 = 0; i2 < 2; i2++){
      c1 = i1 ? a1 : -a1;
      c2 = i2 ? a2 : -a2;
      sg = (i1 == i2) ? 1.0 : -1.0;
      if(comp == 3)
        fd3d_L3_all(x1 - c1, x2 - c2, x3, t, cL, cT, q);
      else if(comp == 2){
        /* slip along x2: L_ij/2(x1, x2) = L_i'j'/1(x2, x1) with the indices 1 <-> 2 swapped */

        fd3d_L1_all(x2 - c2, x1 - c1, x3, t, cL, cT, r);
        q[0] = r[1];
        q[1] = r[0];
        q[2] = r[2];
        q[3] = r[3];
        q[4] = r[5];
        q[5] = r[4];
      }else
        fd3d_L1_all(x1 - c1, x2 - c2, x3, t, cL, cT, q);
      for(k = 0; k < 6; k++)
        s[k] += sg*q[k];
    }
  for(k = 0; k < 6; k++)
    s[k] *= -mu/(2.0*cT);
}
/* full stress tensor (11, 22, 33, 12, 31, 32) at (x1, x2, x3) from unit rate since t = 0 on the
   rectangle |xi1| < a1, |xi2| < a2: comp 1 slip along x1, comp 2 slip along x2, comp 3 opening. Receivers on the
   extension of an element edge hit removable 0/0: averaged over a tiny symmetric offset */
void fd3d_rect_ramp_tensor(double x1, double x2, double x3, double t, double a1, double a2,
    double cL, double cT, double rho, int comp, double s[6])
{
  double e = 1e-9*(a1 > a2 ? a1 : a2), lo[6], hi[6];
  int k;
  /* in the source plane the quadrant fields are singular along the shared edge line and cancel
     only between quadrants: a larger offset (1e-3 a) avoids the cancellation, off the plane the
     0/0 is removable and 1e-7 a suffices (same rule as tada_quad.py) */
  double d = (fabs(x3) < e ? 1e-3 : 1e-7)*(a1 > a2 ? a1 : a2);
  if((fabs(fabs(x1) - a1) < e) || (fabs(fabs(x2) - a2) < e)){
    rect_tensor0(x1 - d, x2 - d, x3, t, a1, a2, cL, cT, rho, comp, lo);
    rect_tensor0(x1 + d, x2 + d, x3, t, a1, a2, cL, cT, rho, comp, hi);
    for(k = 0; k < 6; k++)
      s[k] = 0.5*(lo[k] + hi[k]);
  }else
    rect_tensor0(x1, x2, x3, t, a1, a2, cL, cT, rho, comp, s);
}

/* sigma_31 at (x1, x2, x3) from unit slip rate along x1 on the square |xi| < a since t = 0 */
double fd3d_square_ramp(double x1, double x2, double x3, double t, double a, double cL, double cT, double rho)
{
  double mu = rho*cT*cT, s = 0.0;
  s += fd3d_L31(x1 + a, x2 + a, x3, t, cL, cT);
  s -= fd3d_L31(x1 - a, x2 + a, x3, t, cL, cT);
  s -= fd3d_L31(x1 + a, x2 - a, x3, t, cL, cT);
  s += fd3d_L31(x1 - a, x2 - a, x3, t, cL, cT);
  return -mu/(2.0*cT)*s;
}
