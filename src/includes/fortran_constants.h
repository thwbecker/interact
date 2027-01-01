/*
   constants for the Fortran routines, the same as PI and TWOPI of
   constants.h, which lack the exponent Fortran needs for real*8

   in fixed form code (.F), keep those on a line of their own, as all
   beyond column 72 is ignored, without a warning, after expansion
*/
#define FORTRAN_PI 3.14159265358979323846264338327950288D0
#define FORTRAN_TWOPI 6.28318530717958647692528676655900577D0
