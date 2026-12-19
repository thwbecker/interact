#define COMP_PRECISION float
#define C_PREC real*4

#define I_MATRIX_PREC float

/* those emit the definitions SUM_ARR_PREC_IN_DOUBLE and
   A_MATRIX_PREC_IN_DOUBLE and hence make both single precision */

#define EPS_COMP_PREC 1.0e-7
#define EPS_AMAT_PREC 1.0e-7
#define EPS_COMP_PREC_FOR_NAN 5.0e-7
/* singularity threshold of tdd_coeff.F (kept at its former local value, ten times the above) */
#define EPS_COMP_PREC_FOR_NAN_TDD 5.0e-6

#define EPS_FOR_FORTRAN 1.0e-7
#define FORTRAN_ZERO 0.0
#define FORTRAN_UNITY 1.0

#define ONE_CP_FORMAT "%f"
#define ONE_IP_FORMAT "%f"
#define TWO_CP_FORMAT "%f %f"
#define TWO_IP_FORMAT "%f %f"
#define THREE_CP_FORMAT "%f %f %f"
#define THREE_CPI_FORMAT "%f %f %f %i"
#define SIX_CP_FORMAT "%f %f %f %f %f %f"
#define NINE_CP_FORMAT "%f %f %f %f %f %f %f %f %f"
#define TWELVE_CP_FORMAT "%f %f %f %f %f %f %f %f %f %f %f %f"
#define FIFTEEN_CP_FORMAT "%f %f %f %f %f %f %f %f %f %f %f %f %f %f %f"
#define PATCH_CP_FORMAT "%f %f %f %f %f %f %f %i"
#define RS_CP_FORMAT "%f %f %f %f %f %f %i"
#define FIELD_CP_FORMAT "%f %f %i %f %f %i %f %f %i"
#define IIF_CP_FORMAT "%i %i %f"
#define IF_CP_FORMAT "%i %f"
#define FLTDAT_FORMAT "%f %f %f %f %f %f %f %f %f %f %f %i %i"
#define FLTDAT_BLK_FORMAT "%*f %*f %*f %*f %*f %f %f %f %*f %*f %*f %*i %*i"

#define EISPACK_RS eispack_s_rs_

