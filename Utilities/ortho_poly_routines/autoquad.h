/*	Header file for automatic integrator functions (AUTOQUAD.C, QUAD.C
   and QUAD2.C). Defines global/external variables and functions
   prototypes.

   03/01/92: Creation. Updating integrator for Borland c++ 3.0.
	     Paulo L. C. Lage.
*/

/* Function prototypes */

int automatic_quadrature (int,  int (*)(double, double *), int , double *, double *,
			  double *, double *, double *, double *, double *,
			  int *, int , int );

int adaptative_quadrature (int , int (*)(double, double *), double , double , double *,
			   double *, int , int , double *);

int quad (int , double , double , int (*)(double, double *), double *, int , double *,
	  double *);

/* Interface for FORTRAN USERS */

int AUTOQUAD (int *, int (*)(), int *, double *, double *, double *,
	      double *, double *, double *, double *, int *, int *, int *);

int QUAD (int *, double *, double *, int (*)(), double *, int *, double *,
	  double *);

/* Global variables and macro definitions */

#ifdef __QUAD_C
 int XALLOC=66, NQUAD=7;
#else
# ifdef __AUTOQUAD_C
    extern int XALLOC;
# else
    extern int XALLOC, NQUAD;
# endif
#endif

/* Comment for microcomputer calculation (2 int register variables only) */

#define MAINFRAME


