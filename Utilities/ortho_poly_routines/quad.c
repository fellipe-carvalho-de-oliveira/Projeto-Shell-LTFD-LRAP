/* This function numerically integrates a given set of functions (or a
   distribution)over a given interval using a sequence of interlacing
   quadrature rules based on the 3-point Gauss-Legendre quadrature rule.
   The abscissae and weigths are stored internally in the static area.

   Parameters :

	dim	: function dimension (distribution dimension)
	a,b	: interval of integration (a,b)
	func 	: the function for distribution calculation in the form
			int func (double x, double *f)
		  (any return value !=0 will interrupt the execution!)
	prec	: precision, that is maximum relative difference between
		  two consecutive integrated distributions (if the absolute
		  value is small, the absolute difference is used). RETURNS
		  precision achieved.
	n	: maximum number of interlacing rules to be used
		  (these are : 1,3,7,15,31,63,127-point rules with degrees
		   1,5,11,23,47,95,191 respectively). Note that if n>NQUAD
		   n is set to NQUAD.
	f	: final integration values (dim)
	scratch	: working area (dim*M[n-1]+2 <= dim*66)

   Global variables :

	XALLOC	: maximum number of x values plus 2. It should used externally
		  for allocation purposes (scratch[dim*XALLOC])
	NQUAD	: number of integration rules

   Return values :

	 0	: precision achieved
	-1	: precision not achieved
	-2	: parameter value error
	-3	: func() returned error code

   3/28/91 : Routine creation. Paulo Lage.
*/

#include <stdio.h>
#include <math.h>
#include <string.h>

#define __QUAD_C
#include "autoquad.h"

#ifndef MAINFRAME

#include <dos.h>
extern unsigned _stklen=10000U;

#endif

static int M[7]={1,2,4,8,16,32,64};

static double x[64] =
{ 0.000000000000000, 0.0281846489497457, 0.0563443130465928, 0.084454040083711,
  0.112488943133187, 0.140424233152560, 0.168235251552207, 0.195897502711100,
  0.223386686428967, 0.250678730303483, 0.277749822021824, 0.304576441556714,
  0.331135393257977, 0.357403837831532, 0.383359324198730, 0.408979821229889,
  0.434243749346803, 0.459130011989832, 0.483618026945841, 0.507687757533717,
  0.531319743644376, 0.554495132631933, 0.577195710052046, 0.599403930242243,
  0.621102946737226, 0.642276642509759, 0.662909660024781, 0.682987431091079,
  0.702496206491527, 0.721423085370099, 0.739756044352695, 0.757483966380514,
  0.774596669241483, 0.791084933799848, 0.806940531950218, 0.822156254364980,
  0.836725938168869, 0.850644494768350, 0.863907938193690, 0.876513414484705,
  0.888459232872257, 0.899744899776940, 0.910371156957004, 0.920340025470012,
  0.929654857429740, 0.938320397779593, 0.946342858373403, 0.953730006425761,
  0.960491268708020, 0.966637851558417, 0.972182874748582, 0.977141514639706,
  0.981531149553740, 0.985371499598520, 0.988684757547429, 0.991495721178106,
  0.993831963212755, 0.995724104698407, 0.997206259372222, 0.998316635318407,
  0.999098124967668, 0.999598799671911, 0.999872888120358, 0.999982430354892},

W1=2.0000000000000000,

W3[2] = { 8.88888888888889e-01, 5.55555555555556e-01},

W7[4] = { 4.50916538658474e-01, 4.01397414775962e-01, 2.68488089868333e-01,
	  1.04656226026467e-01},

W15[8] = { 2.25510499798207e-01, 2.19156858401587e-01, 2.00628529376989e-01,
	   1.71511909136391e-01, 1.34415255243784e-01, 9.29271953151245e-02,
	   5.16032829970797e-02, 1.70017196299403e-02},

W31[16] = { 1.12755256720769e-01, 1.11956873020953e-01, 1.09578421055925e-01,
	    1.05669893580235e-01, 1.00314278611796e-01, 9.36271099812645e-02,
	    8.57559200499903e-02, 7.68796204990035e-02, 6.72077542959907e-02,
            5.69795094941234e-02, 4.64628932617580e-02, 3.59571033071293e-02,
            2.58075980961767e-02, 1.64460498543878e-02, 8.43456573932111e-03,
	    2.54478079156187e-03},

W63[32] = { 5.63776283603847e-02, 5.62776998312543e-02, 5.59784365104763e-02,
            5.54814043565594e-02, 5.47892105279629e-02, 5.39054993352661e-02,
            5.28349467901165e-02, 5.15832539520485e-02, 5.01571393058995e-02,
            4.85643304066732e-02, 4.68135549906280e-02, 4.49145316536322e-02,
            4.28779600250077e-02, 4.07155101169443e-02, 3.84398102494555e-02,
            3.60644327807826e-02, 3.36038771482077e-02, 3.10735511116880e-02,
            2.84897547458336e-02, 2.58696793272147e-02, 2.32314466399103e-02,
            2.05942339159127e-02, 1.79785515681283e-02, 1.54067504665595e-02,
	    1.29038001003513e-02, 1.04982469096213e-02, 8.22300795723593e-03,
	    6.11550682211725e-03, 4.21763044155885e-03, 2.57904979468569e-03,
	    1.26515655623007e-03, 3.63221481845531e-04},

W127[64] = { 2.81888141801924e-02, 2.81763190330166e-02, 2.81388499156272e-02,
	     2.80764557938172e-02, 2.79892182552382e-02, 2.78772514766137e-02,
	     2.77407021782797e-02, 2.75797495664819e-02, 2.73946052639814e-02,
	     2.71855132296248e-02, 2.69527496676330e-02, 2.66966229274504e-02,
	     2.64174733950583e-02, 2.61156733767061e-02, 2.57916269760242e-02,
	     2.54457699654648e-02, 2.50785696529498e-02, 2.46905247444877e-02,
	     2.42821652033366e-02, 2.38540521060385e-02, 2.34067774953140e-02,
	     2.29409642293877e-02, 2.24572658268161e-02, 2.19563663053178e-02,
	     2.14389800125039e-02, 2.09058514458120e-02, 2.03577550584722e-02,
	     1.97954950480975e-02, 1.92199051247278e-02, 1.86318482561388e-02,
	     1.80322163903913e-02, 1.74219301594642e-02, 1.68019385741039e-02,
	     1.61732187295777e-02, 1.55367755558440e-02, 1.48936416648152e-02,
	     1.42448773729168e-02, 1.35915710097655e-02, 1.29348396636074e-02,
	     1.22758305600828e-02, 1.16157233199551e-02, 1.09557333878379e-02,
	     1.02971169579564e-02, 9.64117772970254e-03, 8.98927578406414e-03,
	     8.34283875396816e-03, 7.70337523327974e-03, 7.07248999543356e-03,
	     6.45190005017574e-03, 5.84344987583564e-03, 5.24912345480886e-03,
	     4.67105037211432e-03, 4.11150397865469e-03, 3.57289278351730e-03,
	     3.05775341017553e-03, 2.56876494379402e-03, 2.10881524572663e-03,
	     1.68114286542147e-03, 1.28952408261042e-03, 9.38369848542382e-04,
	     6.32607319362634e-04, 3.77746646326985e-04, 1.80739564445388e-04,
	     5.05360952078625e-05},

*w[7] = {&W1, W3, W7, W15, W31, W63, W127};

#define fw(i)	(scratch+dim*((i)+2))
#define Fw(i,j) scratch[dim*((i)+2)+(j)]
#define faux	(scratch+dim)
#define Faux(j) scratch[dim+(j)]
#define fold	scratch
#define Fold(i) scratch[i]
#define F(i)	f[i]
#define W(i,j)	(*(w[i]+(j)))

int quad (int dim, double a, double b, int (*func)(), double *prec,
	  int n, double *f, double *scratch)
{
 double error, dy, yo, aux;
 register int j,k;

#ifdef MAINFRAME
 register int i;
#else
 int i;
#endif

 int jump, already;
 static int zero=0;
 void *memset(), *memcpy();

 if(dim<1) return(-2);
 if(n>NQUAD) n=NQUAD;

 /* Scaling */

 yo=(b+a)/2;
 dy=(b-a)/2;

 if((*func)(yo+dy*x[0],fold)) return(-3);
 memcpy(fw(0),fold,dim*sizeof(double));
 for(k=0;k<dim;k++) Fold(k)*=dy*W1;
 for(jump=1,i=1;i<NQUAD;i++) jump*=2;
 for(i=1;i<n;i++)	/* for each quadrature rule */
    {
     error=0;
     memset(f,zero,dim*sizeof(double));	/* put 0 over F[i] */

     /* Calculate the integrated distribution */

     jump/=2;
     for(j=0,already=1;j<M[NQUAD-1];j+=jump) /* for each quadrature point */
	{
	 if(already) already=0;
	 else			/* point to be calculated */
	   {
	    if((*func)(yo+dy*x[j],fw(j))) return(-3);
	    if((*func)(yo-dy*x[j],faux)) return(-3);
	    for(k=0;k<dim;k++) Fw(j,k)+=Faux(k);
	    already=1;
	   }
	 for(k=0;k<dim;k++) F(k)+=dy*W(i,j/jump)*Fw(j,k);
	}

     /* Distributions comparison */

     for(k=0;k<dim;k++)
	{
	 aux=fabs(F(k));
	 aux=(aux>1E-100 ? fabs(F(k)-Fold(k))/aux : fabs(F(k)-Fold(k)) );
	 if(aux>error) error=aux;
	}
     if(error<(*prec)) break;
     memcpy(fold,f,dim*sizeof(double));	/* copy F[i] to Fold[i] */
    }
 (*prec)=error;
 if(i==n) return(-1);
 return(0);
}

/* Interface for FORTRAN users */

int QUAD (int *pdim, double *pa, double *pb, int (*func)(), double *prec,
	  int *pn, double *f, double *scratch)
{
 return(quad ((*pdim),(*pa),(*pb),func,prec,(*pn),f,scratch));
}
