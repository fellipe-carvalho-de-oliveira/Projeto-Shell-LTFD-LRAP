/* This function performs a numerical integration of a distribution (vector
   function of one variable) using an automatic semi-global adaptative
   algorithm. The basic quadrature function is quad(). It is responsible
   for carrying out the integration over the given subintervals.

   Presently, quad() corresponds to a sequence of interlacing quadrature
   formulae based on the 3-point Gauss-Legendre quadrature. There are two
   versions of quad() : QUAD.C and QUAD2.C. The former stores the
   abscissae and weigths internally while the latter reads these data from
   the file QUAD2.DAT (to avoid 'stack overflow' error). QUAD.C is
   recommended whenever the stack could be as large as necessary (mainfram
   computers).

   Parameters :

	dim	 : dimension of the distribution (or number of functions
		   to be integrated simultaneously)
	function : function that performs the the integrand calculation,
		   in the form
			int function (double x, double *f),  (f[dim])
		   If it returns a integer !=0 an error is assumed, and the
		   execution stops.
	nint	 : number of intervals (consecutive or not) where the
		   integration should be performed
	a,b	 : the lower and upper interval limits, respectively (nint)
	prec	 : the precision required in each interval (nint) (RETURNS
		   the precision achieved)
	iint	 : RETURNS the integrated distribution results for each
		   interval (dim*nint)
	Ig	 : RETURNS the integrated distribution results for the sum
		   of ALL interval (dim) (optional - passing NULL disable it)
	precIg	 : RETURNS the precision achieved in the overall interval (Ig)
		   (maximum of the sum of the relative precision multiplied by
		   the absolute value in each interval, divided by the
		   sum of absolute values (Ig)) (only meanfully if Ig!=NULL)
	Idone	 : RETURNS the the integrated distribution for ALL the
		   intervals where the required precision has been ACHIEVED.
		   It is useful because one could iterate only the intervals
		   where integration is difficult.
	done	 : RETURNS 1 if the integration in the corresponding interval
		   has been successful (precision achieved), and 0 otherwise
	nsubdiv	 : maximum number of subdivisions allowed for integration of
		   an interval (maximum number of subintervals for each
		   interval is 2*nsubdiv+1, because the subdivision is by 3)
	nquad	 : number of quadrature rules to be used in quad() (up to
		   the maximum possible : extern int NQUAD. If nquad>NQUAD
		   quad puts nquad=NQUAD).

   Return values :

	 0	: normal termination (with all intervals successfully
		  integrated or not)
	-1	: allocation error
	-2	: parameter value error
	-3	: execution aborted by integrand function error

   3/31/91 : Inclusion of no. of quadrature (parameter of quad()) as a
	     parameter in autoquad(). Paulo Lage.
   3/30/91 : Change in the convergence criterium : Idone[k] is added to
	     the denominator of error in each subinterval of
	     adaptative_quadrature(). This has been done because the algorithm
	     was giving results with much larger precision than the one
	     requested. Paulo L. C. Lage.
   3/29/91 : Routine creation. Paulo L. C. Lage.
*/

#include <stdlib.h>
#include <math.h>
#include <string.h>

#define __AUTOQUAD_C
#include "autoquad.h"

#define IINT(i)	(iint+dim*(i))
#define Iint(i,j) (*(iint+dim*(i)+(j)))
#define IW(i)	(iw+dim*(i))
#define Iw(i,j) (*(iw+dim*(i)+(j)))

static int *donew, zero=0;
static double *scratch, *iw, *aw, *bw, *precw, *Iold;


int automatic_quadrature (int dim, int (*function)(), int nint, double *a,
			  double *b, double *prec, double *iint, double *Ig,
			  double *precIg, double *Idone, int *done,
			  int nsubdiv, int nquad)
{
 int ret;
 register int k;

#ifdef MAINFRAME
 register int i;
#else
 int i;
#endif

 double PREC, aux, error;

 if(nint<1 || nsubdiv<1 || nquad<1) return(-2);
 if(a==NULL || b==NULL || prec==NULL || iint==NULL || Idone==NULL ||
    done==NULL) return(-2);
 for(k=0;k<nint;k++) if(a[k]>b[k] || prec[k]<=0) return(-2);

 /* Allocation of working areas */

 scratch=(double *)calloc(dim*XALLOC,sizeof(double));
 donew=(int *)calloc(2*nsubdiv+1,sizeof(int));
 aw=(double *)calloc(2*nsubdiv+1,sizeof(double));
 bw=(double *)calloc(2*nsubdiv+1,sizeof(double));
 precw=(double *)calloc(2*nsubdiv+1,sizeof(double));
 iw=(double *)calloc(dim*(2*nsubdiv+1),sizeof(double));
 Iold=(double *)calloc(dim,sizeof(double));
 if(scratch==NULL || donew==NULL || aw==NULL || bw==NULL || precw==NULL
    || iw==NULL || Iold==NULL) return(-1);

 /* Initializations */

 memset(Idone,zero,dim*sizeof(double));

 /* Numerical integration by semi-global approach : quadrature over all
    intervals */

 for(i=0;i<nint;i++)
    {
     PREC=prec[i];
     ret=quad(dim,a[i],b[i],function,&PREC,nquad,IINT(i),scratch);
     switch(ret)
       {
	case 0  :	/* precision achieved */
		  done[i]=1;
		  for(k=0;k<dim;k++) Idone[k]+=Iint(i,k);
		  prec[i]=PREC;
		  break;
	case -1 : 	/* precision not achieved */
		  done[i]=0;
		  break;
	case -2 : 	/* parameter value error */
	case -3	: 	/* function() returned error code */
		  return(ret);
	case -4 : return(-1);
       }
    }

 /* Numerical integration by semi-global approach - each time one interval
    is integrated by an adaptative global method */

 for(i=0;i<nint;i++)
    if(!done[i])
      {
       ret=adaptative_quadrature(dim,function,a[i],b[i],prec+i,IINT(i),
				 nsubdiv,nquad,Idone);
       switch(ret)
	 {
	  case 0  :	/* precision achieved */
		   done[i]=1;
		   for(k=0;k<dim;k++) Idone[k]+=Iint(i,k);
		   break;
	  case -1 : 	/* precision not achieved */
		   done[i]=0;
		   break;
	  case -2 : 	/* parameter value error */
	  case -3 : 	/* function() returned error code */
		   return(ret);
	 }
      }

 /* Overall integrated results */

 if(Ig!=NULL)
   {
    for(k=0;k<nint;k++) if(!done[k]) break;
    if(k==nint) memcpy(Ig,Idone,dim*sizeof(double));
    else
      {
       memset(Ig,zero,dim*sizeof(double));
       for(i=0;i<dim;i++)
	   for(k=0;k<nint;k++) Ig[i]+=Iint(k,i);
      }
/*
    for((*precIg)=i=0;i<dim;i++)
       {
	for(error=k=0;k<nint;k++) error+=prec[k]*fabs(Iint(k,i));
	aux=fabs(Ig[i]);
	error/=(aux>1e-100 ? aux : 1);
	if(error>(*precIg)) (*precIg)=error;
       }
*/
    for((*precIg)=i=0;i<dim;i++)
       {
	for(error=k=0;k<nint;k++) if(prec[k]>error) error=prec[k]; /* largest error */
	if(error>(*precIg)) (*precIg)=error;
       }
   }

 /* Desallocation of working areas */

 free(scratch); free(donew);
 free(aw); free(bw); free(precw);
 free(iw); free(Iold);

 return(0);
}

/* Here the working areas (allocated in the main routine) are :

	scratch		  : for quad()
	iw, aw, bw, precw : for subinterval integration
	Iold		  : for integrated distribution comparision
			    (global approach)

  Note that zero (global static int) is also used.

  Return values (similar to quad() return values) :

	 0	: normal termination, precision achieved
	-1	: normal termination, precision not achieved
	-2	: parameter value error
	-3	: execution aborted by integrand function error

  Note : I[dim] is assumed to bring the old integrated distribution
	 (if it were equal to zero, no problem would occurs, except
	 that at least one subdivision must occur for convergence).
*/

int adaptative_quadrature (int dim, int (*function)(), double a, double b,
			   double *prec, double *I, int nsubdiv, int nquad,
			   double *Idone)
{
 register int k;

#ifdef MAINFRAME
 register int i, j;
#else
 int i, j;
#endif

 int nw, ndone, ret, nwold, last, OKsub, DONEw;
 double error, aux, ba, PREC, sum, aux1;

 /* Initializations */

 last=0;
 memset(donew,zero,(2*nsubdiv+1)*sizeof(int));
 for(k=0;k<2*nsubdiv+1;k++) precw[k]=(*prec);
 aw[0]=a; bw[0]=b;

 /* Loop for integration by interval subdivision */

 nw=1; ndone=i=0;
 do
    {
     /* Interval analysis */

     nwold=nw;
     for(j=ndone;j<nwold;j++)
	{
	 if(donew[j])	/* subinterval reached precision */
	   {
	    if(j!=ndone) /* move the interval to the 'done' section */
	      {
	       aux=precw[j];
	       precw[j]=precw[ndone];
	       precw[ndone]=aux;
	       aux=aw[j];
	       aw[j]=aw[ndone];
	       aw[ndone]=aux;
	       aux=bw[j];
	       bw[j]=bw[ndone];
	       bw[ndone]=aux;
	       memcpy(scratch,IW(j),dim*sizeof(double));
	       memcpy(IW(j),IW(ndone),dim*sizeof(double));
	       memcpy(IW(ndone),scratch,dim*sizeof(double));
	      }
	    ndone++;
	   }
	 else		/* subinterval did not reach precision : subdivision */
	   {
	    if(last==0)
	      {
	       if(++i==nsubdiv) last=1;
	       ba=bw[j]-aw[j];
	       bw[nw+1]=bw[j];
	       aw[nw]=bw[j]=aw[j]+ba/3;
	       aw[nw+1]=bw[nw]=aw[j]+2*ba/3;
	       precw[nw]=precw[nw+1]=precw[j];
	       memset(IW(j),zero,dim*sizeof(double));
	       nw+=2;
	      }
	   }
	}

     /* Integration over the remaining subintervals */

     OKsub=1;
     for(j=ndone;j<nw;j++)
	{
	 PREC=precw[j];
	 ret=quad(dim,aw[j],bw[j],function,&PREC,nquad,IW(j),scratch);
	 switch(ret)
	   {
	    case 0  :	/* relative precision achieved */
		      donew[j]=1;
		      precw[j]=PREC;
		      break;

	    case -1 : 	/* relative precision not achieved */

		     /* Determine the relative importance of this subinterval */

		     for(error=k=0;k<dim;k++)
			{
			 aux=fabs(I[k]+Idone[k]);
			 aux=(aux>1E-100 ? fabs(Iw(j,k))/aux : fabs(Iw(j,k)) );
			 if(aux>error) error=aux;
			}
		      if(error<precw[j])
			{
			 donew[j]=1;
			 break;
			 /* precw[j] remains unaltered */
			}

		      donew[j]=0;
		      OKsub=0;
		      if(last) precw[j]=PREC;
		      break;

	    case -2 : 	/* parameter value error */
	    case -3 : 	/* function() returned error code */

		      return(ret);
	   }
	}

     /* Whole interval integrated distribution */

     memcpy(Iold,I,dim*sizeof(double));
     memset(I,zero,dim*sizeof(double));
     for(j=0;j<nw;j++)
	for(k=0;k<dim;k++) I[k]+=Iw(j,k);

     /* Difference between consecutive integral approximations for all
	intervals */

     for(error=k=0;k<dim;k++)
	{
	 aux=fabs(I[k]+Idone[k]);
	 aux=(aux>1E-100 ? fabs(I[k]-Iold[k])/aux : fabs(I[k]-Iold[k]) );
	 if(aux>error) error=aux;
	}

     /* Exit : overall precision achieved, subintervals  well integrated or
	subdivisions limit has been reached */
    }
 while(error>(*prec) && !OKsub && !last);

 if(OKsub || error<=(*prec)) ret=0;
 else ret=(-1);

/*
   }
 while(!OKsub && !last);
 if(!OKsub) ret=(-1);
 else ret=0;
*/
 if(OKsub)
   for(error=j=0;j<dim;j++)
      {
       for(sum=k=0;k<nw;k++) if(precw[k]>sum) sum=precw[k]; /* largest error */
       if(sum>error) error=sum;
      }

 /* Precision calculation for the whole interval */

 (*prec)=error;
 return(ret);
}

/* Interface for FORTRAN USERS */

int AUTOQUAD (int *pdim, int (*function)(), int *pnint, double *a,
	      double *b, double *prec, double *iint, double *Ig,
	      double *precIg, double *Idone, int *done, int *pnsubdiv,
	      int *pnquad)
{
 return(automatic_quadrature((*pdim),function,(*pnint),a,b,prec,iint,Ig,precIg,
			     Idone,done,(*pnsubdiv),(*pnquad)));
}
