/*
 * File with several utility routines and those necessary to compute the
 * Gauss-Christoffel quadrature using the zeta-Chebyshev method.
 * 
 * Log:
 * 
 *      2022/06/11: Creation using previously developed routines. Paulo Lage
 */

#include <stdio.h> 
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "Gauss-Christoffel.h"
#include "golub_welsch.h"

/*  Allocation routine for moment set
 */
int allocate_moment_set(int nMom, moment_set *m)
{
    m->mom = (double *)calloc(nMom, sizeof(double));  
    m->zeta = (double *)calloc(nMom, sizeof(double));  
    m->alpha = (double *)calloc(nMom/2+1, sizeof(double));  
    m->beta = (double *)calloc(nMom/2+1, sizeof(double));  
    
    if(m->mom==NULL || m->zeta==NULL || m->alpha==NULL || m->beta==NULL) return(-1);
    
    return(0);
}
/*  Free routine for moment set
*/
void free_moment_set(moment_set *m)
{
    free(m->mom);
    free(m->zeta);
    free(m->alpha);
    free(m->beta);
}
/*  Reallocation routine for moment set
*/
int reallocate_moment_set(int nMom, moment_set *m)
{
    m->mom = (double *)realloc(m->mom, nMom);  
    m->zeta = (double *)realloc(m->zeta, nMom);  
    m->alpha = (double *)realloc(m->alpha, nMom/2+1);  
    m->beta = (double *)realloc(m->beta, nMom/2+1);  
    
    if(m->mom==NULL || m->zeta==NULL || m->alpha==NULL || m->beta==NULL) return(-1);
    
    return(0);
}

// This does not include allocation
void moment_set_copy(int nMom, moment_set *m_d, moment_set *m_s)
{
    m_d->Nrealizable=m_s->Nrealizable;
    memcpy(m_d->mom,m_s->mom,nMom*sizeof(double));
    memcpy(m_d->zeta,m_s->zeta,nMom*sizeof(double));
    memcpy(m_d->alpha,m_s->alpha,(nMom/2+1)*sizeof(double));
    memcpy(m_d->beta,m_s->beta,(nMom/2+1)*sizeof(double));  
}

void print_moment_set(FILE *arq, int nMom, moment_set *ms)
{
    if(arq==NULL || ms==NULL)
    {
        printf("Parameter error in print_moment_set()\n");
        return;
    }
    fprintf(arq,"***************************************\n");
    fprintf(arq,"** Moment Set: %d realizable moments **\n",ms->Nrealizable);
    fprintf(arq," index       moment         zeta\n");
    for(int i=0; i<nMom; i++) fprintf(arq," %5d %12.6f %12.4e\n",i,ms->mom[i],ms->zeta[i]);    
    fprintf(arq," index         beta        alpha\n");
    for(int i=0; i<nMom/2; i++) fprintf(arq," %5d %12.4e %12.4e\n",i,ms->beta[i],ms->alpha[i]);    
    fprintf(arq,"***************************************\n");
}



/*  Implement the zeta-Chebyshev algorithm that determines moment vetor realizability and
 *  compute the corresponding recursion coefficients.
 *  
 *  Parameters:
 *      nMom    : size of array m
 *      ms       : moment set by reference with
 *                  mom     : array of moments moms->mom[0..nMom-1]
 *                  zeta    : array of zeta values ms->zeta[0..nMom-1]
 *                  alpha   : array with the three-term recurrence relation [0..nMom/2] (nMom even or odd)
 *                  beta    : array with the three-term recurrence relation [0..nMom/2] (nMom even or odd)
 *                  Nrealizable : number of realizable moments
 *  Auxiliary:
 *      eps     : machine epsilon
 *      scratch : array for scratch space with nMom*nMom size
 * 
 *  Return value:
 *      >=0     : number of realizable moments
 *      -1      : nMom <=1
 *      -2      : ms->mom[0] <= 0.0 || ms->mom[1] <= 0.0
 *      -3      : ms->mom[0] < sqrt(eps)
 * 
 *  Log:
 *      jan/22      : Created by Ana Carolina Cosati
 *      2022/4/15   : Revised and rewritten. Paulo Lage 
*/

#define SIG(i,j)    (*(scratch+(i)*nMom+(j)))

int zetaChebyshev(int nMom, moment_set *ms, double eps, double *scratch)
{
    int nN, nMom2;
		
    nN = nMom - 1;      // largest moment order: ms->mom[0, ..., nN]
    nMom2 = nMom/2;    
    // 2*nMom2 = nMom if nMom is EVEN   => ms->mom[0, ..., 2*nMom2-1], nN=2*nMom2-1
    // 2*nMom2+1 = nMom if nMom is ODD  => ms->mom[0, ..., 2*nMom2],   nN=2*nMom2
    
    // protecting users from themselves
    if (nMom <= 1) return(-1);
    if (ms->mom[0] <= 0.0 || ms->mom[1] <= 0.0) return(-2);
    if (ms->mom[0] < sqrt(eps)) return(-3);
    eps*=100;        // increasing 100 times to test variables near zero 
    ms->Nrealizable = 0;
    

    // If the support of the KDF is R, the corresponding betas in the beta vector need to be all positive 
    // for full realizability (Ref. Nguyen 2017)
    // For the R+ support, full realizability corresponds to the positiveness of the zetas
    // If any of the zetas is zero, the corresponding moment set is degenerate, that is, 
    // the resulting NDF matches a weighted sum of Dirac delta type functions. 
    // The NDF, thus, lies in the threshold (boundary) of the moment space.
    // Negative zeta values implies in the non-realizability of the moment set. in such cases, 
    // the biggest subset of realizable moments is used to proceed with the moment inversion through QMOM (even) or 
    // EQMOM routines (odd number of moments).
    // Note: the notation used to write this code is the same as in Nguyen et al., 2016.

    // Nmon>=2 - inicialization of ms->zeta[0,1], a[0] and b[0]
    ms->zeta[0]=ms->beta[0]=ms->mom[0];
    ms->zeta[1]=ms->alpha[0]=ms->mom[1]/ms->mom[0];

    // Allocation: SIG[0..nN][0..nN] = nMom x nMom
    //             ms->zeta[0..nN] => nMom 
    //             a[0..nD] => nD+1, nD=nN/2 => nN/2+1 = (nMom-1)/2+1 = (nMom+1)/2
    //             b[0..nD+1] => nD+2 only if nMom is EVEN, when nN/2=nD+1 => nN/2+1 = (nMom-1)/2+1 = (nMom+1)/2
    
    // First and second lines of recursion matrix
    for(int k=0; k <= nN; k++) SIG(0,k) = ms->mom[k];
    for(int k=1; k < nN; k++) SIG(1,k) = SIG(0,k+1) - ms->alpha[0]*SIG(0,k);
    
    for(int k=1; k<nMom2; k++) //runs nMom2-1 times => a[k] and b[k], k=1..nMom2-1  
    {
        // SIG(k-1,k-1)!=0, FOR k>1 WAS TESTED IN PREVIOUS ITERATION AND SIG(0,0) = ms->mom[0] 
        // that was tested at the begining of the routine
        // The same for ms->zeta[2*k-1]
        
        ms->beta[k] = SIG(k,k)/SIG(k-1,k-1);  
        ms->zeta[2*k] = ms->beta[k]/ms->zeta[2*k-1];
        if(ms->zeta[2*k]<0. || fabs(ms->zeta[2*k])<eps)  
        {
            ms->Nrealizable = 2*k;
            break;
        }
        if(fabs(SIG(k,k))<eps)
        {
            ms->Nrealizable = 2*k+1;
            break;
        }
        ms->alpha[k] = SIG(k,k+1)/SIG(k,k) - SIG(k-1,k)/SIG(k-1,k-1);
        ms->zeta[2*k+1] = ms->alpha[k] - ms->zeta[2*k];
        
        if(ms->zeta[2*k+1]<0. || fabs(ms->zeta[2*k+1])<eps)
        {
            ms->Nrealizable = 2*k+1;
            break;
        }
        
        // next line of the recursion matrix
        for (int l=k+1; l<nN-k ; l++) 
        {
            SIG(k+1,l) = SIG(k,l+1) - ms->alpha[k]*SIG(k,l) - ms->beta[k]*SIG(k-1,l);
        }
        
    } // => ifloop ends with alpha[k],beta[k]
    // if looped ended with ms->Nrealizable != 0 no additional test is necessary
    // if ms->Nrealizable == 0, then loop ended with the first nMom2 alpha[k] and beta[k] computed (0..nMom2-1)
    //      =>  if nMom is EVEN then 2*nMom2 = nMom  and ms->Nrealizable = nMom must be set
    //      =>  if nMom is ODD then 2*nMom2 = nMom-1 and b[nMom2] and ms->zeta[nN] must be calculated and tested
    if(ms->Nrealizable == 0)
    {
        if(nMom%2 != 0) //nMom is ODD, nN=2*Nmom2 
        {
            ms->beta[nMom2] = SIG(nMom2,nMom2)/SIG(nMom2-1,nMom2-1);  
            ms->zeta[nN] = ms->beta[nMom2]/ms->zeta[nN-1];
            if(ms->zeta[nN]<0. || fabs(ms->zeta[nN])<eps)
            {
                ms->Nrealizable = nN;   // == nMom-1
            }
            else 
            {
                ms->Nrealizable = nMom;
            }
        }
        else // Nmom is EVEN    
        {
            ms->Nrealizable = nMom; // ==Nmom for Nmom ODD
        }
    }
    return ms->Nrealizable;
}
   


/* Gauss-Christoffel quadrature using zeta-Chebyshev and Golub–Welsch.
 * 
 *  Parameters:
 * 
 * 
 *  Return value:
 * 
 *       0      : normal termination
 *      >0      : one-based index of the eigenvalue where the solve failed
 *      <0      : parameter value error
 * 
 *  Log:
 *      2022/04/15  : Creation. Paulo Lage 
 */

int GaussChristoffel(int nMom, moment_set *m, double *w, double *xi, double eps, double *scratch)
{
    // Keep the moment realizability check and invert its realizable prefix.
    const int ret = zetaChebyshev(nMom, m, eps, scratch);
    if (ret < 0) return ret;

    // Use the historical eigensolver tolerance and forward its status.
    return golub_welsch(m->Nrealizable / 2, m->alpha, m->beta, 10.0 * eps, xi, w, scratch);
}


// 	Routine for evaluating values of orthogonal polynomials from recurrence coefficients
//
// 	N               : no. of recursion coefficients
// 	alpha, beta	: recursion coefficients for polinomials, dimension N: alpha(i), beta(i), i=0,..N-1
// 	x 		: point of evaluation
// 	p	        : value of polinomials, dimension N+1, P_k(x), k=0,..,N

void orthoPolEval(int N, double *alpha, double *beta, double x, double *p)
{
    int i;

//  Evaluating polynomials
    p[0]=1.;
    if(N>1)
    {
	  p[1] = x-alpha[0];
	  for(i=1;i<N;i++) p[i+1] = (x-alpha[i])*p[i]-beta[i]*p[i-1];
    }
}

// Non-recursive factorial function 
int fac(int n)
{
  int result = 1;
  for (int i=n; i>1; i--)
  {
    result*=i;
  }
  return result;
}

void orthoFunction(int N, double *alpha, double *beta, double x, double *phi)
{
    int i;
    double aux=exp(-0.5*x);

//  Evaluating polynomials
    phi[0]=1.;
    if(N>1)
    {
	  phi[1] = x-alpha[0];
	  for(i=1;i<N;i++) phi[i+1] = (x-alpha[i])*phi[i]-beta[i]*phi[i-1];
    }
    for(i=0;i<N;i++) phi[i]*=aux;
}
