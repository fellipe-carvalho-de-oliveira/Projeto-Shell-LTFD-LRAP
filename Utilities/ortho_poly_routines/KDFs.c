/*  File with all calculations regarding the KDFs and their moments
 * 
 * Log:
 *      2022/4/15   : Creation. Paulo Lage 
 */

#include <stdlib.h>
#include <math.h>

/* Computes recursively the moments of a normalized gamma distributions (gamma KDF)
 * 
 * f(x) = x^(lambda - 1) exp(- xi/sigma) / [Gamma(lambda) sigma^lambda]
 * 
 * where lambda = xi/sigma
 * 
 * moment(k) = Gamma[lambda+k]/Gamma[lambda] (xi/lambda)^k = prod_{i=0}^{k-1} (xi+i*sigma), k>0
 * 
 * or
 * 
 * moment(k+1) = moment(k) * (xi+k*sigma) 
 * 
 * Parameters:
 * 
 *  nMom    : number of moments
 *  mom     : array for storing the moments mom[0..nMom-1]
 *  xi      : localization point (abscissa of the gamma KDF)
 *  sigma   : bandwidth of the gamma distribtuion
 * 
 * Return value:
 * 
 *  0   : normal termination
 * -1   : nMom<=0
 * 
 * Log:
 *      2022/4/15   : Creation. Paulo Lage
 */
int gammaMoments(int nMom, double *mom, double xi, double sigma)
{
    if(nMom<=0) return(-1);
    
    mom[0]=1;
    for(int k=0; k<nMom-1; k++) mom[k+1]=mom[k]*(xi+k*sigma);
    
    return(0);
}

/* Calculates the moments of a series of gamma KDFs with different sigma values
 * using the recursive computation of each KDF moments 
 * 
 * Parameters:
 * 
 * nKDF     : number of KDFs 
 * w        : array with KDF weights
 * xi       : array with KDF abscissas
 * sigma    : scalar or array with KDF sigmas
 * sigMean  : defines if sigma is a scalar (sigMean==0) or an array (sigMean==1)
 * nMom     : number of moments to be calculated
 * mom      : array that returns the KDF series moments, mom[0..nMom-1]
 * 
 * Return value:
 * 
 *  0   : normal termination
 * -1   : nKDF<=0
 * -2   : nMom<=0
 * 
 * Log:
 *      2022/4/15   : Creation. Paulo Lage
 */

int gammaKDFseriesMoments(int nKDF, double *w, double *xi, double *sigma, int sigMean, int nMom, double *mom)
{
	double momK, momKp1, sigmaJ;
        
        if(nKDF<=0) return(-1);
        if(nMom<=0) return(-2);
        
        //Initialization of mom
        for(int i=0; i<nMom; i++) mom[i]=0;

	for(int j=0;j<nKDF;j++)  //for KDF j
        {
               mom[0]+=w[j];
               momK=1;
               sigmaJ = (sigMean==0 ? (*sigma) : sigma[j]);
               for(int k=0; k<nMom-1; k++) // recursive computation of each KDF moments 
               {
                   momKp1=momK*(xi[j]+k*sigmaJ);
                   mom[k+1]+=w[j]*momKp1;
                   momK=momKp1;
               }
        }
	return(0);
}

/* Calculates the moments of the normalized log-normal distribution (log-normal KDF)
 * 
 *      f(x) = 1/(sqrt(2*pi)*sigma)*exp[ -0.5*(ln(x/xi)/sigma)^2 ],   ln(xi) = mu
 * 
 * and
 * 
 *      moment k = xi^k*exp[0.5*(sigma*k)^2 ] = exp[k*mu + exp[0.5*(sigma*k)^2 ]
 * 
 * Parameters:
 * 
 *  nMom    : number of moments
 *  mom     : array for storing the moments mom[0..nMom-1]
 *  xi      : localization point (abscissa of the log-normal KDF, its mode)
 *  sigma   : bandwidth of the log-normal distribution
 * 
 * Return value:
 * 
 *  0   : normal termination
 * -1   : nMom<=0
 * 
 * Log:
 *      2022/4/15   : Creation. Paulo Lage* 
 */
int logNormalMoments(int nMom, double *mom, double xi, double sigma)
{
    double xik, aux;
    
    if(nMom<=0) return(-1);
    
    mom[0]=1;
    aux=0.5*sigma*sigma;
    xik=xi;
    for(int k=1; k<nMom; xik*=xi, k++) mom[k]=xik*exp(aux*k*k);
    
    return(0);
}

/* Calculates the moments of a series of log-normal KDFs with different sigma values
 * 
 * Parameters:
 * 
 * nKDF     : number of KDFs 
 * w        : array with KDF weights
 * xi       : array with KDF abscissas
 * sigma    : scalar or array with KDF sigmas
 * sigMean  : defines if sigma is a scalar (sigMean==0) or an array (sigMean==1)
 * nMom     : number of moments to be calculated
 * mom      : array that returns the KDF series moments, mom[0..nMom-1]
 * 
 * Return value:
 * 
 *  0   : normal termination
 * -1   : nKDF<=0
 * -2   : nMom<=0
 * 
 * Log:
 *      2022/4/15   : Creation. Paulo Lage
 */

int logNormalKDFseriesMoments(int nKDF, double *w, double *xi, double *sigma, int sigMean, int nMom, double *mom)
{
    double xik, aux;
    
    if(nKDF<=0) return(-1);
    if(nMom<=0) return(-2);
        
    //Initialization of mom
    for(int i=0; i<nMom; i++) mom[i]=0;

    for(int j=0;j<nKDF;j++)  //for KDF j
    {
        mom[0]+=w[j];
        aux=(sigMean==0 ? 0.5*(*sigma)*(*sigma) : 0.5*sigma[j]*sigma[j]);
        xik=xi[j];
        for(int k=1; k<nMom; xik*=xi[j], k++) 
        {
            mom[k]+=w[j]*xik*exp(aux*k*k);
        }
    }

    return(0);
}

/* Compute value of gamma KDF series at several points
 * 
 * Each gamma KDF is gine by:
 * 
 *  f_gamma = (x/sigma)^(lambda-1)*exp(-x/sigma);  lambda=xi/sigma
 *
 * Parameters:
 * 
 *      nKDF        : number of KFDs
 *      w           : array with KDF weights
 *      xi          : array with KDF localization point
 *      sigma       : array or value os KDF bandwidth
 *      sigMean     : defines if sigma is a scalar (sigMean==0) or an array (sigMean==1)
 *      Np          : size of x and f 
 *      x           : array with points to evaluate KDF series
 *      f           : array with KDF series' value at x
 * 
 * Return value:
 *  
 *      0           : normal termination
 *
 * Log:
 *      2022/4/28   : Creation. Paulo Lage
 */
int gamma_KDF_series(int nKDF, double *w, double *xi, double *sigma, int sigMean, int Np, double *x, double *f)
{
    long double lambda[nKDF], sig[nKDF], wm[nKDF], aux;
    
    // computing commom values
    for(int i=0;i<nKDF;i++)
    {
        sig[i]=(sigMean==1? sigma[i] : *sigma);
        lambda[i]=xi[i]/sig[i];
        wm[i]=w[i]/tgammal(lambda[i])/sig[i];
    }
    for(int j=0;j<Np;j++)
    {
        f[j]=0;
        for(int i=0;i<nKDF;i++)
        {
            aux=x[j]/sig[i];
            f[j]+=wm[i]*powl(aux,lambda[i]-1)*expl(-aux);
        }
        
    }
    
    return(0);
}

/* Compute value of log-normal KDF series at several points
 *
 * Parameters:
 * 
 *      nKDF        : number of KFDs
 *      w           : array with KDF weights
 *      xi          : array with KDF localization point
 *      sigma       : array or value os KDF bandwidth
 *      sigMean     : defines if sigma is a scalar (sigMean==0) or an array (sigMean==1)
 *      Np          : size of x and f 
 *      x           : array with points to evaluate KDF series
 *      f           : array with KDF series' value at x
 * 
 * Return value:
 *  
 *      0           : normal termination
 *
 * Log:
 *      2022/4/28   : Creation. Paulo Lage
 */
int lognormal_KDF_series(int nKDF, double *w, double *xi, double *sigma, int sigMean, int Np, double *x, double *f)
{
    double sig[nKDF], wm[nKDF], pi, sqpi, aux;
    
    // computing commom values
    pi=acos(-1.);
    sqpi=sqrt(2*pi);
    for(int i=0;i<nKDF;i++)
    {
        sig[i]=(sigMean==1? sigma[i] : *sigma);
        wm[i]=w[i]/sqpi/sig[i];
    }
    for(int j=0;j<Np;j++)
    {
        f[j]=0;
        for(int i=0;i<nKDF;i++)
        {
            aux=log(x[j]/xi[i])/sig[i];
            f[j]+=wm[i]*exp(-0.5*aux*aux)/x[j];
        }
        
    }
    
    return(0);
}