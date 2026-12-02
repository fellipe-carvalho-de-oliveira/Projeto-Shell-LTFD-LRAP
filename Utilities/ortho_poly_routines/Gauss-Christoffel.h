/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */

/* 
 * File:   Gauss-Christoffel.h
 * Author: paulo
 *
 * Created on 11 de junho de 2022, 10:27
 */

#ifndef GAUSS_CHRISTOFFEL_H
#define GAUSS_CHRISTOFFEL_H

#ifdef __cplusplus
extern "C" {
#endif

   typedef struct
    {
        int Nrealizable;    // number of realizable moments
        double *mom;        // moment array that is being solved for: mom[0..nMom-1]
        double *zeta;       // zeta[0..nMom-1] in zeta-Chebyshev algorithm 
        double *alpha;      // recursion coefficients with size nMom/2+1  (allows EQMoM quadrature)
        double *beta;       // recursion coefficients with size nMom/2+1  (allows EQMoM quadrature)
    } moment_set;    
    

    // Data allocation functions

    int allocate_moment_set(int nMom, moment_set *m);
    
    void free_moment_set(moment_set *m);
    
    int reallocate_moment_set(int nMom, moment_set *m);
    
      // Output functions
    
    void print_moment_set(FILE *arq, int nMom, moment_set *ms);
    
    // Routine for Gauss-Christoffel quadrature computation and polynomial usage
    
    int zetaChebyshev(int nMom, moment_set *ms, double eps, double *scratch);
    
    int GaussChristoffel(int nMom, moment_set *ms, double *w, double *xi, double eps, double *scratch);
    
    void orthoPolEval(int N, double *alpha, double *beta, double x, double *p);
    
    void orthoFunction(int N, double *alpha, double *beta, double x, double *p);
    
    int fac(int n);
    
// FORTRAN routines  prototypes
    
    void dcheb_ (int *Nrecur, double *a, double *b, double *modifiedMoments, double *alpha, double *beta, double *norms, int *error, double *s0, double *s1, double *s2);

    void dgauss_ (int *Npoints, double *alpha, double *beta, double *reltol, double *abscissas, double *weights, int *error, double *scratch);

    void drecur_ (int *Nrecur, int *ipoly, double *al, double *be, double *a, double *b, int *error);

    double d1mach_ (int *); 


#ifdef __cplusplus
}
#endif

#endif /* GAUSS_CHRISTOFFEL_H */

