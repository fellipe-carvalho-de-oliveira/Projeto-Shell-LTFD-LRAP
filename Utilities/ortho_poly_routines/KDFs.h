/* 
 * File:   KDFs.h
 * Author: Paulo Lage
 *
 * Created on 15 de abril de 2022, 12:33
 */

#ifndef KDFS_H
#define KDFS_H

#ifdef __cplusplus
extern "C" {
#endif

int gammaMoments(int nMom, double *mom, double xi, double sigma);

int gammaKDFseriesMoments(int nKDF, double *w, double *xi, double *sigma, int sigMean, int nMom, double *mom);

int logNormalMoments(int nMom, double *mom, double xi, double sigma);

int logNormalKDFseriesMoments(int nKDF, double *w, double *xi, double *sigma, int sigMean, int nMom, double *mom);

int gamma_KDF_series(int nKDF, double *w, double *xi, double *sigma, int sigMean, int Np, double *x, double *f);

int lognormal_KDF_series(int nKDF, double *w, double *xi, double *sigma, int sigMean, int Np, double *x, double *f);


#ifdef __cplusplus
}
#endif

#endif /* KDFS_H */

