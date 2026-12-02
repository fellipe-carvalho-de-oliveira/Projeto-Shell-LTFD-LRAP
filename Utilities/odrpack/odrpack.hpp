#pragma once 

#include "../../databases/pcsaft/reading.hpp"
#include "odrpack_user_jacobian.hpp"

// Match the default Fortran LOGICAL storage used by the ODRPACK callback interface.
typedef void (*model_func)(double *RES, double *BETA, double *XPLUSD, int *idx, int *test_model);
typedef void (*model_with_jacobian_func)(
  double *F, double *FJACB, double *FJACD, double *BETA, double *XPLUSD,
  int *idx, int *IDEVAL, int *ISTOP, int *N, int *M, int *NP, int *NQ,
  int *LDN, int *LDM, int *LDNP);
typedef void (*ord_func)(model_with_jacobian_func model,int *idx,int *LDY,
    int *LDX,int *LDWE,int *LD2WE,int *LDWD,int *LD2WD,int *LWORK,int *LIWORK,int *N,
    int *M,int *NP,int *NQ, int *LDIFX, int *LDSCLD, int *LDSTPD,
    double *BETA,double (*X)[],double (*Y)[]);


struct ODRPACK_PARAMETERS
{
  int N;
  int M;
  int NP;
  int NQ;
  Vec<double> BETA;
  Vec<Vec<double>> X;
  Vec<Vec<double>> Y;
  Vec<int> idx;
  int MAXM;
  int MAXN;
  int MAXNP;
  int MAXNQ;
  int LDWE;
  int LD2WE;
  int LDWD;
  int LD2WD;
  int LDY;
  int LDX;
  int LDIFX;
  int LDSTPD;
  int LDSCLD;
  int LWORK;
  int LIWORK;  
};

//  Interfaces to C,FORTRAN77 routines.
//  The names now have underscores appended, and
//  scalar parameters are passed by reference.
//  The EXTERN statement used here stops C++ from "name mangling", which
//  would have destroyed the correspondence between the symbolic names
//  of the subroutines as recorded in the C++ and FORTRAN77 compiled codes.
extern "C" 
{  
  // odr : FITTING FUNCTION IN DOUBLE PRECISION
  //   ARGUMENTS: 
  //     ==> N        NUMBER OF OBSERVATIONS 
  //     ==> M        COLUMNS OF DATA IN THE EXPLANATORY VARIABLE
  //     ==> NP       NUMBER OF PARAMETERS
  //     ==> NQ       NUMBER OF RESPONSES PER OBSERVATION  
  //     ==> MAXN     MAXIMUM NUMBER OF OBSERVATIONS 
  //     ==> MAXM     MAXIMUM NUMBER OF COLUMNS IN EXPLANATORY VARIABLE
  //     ==> MAXNP    MAXIMUM NUMBER OF FUNCTION PARAMETERS
  //     ==> MAXNQ    MAXIMUM NUMBER OF RESPONSES PER OBSERVATION  
  //     ==> BETA     VECTOR OF PARAMETERS
  //     ==> Y        RESPONSE VARIABLE
  //     ==> X        EXPLANATORY VARIABLE  
  //     ==> LDY      LEADING DIMENSION OF ARRAY Y
  //     ==> LDX      LEADING DIMENSION OF ARRAY X
  //     ==> LDWE     LEADING DIMENSION OF ARRAY WE
  //     ==> LD2WE    SECOND DIMENSION OF ARRAY WE
  //     ==> LDWD     LEADING DIMENSION OF ARRAY WD
  //     ==> LD2WD    SECOND DIMENSION OF ARRAY WD
  //     ==> LDIFX    LEADING DIMENSION OF ARRAY IFIXX
  //     ==> LDSTPD   LEADING DIMENSION OF ARRAY STPD
  //     ==> LWORK    DIMENSION OF VECTOR WORK
  //     ==> LIWORK   DIMENSION OF VECTOR IWORK

  void odr_(model_with_jacobian_func model,int *idx,int *LDY,
    int *LDX,int *LDWE,int *LD2WE,int *LDWD,int *LD2WD,int *LWORK,int *LIWORK,int *N,
    int *M,int *NP,int *NQ, int *LDIFX, int *LDSCLD, int *LDSTPD,
    double *BETA,double (*X)[],double (*Y)[]);    

  void d_drive_1_(model_with_jacobian_func model,int *idx,int *LDY,
    int *LDX,int *LDWE,int *LD2WE,int *LDWD,int *LD2WD,int *LWORK,int *LIWORK,int *N,
    int *M,int *NP,int *NQ, int *LDIFX, int *LDSCLD, int *LDSTPD,
    double *BETA,double (*X)[],double (*Y)[]);    

  void d_drive_2_(model_with_jacobian_func model,int *idx,int *LDY,
    int *LDX,int *LDWE,int *LD2WE,int *LDWD,int *LD2WD,int *LWORK,int *LIWORK,int *N,
    int *M,int *NP,int *NQ, int *LDIFX, int *LDSCLD, int *LDSTPD,
    double *BETA,double (*X)[],double (*Y)[]);  

  void d_drive_3_(model_with_jacobian_func model,int *idx,int *LDY,
    int *LDX,int *LDWE,int *LD2WE,int *LDWD,int *LD2WD,int *LWORK,int *LIWORK,int *N,
    int *M,int *NP,int *NQ, int *LDIFX, int *LDSCLD, int *LDSTPD,
    double *BETA,double (*X)[],double (*Y)[]);          
}

// Set odrFunction parameters and calls the corresponding odr_() 
auto odrpackFit(ord_func odrFunction, ODRPACK_PARAMETERS &odrParam, model_func model) -> bool;
auto odrpackFitWithJacobian(ord_func odrFunction, ODRPACK_PARAMETERS &odrParam,
  model_with_jacobian_func model) -> bool;

// Reads data file to be fitted using ODRPACK
// all std::vector<> parameters must be unallocated, they will be allocated within the function
// 
// Parameters:
//  file (in) :: file to be read
//  N (inout) : Number of observations (nº of points)
//  M (inout) : Number of independent variables 
//  NP (inout) : Number of parameters 
//  NQ (inout) : Number of dependent variables 
//  beta (inout) :: Vector of initial guesses for parameters
//  X (inout) : Matrix of independent variables
//  Y (inout) : Matrix of dependent variables
auto readDataOdrpackFit(std::ifstream &file, int &N, int &M, int &NP, int &NQ, 
  Vec<double> &BETA, Vec<Vec<double>> &X, Vec<Vec<double>> &Y, Vec<int> &idx) -> void;
