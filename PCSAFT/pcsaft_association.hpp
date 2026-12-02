#pragma once 

#include "includes.hpp"
#include "definitions.hpp"
#include "math_algorithms.hpp"

#define SigmaAsFuncOfTemp
#define kijAsFuncOfTemp

// Variables for sigma as a function of T
static Vec<double> sigma0, sigmaNew, sigmaNewT, sigmaNewTT, sigma_ijT, sigma_ijTT;
static Vec<int> idxChangingSigma;
static int idx_aux, ncompChangingSigma0, ncompChangingSigma;

// Variables for kij as a function of T
static Vec<double> kijT,kijTT;

const static double a0[7] = { 0.9105631445, 0.6361281449, 2.6861347891, -26.547362491, 97.759208784, -159.59154087, 91.297774084 };
const static double a1[7] = { -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629, -65.255885330, 83.318680481, -33.746922930};
const static double a2[7] = { -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368};
const static double b0[7] = { 0.7240946941, 2.2382791861, -4.0025849485, -21.003576815, 26.855641363, 206.55133841, -355.60235612};
const static double b1[7] = { -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648, 192.67226447, -161.82646165, -165.20769346};
const static double b2[7] = { 0.0976883116, -0.2557574982, -9.1558561530, 20.642075974, -38.804430052, 93.626774077, -29.666905585};

static int s = 2; // two types of association sites, 1-> electron donor (pair of e- of oxygen, for example) and 2-> electron acceptor (partial positive H, for example)  

// Analysis Summing: ratio abs(max/min) of a vector
static Vec<Vec<double>> SummingVector5;
static Vec<Vec<double>> SummingVectork1,SummingVectork2;
static Vec<Vec<double>> SummingVectorm1,SummingVectorm2;

struct PcsaftTermsOutput
{
  double Z; // Compressibility factor
  double ZD; // Derivative of compressibility factor wrt rho (m³ / mol)
  double ZDD; // Second derivative of compressibility factor wrt rho (m⁶ / mol²)
  double ZDDD; // Third derivative of compressibility factor wrt rho (m⁹ / mol³)
  double ZT; // Derivative of compressibility factor wrt T (1/T)
  double ZTT; // Second derivative of compressibility factor  wrt T (1/T/T)
  Vec<double> Zx; // Derivative of compressibility factor wrt mol fraction
  double a; //Residual Helmholtz Free energy (dimensionless)
  double aD; // Derivative of residual Helmholtz Free energy wrt density (m³/mol)
  double aT; // Derivative of residual Helmholtz Free energy wrt T (1/T)
  double aTT; // Second derivative of residual Helmholtz Free energy wrt T (1/T/T)
  Vec<double> mu; // Chemical potencial (Dimensionless)
  Vec<double> muD; // Derivative of Chemical potencial wrt rho (m³ / mol)
  Vec<double> muT; // Derivative of Chemical potencial wrt T (1/T)

  auto setElementsZero() -> void
  {
    Z = 0.;
    ZD = 0.;
    ZDD = 0.;
    ZDDD = 0.;
    ZT = 0.;
    ZTT = 0.;
    a = 0.;
    aD = 0.;
    aT = 0.;
    aTT = 0.;    
    std::fill(Zx.begin(),Zx.end(),0.);  
    std::fill(mu.begin(),mu.end(),0.);  
    std::fill(muD.begin(),muD.end(),0.);  
    std::fill(muT.begin(),muT.end(),0.);  
  }

};

// Global auxiliary vectors and macros
static PcsaftTermsOutput hc,disp,assoc,ion;
static double num_den, num_denD, num_denDD, num_denDDD; // numerical density, part/angs³, and its derivatives wrt rho
static double zeta[4],zetaD[4],zetaDD[4],zetaDDD[4],zetaT[4],zetaTT[4];
static double summation, summationD, summationDD, summationDDD, 
  summationT, summationTT, summationTTT; // auxiliary variables
static double eta, etaD, etaDD, etaDDD, etaT, etaTT;// packing fraction, EQ. 13, and its derivatives
static double m_avg;
static Vec<double> logvarDxj;
static Vec<double> a_assocDxj;
static Vec<double> dghs_xm_xa;
static Vec<double> summationDxj;
static Vec<double> C1Dxk,C2Dxk;
static Vec<double> I1Dxj,I2Dxj,DI1Dxj,DI2Dxj;
static Vec<double> m2epsilonsigma3Dxk,m2epsilon2sigma3Dxk;
static Vec<double> auxDxj,aux2Dxj,aux3Dxj,aux21Dxj,aux22Dxj,aux31Dxj,aux32Dxj,ZhsDxj;
static Vec<double> etaDxj;
static Vec<double> d,dDT,dDTT; // Angs, Angs/K, Angs/K² 
static Vec<double> p_dj;
static Vec<double> ghs; // It is the radial pair distribution function for segments of components in the hard sphere system
static Vec<double> ghsD; // derivative of ghs wrt rho
static Vec<double> ghsDD; // second derivative of ghs wrt rho
static Vec<double> ghsDDD; // third derivative of ghs wrt rho
static Vec<double> ghsT; // derivative of ghs wrt T  
static Vec<double> ghsTT; // second derivative of ghs wrt T                                      
static Vec<double> Dghs; //rho*Dghs_Drho
static Vec<double> DghsD; // derivative of Dghs wrt rho
static Vec<double> DghsDD; // second derivative of Dghs wrt rho
static Vec<double> DghsDDD; // third derivative of Dghs wrt rho
static Vec<double> DghsT; // derivative of Dghs wrt T
static Vec<double> DghsTT; // second derivative of Dghs wrt T
static Vec<double> epsilon_ij;
static Vec<double> sigma_ij;
static Vec<double> col;  
static Vec<double> psi;  
static Vec<double> dXA;  // Auxiliary vector for calculating all XA derivatives
static Vec<double> Dghsii_Dx;
static Vec<double> D2ghsii_Dx_Drho;
static Vec<double> D2ghsii_Dx_DT;
static Vec<double> Dahs_Dx;
static Vec<double> D2ahs_Dx_Drho;
static Vec<double> D2ahs_Dx_DT;
static Vec<double> Dadisp_Dx;
static Vec<double> D2adisp_Dx_Drho;
static Vec<double> D2adisp_Dx_DT;
static Vec<double> Dahc_Dx;  
static Vec<double> D2ahc_Dx_Drho;  
static Vec<double> D2ahc_Dx_DT;  
static Vec<double> Dmu_Drho;
static Vec<double> Dmu_DT;  
static Vec<double> F;          
static Vec<double> dif;
static Vec<double> auxChi,kai,kaiPlus1,kappa_ionDxj,dielecConstDxj,q_ionic;  
static Vec<double> auxChiD,auxChiDD,auxChiDDD,auxChixj,auxChiT,auxChiTT;  
static Vec<double> Chi,ChiD,ChiDD,ChiDDD,Chixj,ChiT,ChiTT;
static Vec<double> Sigmai,SigmaiD,SigmaiDD,SigmaiDDD,SigmaiT,SigmaiTT,Sigmaixj;
static Vec<double> dfxj;
static Vec<int> indx; 
static Vec<int> S;
#define S(i,j) S[(j)+ncomp*(i)] 
static Vec<double> delta;
#define delta(i,j,k,l) delta[(l)+ncomp*((k)+s*((j)+ncomp*(i)))]
static Vec<double> deltaD;
#define deltaD(i,j,k,l) deltaD[(l)+ncomp*((k)+s*((j)+ncomp*(i)))]
static Vec<double> deltaDD;
#define deltaDD(i,j,k,l) deltaDD[(l)+ncomp*((k)+s*((j)+ncomp*(i)))]
static Vec<double> deltaDDD;
#define deltaDDD(i,j,k,l) deltaDDD[(l)+ncomp*((k)+s*((j)+ncomp*(i)))]
static Vec<double> deltaT;
#define deltaT(i,j,k,l) deltaT[(l)+ncomp*((k)+s*((j)+ncomp*(i)))]
static Vec<double> deltaTT;
#define deltaTT(i,j,k,l) deltaTT[(l)+ncomp*((k)+s*((j)+ncomp*(i)))]
static Vec<double> delta_xm;
#define delta_xm(i,j,k,l,m) delta_xm[(m)+ncomp*((l)+ncomp*((k)+s*((j)+ncomp*(i))))]
static Vec<double> delta_xm_xa;
#define delta_xm_xa(i,j,k,l,m,a) delta_xm_xa[(a)+ncomp*((m)+ncomp*((l)+ncomp*((k)+s*((j)+ncomp*(i)))))]
static Vec<double> delta_xm_rho;
#define delta_xm_rho(i,j,k,l,m) delta_xm_rho[(m)+ncomp*((l)+ncomp*((k)+s*((j)+ncomp*(i))))]
static Vec<double> delta_xm_rho_rho;
#define delta_xm_rho_rho(i,j,k,l,m) delta_xm_rho_rho[(m)+ncomp*((l)+ncomp*((k)+s*((j)+ncomp*(i))))]
static Vec<double> delta_xm_rho_rho_rho;
#define delta_xm_rho_rho_rho(i,j,k,l,m) delta_xm_rho_rho_rho[(m)+ncomp*((l)+ncomp*((k)+s*((j)+ncomp*(i))))]
static Vec<double> delta_xm_T;
#define delta_xm_T(i,j,k,l,m) delta_xm_T[(m)+ncomp*((l)+ncomp*((k)+s*((j)+ncomp*(i))))]
static Vec<double> delta_xm_T_T;
#define delta_xm_T_T(i,j,k,l,m) delta_xm_T_T[(m)+ncomp*((l)+ncomp*((k)+s*((j)+ncomp*(i))))]
static Vec<double> XA;
#define XA(i,j) XA[(j)+ncomp*(i)] 
static Vec<double> XA_old;
#define XA_old(i,j) XA_old[(j)+ncomp*(i)] 
static Vec<double> lambda;
#define lambda(i,j) lambda[(j)+order*(i)]
static Vec<double> inv_lambda;
#define inv_lambda(i,j) inv_lambda[(j)+order*(i)]
static Vec<double> psi2D;
#define psi2D(i,j) psi2D[(j)+ncomp*(i)]
static Vec<double> psi3D;
#define psi3D(i,j,k) psi3D[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> XAT;
#define XAT(i,j) XAT[(j)+ncomp*(i)]
static Vec<double> XATT;
#define XATT(i,j) XATT[(j)+ncomp*(i)]
static Vec<double> XAD;
#define XAD(i,j) XAD[(j)+ncomp*(i)]
static Vec<double> XADD;
#define XADD(i,j) XADD[(j)+ncomp*(i)]
static Vec<double> XADDD;
#define XADDD(i,j) XADDD[(j)+ncomp*(i)]
static Vec<double> XA_xm;
#define XA_xm(i,j,k) XA_xm[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> XA_xm_xa;
#define XA_xm_xa(i,j,k,l) XA_xm_xa[(l)+ncomp*((k)+ncomp*((j)+ncomp*(i)))]
static Vec<double> XA_xm_T;
#define XA_xm_T(i,j,k) XA_xm_T[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> XA_xm_T_T;
#define XA_xm_T_T(i,j,k) XA_xm_T_T[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> XA_xm_rho;
#define XA_xm_rho(i,j,k) XA_xm_rho[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> XA_xm_rho_rho;
#define XA_xm_rho_rho(i,j,k) XA_xm_rho_rho[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> XA_xm_rho_rho_rho;
#define XA_xm_rho_rho_rho(i,j,k) XA_xm_rho_rho_rho[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> Fprime;
#define Fprime(i,j) Fprime[(j)+order*(i)]
static Vec<double> DzetaiDxj; // derivative of zeta[i] wrt xj
#define DzetaiDxj(i,j) DzetaiDxj[(j)+ncomp*(i)]
static Vec<double> ghsDxk; // derivative of ghs[i,j] wrt xk
#define ghsDxk(i,j) ghsDxk[(j)+ncomp*(i)]
static Vec<double> ghsD2xkxm; // derivative of ghsDxk[i,j] wrt xm
#define ghsD2xkxm(i,j,k) ghsD2xkxm[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> DghsDxk; // derivative of Dghs[i,j] wrt xk
#define DghsDxk(i,j) DghsDxk[(j)+ncomp*(i)]
static Vec<double> aDxj; // derivative of a wrt xj
#define aDxj(i,j) aDxj[(j)+ncomp*(i)]
static Vec<double> bDxj; // derivative of b wrt xj
#define bDxj(i,j) bDxj[(j)+ncomp*(i)]
static Vec<double> aD2xjxm; // derivative of a wrt xj wrt xm
#define aD2xjxm(i,j,k) aD2xjxm[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> bD2xjxm; // derivative of b wrt xj wrt xm
#define bD2xjxm(i,j,k) bD2xjxm[(k)+ncomp*((j)+ncomp*(i))]
static Vec<double> m2epsilonsigma3D2xkxm; // derivative of m2epsilonsigma3D2xk wrt xm
#define m2epsilonsigma3D2xkxm(i,j) m2epsilonsigma3D2xkxm[(j)+ncomp*(i)]
static Vec<double> m2epsilon2sigma3D2xkxm; // derivative of m2epsilon2sigma3D2xk wrt xm
#define m2epsilon2sigma3D2xkxm(i,j) m2epsilon2sigma3D2xkxm[(j)+ncomp*(i)]
static Vec<double> I1D2xjxm; // derivative of I1Dxj wrt xm
#define I1D2xjxm(i,j) I1D2xjxm[(j)+ncomp*(i)]
static Vec<double> I2D2xjxm; // derivative of I2Dxj wrt xm
#define I2D2xjxm(i,j) I2D2xjxm[(j)+ncomp*(i)]
static Vec<double> DI1D2xjxm; // derivative of DI1Dxj wrt xm
#define DI1D2xjxm(i,j) DI1D2xjxm[(j)+ncomp*(i)]
static Vec<double> DI2D2xjxm; // derivative of DI2Dxj wrt xm
#define DI2D2xjxm(i,j) DI2D2xjxm[(j)+ncomp*(i)]
static Vec<double> C1D2xkxm; // derivative of C1Dxk wrt xm
#define C1D2xkxm(i,j) C1D2xkxm[(j)+ncomp*(i)]
static Vec<double> C2D2xkxm; // derivative of C2Dxk wrt xm
#define C2D2xkxm(i,j) C2D2xkxm[(j)+ncomp*(i)]
static Vec<double> mu_assocDxj; // derivative of C2Dxk wrt xm
#define mu_assocDxj(i,j) mu_assocDxj[(j)+ncomp*(i)]
static Vec<double> Dahs_D2xi_xj; // derivative of C2Dxk wrt xm
#define Dahs_D2xi_xj(i,j) Dahs_D2xi_xj[(j)+ncomp*(i)]
static Vec<double> Dahc_D2xi_xj; // derivative of C2Dxk wrt xm
#define Dahc_D2xi_xj(i,j) Dahc_D2xi_xj[(j)+ncomp*(i)]
static Vec<double> auxD2xjxk;
#define auxD2xjxk(i,j) auxD2xjxk[(j)+ncomp*(i)]
static Vec<double> aux2D2xjxk;
#define aux2D2xjxk(i,j) aux2D2xjxk[(j)+ncomp*(i)]
static Vec<double> aux21D2xjxk;
#define aux21D2xjxk(i,j) aux21D2xjxk[(j)+ncomp*(i)]
static Vec<double> aux22D2xjxk;
#define aux22D2xjxk(i,j) aux22D2xjxk[(j)+ncomp*(i)]
static Vec<double> aux3D2xjxk;
#define aux3D2xjxk(i,j) aux3D2xjxk[(j)+ncomp*(i)]
static Vec<double> aux31D2xjxk;
#define aux31D2xjxk(i,j) aux31D2xjxk[(j)+ncomp*(i)]
static Vec<double> aux32D2xjxk;
#define aux32D2xjxk(i,j) aux32D2xjxk[(j)+ncomp*(i)]
static Vec<double> Dadisp_D2xi_xj; // derivative of DadispDx wrt xm
#define Dadisp_D2xi_xj(i,j) Dadisp_D2xi_xj[(j)+ncomp*(i)]
static Vec<double> mu_hcDxj; // derivative of mu_hc[i] wrt xj
#define mu_hcDxj(i,j) mu_hcDxj[(j)+ncomp*(i)]
static Vec<double> mu_dispDxj; // derivative of mu_hc[i] wrt xj
#define mu_dispDxj(i,j) mu_dispDxj[(j)+ncomp*(i)]
static Vec<double> mu_ionDxj; // derivative of mu_ion[i] wrt xj
#define mu_ionDxj(i,j) mu_ionDxj[(j)+ncomp*(i)]

#define m(i) parameters.m[i]
#define sigma(i) parameters.sigma[i]
#define epsilon(i) parameters.epsilon[i]
#define k_ij(i) parameters.kij[i]
#define eassoc(i) parameters.eassoc[i]
#define kappa(i) parameters.kappa[i]
#define n_elec_donor_sites(i) parameters.n_donor_sites[i]
#define n_elec_accep_sites(i) parameters.n_accep_sites[i] 
#define charge(i) parameters.charge[i]

// Calculates all fluid properties (Struct properties) for a given T,rho and x (vector of mol fractions) 
// O parâmetro pcsaft_par_as_func_of_T é inicializado como ponteiro nulo
// se ele for passado pra função será usado
auto pcsaft_T_rho(pcsaftProp &Results, double T, double rho, 
  Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Calculates hard chain contributions to fluid properties 
auto hardChain(double T, double rho, 
  Vec<double> &x, param &parameters, int ncomp, const int &ncompChangeSigma = 0) -> void;

// Calculates dispersion contributions to fluid properties 
auto dispersion(double T, double rho, 
  Vec<double> &x, param &parameters, int ncomp, const int &ncompChangeSigma = 0,
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void; 

// Calculates association contributions to fluid properties 
auto association(double T, double rho, 
  Vec<double> &x, param &parameters, int ncomp, const int &ncompChangeSigma = 0) -> void;    

// Calculates ionic contributions to fluid properties 
auto ionic(double T, double rho, 
  Vec<double> &x, param &parameters, int ncomp, double P) -> void;   

// Allocates memory to auxiliary vectors
auto resizing_vectors(pcsaftProp &Results, int ncomp) -> void;

// Calculates XA (non-bonded site fractions by successive substitution)
auto calculate_XA_suc_subs(int ncomp, Vec<double> &x,double num_den) -> void;

// Calculates XA (non-bonded site fractions by newton's method
auto calculate_XA_newton(int ncomp, Vec<double> &x,double num_den,Vec<int> &indx) -> void;

// Tests the calculation of the main derivatives in the code (needs to be updated periodically)
auto test_derivatives(int i,int order,Vec<double> &P,Vec<double> &ZD, Vec<double> &ZDD, Vec<double> &ZDDD, 
  Vec<double> &ZT, Vec<double> &ZTT, Vec<double> &PD, Vec<double> &PDD, Vec<double> &PDDD, 
  Vec<double> &PT, Vec<double> &PTT,Vec<double> &AresT, Vec<double> &AresTT, 
  Vec<double> &X_AD,Vec<double> &X_ADD,Vec<double> &X_ADDD,Vec<double> &X_AT,Vec<double> &X_ATT,
  Vec<double> &DlnFugCoeffDrho, Vec<double> &DlnFugCoeffDT, double T,
  double rho, Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Calculates the covolume parameter b (m³/mol) for PCSAFT EOS   
auto b_PCSAFT(double &b, Vec<double> &z, param &parameters, int ncomp) -> void;

// Calculates the dielectric constant of water as a function of temperature (in K)
// Using the logarithmic correlation: -105.2*ln(T) + 677.480
template<typename T>
auto dieletric_constant_of_water_3(T Temp, T Press, T &dielecConst,
  T &dielecConst_dT, T &dielecConst_dTT) -> void
{
  (void)Press; // pressure-independent correlation

  dielecConst = -105.2*std::log(Temp) + 677.480;
  dielecConst_dT = -105.2/Temp;
  dielecConst_dTT = 105.2/(Temp*Temp);
};


// Calculates the dielectric constant of water as a function of temperature (in K)
// Reference: Floriano, W. B., & Nascimento, M. A. C. (2004). Dielectric constant and density of water as a function of pressure at constant temperature. Brazilian Journal of Physics, 34, 38-41.
template<typename T>
auto dieletric_constant_of_water_2(T Temp, T Press, T &dielecConst, 
  T &dielecConst_dT, T &dielecConst_dTT) -> void
{
  // Temp should be in K
  // derivatives obtained by using Wolfram 13.2, they were tested against numerical derivatives giving relative error of order e-12 and e-10 for first and second derivative respectively

  Press /= 100000.; // Pa to bar
  static double C,B,E1000,U1,U2,U3,U4,U5,U6,U7,U8,U9;
  U1 = 3.4279e2;
  U2 = -5.0866e-3;
  U3 = 9.4690e-7;
  U4 = -2.0525;
  U5 = 3.1159e3;
  U6 = -1.8289e2;
  U7 = -8.0325e3;
  U8 = 4.21452e6;
  U9 = 2.1417; 
  C = U4 + U5/(U6 + Temp);
  B = U7 + U8/Temp + U9/Temp;
  E1000 = U1*std::exp(U2*Temp + U3*Temp*Temp);
  dielecConst = E1000 + C*std::log((B + Press)/(B + 1000.));
  dielecConst_dT = exp(Temp*(U2 + Temp*U3))*U1*(U2 + 2.*Temp*U3) + ((-1000. + Press)*(Temp*U4 + U5 + U4*U6)*(U8 + U9))/
    ((Temp + U6)*(Press*Temp + Temp*U7 + U8 + U9)*(Temp*(1000. + U7) + U8 + U9)) - 
   (U5*log((Press*Temp + Temp*U7 + U8 + U9)/(Temp*(1000. + U7) + U8 + U9)))/((Temp + U6)*(Temp + U6));
  dielecConst_dTT = exp(Temp*(U2 + Temp*U3))*U1*((U2*U2) + 4.*Temp*U2*U3 + 2.*U3*(1. + 2.*(Temp*Temp)*U3)) - 
   (2.*(-1000. + Press)*U5*(U8 + U9))/(((Temp + U6)*(Temp + U6))*(Press*Temp + Temp*U7 + U8 + U9)*(Temp*(1000. + U7) + U8 + U9)) - 
   ((-1000. + Press)*(Temp*U4 + U5 + U4*U6)*(U8 + U9)*(Press*(2.*Temp*(1000. + U7) + U8 + U9) + 2.*(Temp*U7*(1000. + U7) + (500. + U7)*(U8 + U9))))/
   ((Temp + U6)*((Press*Temp + Temp*U7 + U8 + U9)*(Press*Temp + Temp*U7 + U8 + U9))*((Temp*(1000. + U7) + U8 + U9)*(Temp*(1000. + U7) + U8 + U9))) + 
   (2.*U5*log((Press*Temp + Temp*U7 + U8 + U9)/(Temp*(1000. + U7) + U8 + U9)))/((Temp + U6)*(Temp + U6)*(Temp + U6));
};

// Calculates the dielectric constant of water as a function of temperature (in K)
// This function was obtained by Fellipe C. de Oliveira using the below reference
// Reference: Floriano, W. B., & Nascimento, M. A. C. (2004). Dielectric constant and density of water as a function of pressure at constant temperature. Brazilian Journal of Physics, 34, 38-41.
template<typename T>
auto dieletric_constant_of_water_1(T Temp, T Press) -> T
{
  // According to Cameretti, L. F., Sadowski, G., & Mollerup, J. M. (2005). Modeling of aqueous electrolyte solutions with perturbed-chain statistical associated fluid theory. Industrial & engineering chemistry research, 44(9), 3355-3362.
  // The temperature-dependent dielectric constant of water was calculated by applying the correlation of Floriano and Nascimento49 and setting the pressure to 100 kPa

  // in Held, C., Cameretti, L. F., & Sadowski, G. (2008). Modeling aqueous electrolyte solutions: Part 1. Fully dissociated electrolytes. Fluid Phase Equilibria, 270(1-2), 87-96.
  // they don't mention the used value for the dieletric constant

  // in Held, C., Reschke, T., Mohammad, S., Luza, A., & Sadowski, G. (2014). ePC-SAFT revised. Chemical Engineering Research and Design, 92(12), 2884-2897.
  // they say they used the dieletric constant of Held at al.(2008)

  auto T2 = Temp*Temp;
  auto T3 = T2*Temp;
  auto a0 = 1.26421333333372E-05*T3 - 0.0128290272000037*T2 + 4.31950085226784*Temp - 468.387281049723;
  auto a1 = 0.000277585066666755*T3 - 0.299517289600084*T2 + 107.46641915416*Temp - 12430.9672718556;
  auto EPS_T_10 = 5.33333333333009E-07*T3 + 0.000203200000000318*T2 - 0.623726933333437*Temp + 232.561737600011;
  return EPS_T_10 + a0*std::log((a1+Press/1.e6)/(a1 + 10)); // Pressure in MPa
};


template<typename T>
auto calculateDieletricConstantBasedMolFraction(T pureWaterDielecConst,
  T pureWaterDielecConstT, T pureWaterDielecConstTT, T &dieCons,
  T &dieConsT, T &dieConsTT, Vec<T> &diecCons_xj, Vec<T> &x,
  param &parame, int ncomp) -> void
{
  dieCons = 0.;
  dieConsT = 0.;
  dieConsTT = 0.;
  for (auto i = 0; i < ncomp; i++) 
  {
    diecCons_xj[i] = 0.;

    if (parame.charge[i] != 0)
    {
      dieCons += x[i] * parame.dielec_const[i];
      diecCons_xj[i] = parame.dielec_const[i];
      continue;
    }

    // In the current electrolyte formulation, only water and ions
    // contribute to the dielectric constant of the medium. CO2 and the
    // other neutral non-solvent species do not contribute.
    if ((parame.eassoc[i] > 0.) && (parame.n_donor_sites[i] > 0) &&
        (parame.n_accep_sites[i] > 0))
    {
      dieCons += x[i] * pureWaterDielecConst;
      dieConsT += x[i] * pureWaterDielecConstT;
      dieConsTT += x[i] * pureWaterDielecConstTT;
      diecCons_xj[i] = pureWaterDielecConst;
    }
  }  
}
