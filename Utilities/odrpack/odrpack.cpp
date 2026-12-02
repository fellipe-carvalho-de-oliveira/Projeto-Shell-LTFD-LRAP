#include "odrpack.hpp"

#include <cstdlib>
#include <cstdio>

namespace
{
model_func g_legacy_model_callback = nullptr;

auto applyEffectiveOdrJobFromMode() -> bool
{
  String mode_error;
  const auto mode = parseODRJacobianModeFromEnv(mode_error);
  if (!mode_error.empty())
  {
    std::cout << "Fatal error: " << mode_error << '\n';
    return false;
  }

  auto base_job = 0;
  const auto *job_env = std::getenv("PAPER_ODR_JOB");
  if (job_env != nullptr)
  {
    try
    {
      base_job = std::stoi(String(job_env));
    }
    catch (...)
    {
      std::cout << "Fatal error: invalid PAPER_ODR_JOB='" << job_env
                << "' (expected integer like 00000)\n";
      return false;
    }
  }

  const auto effective_job = applyJacobianModeToJob(base_job, mode);
  char job_buffer[16];
  std::snprintf(job_buffer, sizeof(job_buffer), "%05d", effective_job);
  (void)setenv("PAPER_ODR_JOB", job_buffer, 1);
  return true;
}
} // namespace

extern "C" void odrpack_legacy_model_with_jacobian_adapter(double *F,
  double *FJACB, double *FJACD, double *BETA, double *XPLUSD, int *idx,
  int *IDEVAL, int *ISTOP, int *N, int *M, int *NP, int *NQ, int *LDN,
  int *LDM, int *LDNP)
{
  (void)NP;
  (void)LDM;
  if ((ISTOP == nullptr) || (IDEVAL == nullptr) || (N == nullptr) ||
      (M == nullptr) || (NQ == nullptr) || (LDN == nullptr) || (LDNP == nullptr) ||
      (idx == nullptr) || (BETA == nullptr) || (XPLUSD == nullptr) || (F == nullptr))
    return;

  *ISTOP = 0;

  const auto ideval = *IDEVAL;
  const auto need_f = (ideval % 10) >= 1;
  const auto need_fjacb = ((ideval / 10) % 10) >= 1;
  const auto need_fjacd = ((ideval / 100) % 10) >= 1;

  if (need_fjacb && (FJACB != nullptr))
  {
    const auto total_jacb = static_cast<std::size_t>(*LDN) *
      static_cast<std::size_t>(*LDNP) * static_cast<std::size_t>(*NQ);
    for (std::size_t k = 0; k < total_jacb; ++k)
      FJACB[k] = 0.;
  }
  if (need_fjacd && (FJACD != nullptr))
  {
    const auto total_jacd = static_cast<std::size_t>(*LDN) *
      static_cast<std::size_t>(*M) * static_cast<std::size_t>(*NQ);
    for (std::size_t k = 0; k < total_jacd; ++k)
      FJACD[k] = 0.;
  }

  if (need_fjacb || need_fjacd)
  {
    *ISTOP = 1;
    return;
  }

  if (!need_f)
    return;

  if (g_legacy_model_callback == nullptr)
  {
    *ISTOP = 1;
    return;
  }

  Vec<double> xplusd_aux(static_cast<std::size_t>(*M), 0.);
  Vec<double> model_res(static_cast<std::size_t>(*NQ), 0.);
  for (auto i = 0; i < *N; ++i)
  {
    for (auto j = 0; j < *M; ++j)
      xplusd_aux[static_cast<std::size_t>(j)] =
        XPLUSD[static_cast<std::size_t>(i) + static_cast<std::size_t>(j) *
          static_cast<std::size_t>(*LDN)];

    auto test_model = 0;
    auto model_idx = idx[i];
    g_legacy_model_callback(model_res.data(), BETA, xplusd_aux.data(),
      &model_idx, &test_model);
    if (test_model != 0)
    {
      *ISTOP = 1;
      return;
    }
    for (auto l = 0; l < *NQ; ++l)
    {
      if (model_res[static_cast<std::size_t>(l)] < 0.)
      {
        *ISTOP = 1;
        return;
      }
      F[static_cast<std::size_t>(i) + static_cast<std::size_t>(l) *
        static_cast<std::size_t>(*LDN)] = model_res[static_cast<std::size_t>(l)];
    }
  }
}

auto readDataOdrpackFit(std::ifstream &file, int &N, int &M, int &NP, int &NQ, 
  Vec<double> &beta, Vec<Vec<double>> &X, Vec<Vec<double>> &Y, Vec<int> &idx) -> void
{
  int nModels;
  file.ignore(500,'\n'); 
  file >> nModels; // nº of models
  
  file.ignore(500,'\n'); file.ignore(500,'\n'); file.ignore(500,'\n');   
  file >> NP;  // nº of parameters
  
  file.ignore(500,'\n'); file.ignore(500,'\n'); file.ignore(500,'\n');   
  beta.resize(NP);
  String line;
  std::getline (file,line);  
  auto parameters = split_string(line); 
  for (auto i = 0; i < NP; i++) beta[i] = std::stod(parameters[i]);  

  file.ignore(500,'\n'); file.ignore(500,'\n');  
  std::getline (file,line);  
  auto auxStr = split_string(line); 
  Vec<int> numObser(nModels); 
  N = 0;
  for (auto i = 0; i < nModels; i++) 
  {
    numObser[i] = std::stoi(auxStr[i]);
    N += numObser[i];
  }
  
  file.ignore(500,'\n'); file.ignore(500,'\n');   
  std::getline (file,line);  
  auxStr = split_string(line); 
  Vec<int> numIndepVar(nModels); 
  for (auto i = 0; i < nModels; i++) numIndepVar[i] = std::stoi(auxStr[i]);
  M = *max_element(numIndepVar.begin(),numIndepVar.end());


  file.ignore(500,'\n'); file.ignore(500,'\n');   
  std::getline (file,line);  
  auxStr = split_string(line); 
  Vec<int> numDepVar(nModels); 
  for (auto i = 0; i < nModels; i++) numDepVar[i] = std::stoi(auxStr[i]);
  NQ = *max_element(numDepVar.begin(),numDepVar.end());
  
  X.resize(M,Vec<double>(N,1.));     
  Y.resize(NQ,Vec<double>(N,1.));     
  idx.resize(N);
 
  auto countN = 0;
  auto countModel = 0;
  for (auto k = 0; k < nModels; k++)
  {
    file.ignore(500,'\n'); file.ignore(500,'\n'); 
    for (auto i = 0; i < numObser[k]; i++)
    {
      std::getline (file,line);  
      auto auxData = split_string(line); 
      auto l = 0;  
      for (auto j = 0; j < numIndepVar[k]; j++) 
      {
        X[j][countN] = std::stod(auxData[l]);
        l++;
      }
      for (auto j = 0; j < numDepVar[k]; j++) 
      {
        Y[j][countN] = std::stod(auxData[l]);      
        l++;
      }        
      idx[countN] = countModel;
      countN++;
    }  
    countModel++;
  }

  //printMatrix(X,M,N);
  //std::cout << "\n\n";
  //printMatrix(Y,NQ,N);

}

auto odrpackFitWithJacobian(ord_func odrFunction, ODRPACK_PARAMETERS &odrParam,
  model_with_jacobian_func model) -> bool
{
  if (!applyEffectiveOdrJobFromMode())
    return false;

  auto& [N,M,NP,NQ,BETA,X,Y,idx,MAXM,MAXN,MAXNP,MAXNQ,LDWE,LD2WE,LDWD,LD2WD,LDY,
    LDX,LDIFX,LDSTPD,LDSCLD,LWORK,LIWORK] = odrParam;  
  LDY=MAXN,LDX=MAXN,LDIFX=MAXN,
  LDSTPD=1,LDSCLD=1,LWORK=18 + 11*MAXNP + MAXNP*MAXNP + MAXM + MAXM*MAXM + 4*MAXN*MAXNQ + 
    6*MAXN*MAXM + 2*MAXN*MAXNQ*MAXNP + 2*MAXN*MAXNQ*MAXM + MAXNQ*MAXNQ + 5*MAXNQ + 
    MAXNQ*(MAXNP+MAXM) + LDWE*LD2WE*MAXNQ, LIWORK=20+MAXNP+MAXNQ*(MAXNP+MAXM); 

  double auxBETA[MAXNP],auxX[MAXM][LDX],auxY[MAXNQ][LDY];
  int auxIdx[N];
  // Zeroing arrays
  for (auto i = 0; i < N; i++) auxIdx[i] = 0;
  for (auto i = 0; i < MAXNP; i++) auxBETA[i] = 0.;
  for (auto i = 0; i < LDX; i++) for (auto j = 0; j < MAXM; j++) auxX[j][i] = 0.;
  for (auto i = 0; i < LDY; i++) for (auto j = 0; j < MAXNQ; j++) auxY[j][i] = 0.;  
  // Getting values
  for (auto i = 0; i < N; i++) auxIdx[i] = idx[i];
  for (auto i = 0; i < NP; i++) auxBETA[i] = BETA[i];
  for (auto i = 0; i < N; i++) for (auto j = 0; j < M; j++) auxX[j][i] = X[j][i];
  for (auto i = 0; i < N; i++) for (auto j = 0; j < NQ; j++) auxY[j][i] = Y[j][i];
  
  // Keep ODRPACK terminal diagnostics opt-in so long paper runs stay operator-friendly.
  const auto *debug_env = std::getenv("PAPER_ODR_DEBUG");
  const auto print_debug = (debug_env != nullptr) && (String(debug_env) != "0");
  if (print_debug)
  {
    std::cout << "[ODRPACK DEBUG] N=" << N << " M=" << M << " NP=" << NP << " NQ=" << NQ << '\n';
    std::cout << "[ODRPACK DEBUG] MAXM=" << MAXM << " MAXN=" << MAXN
              << " MAXNP=" << MAXNP << " MAXNQ=" << MAXNQ << '\n';
    std::cout << "[ODRPACK DEBUG] LDY=" << LDY << " LDX=" << LDX
              << " LDWE=" << LDWE << " LD2WE=" << LD2WE << '\n';
    std::cout << "[ODRPACK DEBUG] LWORK=" << LWORK << " LIWORK=" << LIWORK << '\n';
    std::cout << "[ODRPACK DEBUG] BETA[0..NP-1]=";
    for (auto i = 0; i < NP && i < 10; i++) std::cout << " " << auxBETA[i];
    std::cout << '\n';
    std::cout << "[ODRPACK DEBUG] X(first obs)=";
    for (auto j = 0; j < M && j < 5; j++) std::cout << " " << auxX[j][0];
    std::cout << '\n';
    std::cout << "[ODRPACK DEBUG] Y(first obs)=";
    for (auto j = 0; j < NQ && j < 5; j++) std::cout << " " << auxY[j][0];
    std::cout << '\n';
    std::cout << "[ODRPACK DEBUG] idx[0..4]=";
    for (auto i = 0; i < N && i < 5; i++) std::cout << " " << auxIdx[i];
    std::cout << '\n';
    std::cout.flush();
  }
  
  // Pass only the runtime dimensions through the C/Fortran boundary to keep the short-call ABI simple.
  odrFunction(model, auxIdx, &LDY, &LDX, &LDWE, &LD2WE, &LDWD, &LD2WD,
    &LWORK, &LIWORK, &N, &M, &NP, &NQ, &LDIFX, &LDSCLD, &LDSTPD, auxBETA, auxX, auxY);
  
  // Print fitted values to the terminal only when the ODRPACK bridge debug mode is active.
  if (print_debug)
  {
    std::cout << "[ODRPACK DEBUG] odrFunction returned successfully\n";
    std::cout << "[ODRPACK DEBUG] BETA after=";
    for (auto i = 0; i < NP && i < 10; i++) std::cout << " " << auxBETA[i];
    std::cout << '\n';
  }

  // Updating beta  
  for (auto i = 0; i < NP; i++) BETA[i] = auxBETA[i];
  return true;
}

auto odrpackFit(ord_func odrFunction, ODRPACK_PARAMETERS &odrParam, model_func model) -> bool
{
  g_legacy_model_callback = model;
  return odrpackFitWithJacobian(odrFunction, odrParam,
    odrpack_legacy_model_with_jacobian_adapter);
}
