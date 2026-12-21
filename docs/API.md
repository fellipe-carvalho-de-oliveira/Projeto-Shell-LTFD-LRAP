# C++ API reference

## Contents

- [Architecture and conventions](#architecture-and-conventions)
- [Core types](#core-types)
- [EOS and association](#eos-and-association)
- [Density roots and pressure-based properties](#density-roots-and-pressure-based-properties)
- [Parameter derivatives](#parameter-derivatives)
- [Parameter gradients](#parameter-gradients)
- [Numerical utilities](#numerical-utilities)
- [Phase equilibrium](#phase-equilibrium)
- [Phase-equilibrium sensitivities](#phase-equilibrium-sensitivities)
- [Electrolyte equilibrium](#electrolyte-equilibrium)
- [Reaction databases and stoichiometry](#reaction-databases-and-stoichiometry)
- [Reactive phase equilibrium](#reactive-phase-equilibrium)
- [Gibbs minimization](#gibbs-minimization)
- [Standard properties](#standard-properties)
- [Parameter database I/O](#parameter-database-io)
- [Documentation gaps](#documentation-gaps)

## Architecture and conventions

The [CMake configuration](../CMakeLists.txt) builds the following static libraries. The core umbrella header is [PCSAFT/PCSAFT.hpp](../PCSAFT/PCSAFT.hpp).
Declarations are in the global namespace. The build does not define an installed public header set or an install/export interface. This reference treats the callable
scientific entry points in the source-tree headers as the user-facing API.

| Target | Role | Direct library dependencies |
| --- | --- | --- |
| `pcsaft` | EOS, density, sensitivities, database reader | `pcsaft_nlopt`, Threads |
| `equilibrium` | Phase and reaction equilibrium, Gibbs and standard properties | `pcsaft`, `direct`, `quadrature`, `odrpack` |
| `cce` | Constant-composition expansion | `equilibrium` |
| `saturation` | Saturation utilities | `pcsaft`, `direct`, `odrpack` |
| `statistical_analysis` | Statistical utilities | `pcsaft` |
| `odrpack` | Orthogonal distance regression bridge | `pcsaft` |
| `direct` | Global optimization | C math library on non-MSVC builds |
| `quadrature` | AUTOQUAD integration and Golub–Welsch Gaussian rules | C math library on non-MSVC builds |

Use C++20 and link the target corresponding to the calculation. The project requires C, C++ and Fortran compilers. NLopt is bundled by default.
`PCSAFT_USE_SYSTEM_NLOPT=ON` selects the installed library instead. Examples use relative includes and are built as CMake targets with testing enabled.

Call `golub_welsch(n, alpha, beta, tolerance, nodes, weights, scratch)` from C or C++ using
[golub_welsch.h](../Utilities/ortho_poly_routines/golub_welsch.h). Pass the monic recurrence coefficients,
with `beta[0]` equal to the measure's mass, and a finite, nonnegative relative deflation tolerance.
Each array has `n` elements and must be disjoint.
Success returns `0` and yields nodes in ascending order with corresponding weights. Invalid
size, pointers, diagonal coefficients, or tolerance return `-1`. Invalid mass or off-diagonal
coefficients return `-2`. Eigensolver failure returns the one-based index before sorting.
The `GaussChristoffel` entry point uses `eps` for moment realizability, passes `10 * eps` to the
eigensolver, and returns its status.

| Quantity | Convention |
| --- | --- |
| Temperature `T`, `Tr` | K |
| Pressure `P`, `Pr` | Pa (1 bar = 100000 Pa) |
| Molar density `rho` | mol/m³ |
| Composition `x`, `y`, `z` | Mole fractions, consistent component order, sum to one |
| Mole amounts `n` | mol |
| Salt molality | mol/kg of water |
| Segment diameter `sigma` | Å |
| Energy parameters `epsilon`, `eassoc` | Energy divided by Boltzmann constant, K |
| `lnK` in phase flash | Natural logarithm of vapor/liquid mole-fraction ratio |
| `lnK` in reactions | Natural logarithm of reaction equilibrium constant |
| `beta` | Vapor mole fraction of total feed |
| `lnphi` | Natural logarithm of dimensionless fugacity coefficient |

Sources for units are the comments and equations in [definitions.hpp](../PCSAFT/definitions.hpp), [thermo_properties.cpp](../PCSAFT/thermo_properties.cpp),
[pcsaft_association.cpp](../PCSAFT/pcsaft_association.cpp) and [equilibrium.hpp](../Utilities/equilibrium/equilibrium.hpp). The EOS computes pressure from density
and temperature, with an explicit particle-number-density conversion involving Å³. Pressure conversions in dielectric correlations are performed internally.

Unless stated otherwise, provide positive finite temperature and density or pressure, physically valid parameters, and vectors in the same component order. Use
positive mole fractions for logarithmic quantities. Zero fractions can produce nonfinite log fugacities. Matrices represented by a flat vector are indexed by row
then column (for example `j + i*ncomp`). Non-const reference arguments may be modified. Several routines use static scratch storage, so concurrent calls should not
be assumed safe. There is no common exception/status contract across all modules.

## Core types

Header: [PCSAFT/definitions.hpp](../PCSAFT/definitions.hpp).

`Vec<T>` is std::vector, `DVec` is `Vec<double>`, `DMat` is `Vec<DVec>`, `String` is std::string, `Pair` and `Tuple` are standard pairs and tuples, and `Map` is
std::unordered_map.

### `param`

| Field | Meaning and units |
| --- | --- |
| `m` | Segment count, dimensionless |
| `sigma` | Segment diameter, Å |
| `epsilon` | Dispersion energy / kb, K |
| `eassoc` | Association energy / kb, K |
| `kappa` | Association volume, dimensionless |
| `kij` | Binary interaction coefficients, dimensionless, n × n |
| `n_donor_sites`, `n_accep_sites` | Integer site counts |
| `charge` | Signed integer ionic valence |
| `dielec_const` | Relative dielectric constant |
| `ionic_model` | IonicModel::DebyeHuckelOnly (default) or IonicModel::DebyeHuckelBorn |

`PcsaftEOSModel` has values PCSAFT, A_PCSAFT and E_PCSAFT. Initialize a fresh parameter object using the appropriate member function. The functions allocate
zero-valued vectors if the checked fields are empty, including n² interaction coefficients. They return void and have no status.

```cpp
void set_elements_size(int n)
void set_elements_size_assoc(int n)
void set_elements_size_ion(int n)
```

### Temperature-dependent parameters

The optional `sigma_function_of_T` and `kij_function_of_T` callbacks supply temperature-dependent values and first and second temperature derivatives. If `sigma_function_of_T` is `nullptr`, `SigmaComponents` must be empty; otherwise the null callback is invoked.
`SigmaComponents` contains species names paired with their component indices. `components` provides the ordered species names. Pass nullptr to omit a callback.
Diameter derivatives use Å/K and Å/K²; interaction derivatives use K⁻¹ and K⁻².

```cpp
typedef void (*pcsaft_par_as_func_of_T)(int ncomp_changing_par, double T,
  const Vec<Pair<String,int>> &components, Vec<double> &par0, Vec<double> &par,
  Vec<double> &parT, Vec<double> &parTT);
typedef void (*kij_as_func_of_T)(double T, const Vec<String> &components, Vec<double> &kij,
  Vec<double> &kijT, Vec<double> &kijTT, int n);
```

### `pcsaftProp`

Output from a fixed-temperature, fixed-density EOS evaluation.

| Fields | Meaning and units |
| --- | --- |
| `P`, `Pxj` | Pressure and composition derivatives, Pa |
| `PD`, `PDD`, `PDDD` | Density derivatives of pressure, Pa/(mol/m³) to the corresponding derivative order |
| `PT`, `PTT` | Temperature derivatives, Pa/K and Pa/K² |
| `Z`, `Zxj` | Compressibility factor and mole-fraction derivatives, dimensionless |
| `ZD`, `ZDD`, `ZDDD` | Density derivatives of Z, (m³/mol) to order 1, 2, 3 |
| `ZT`, `ZTT` | Temperature derivatives of Z, K⁻¹ and K⁻² |
| `mu` | Reduced residual chemical potential, dimensionless |
| `ln_fugacity_coefficients` | ln(phi), dimensionless |
| `ln_fugacity` | ln(phi) + ln(P in Pa) + ln(x), as implemented |
| `D_ln_fugacity_Dxj`, `D_ln_fugacity_coefficients_Dxj` | Composition derivatives at fixed T and density, n² entries |
| `D_ln_fugacity_coefficients_Drho` | Density derivative, m³/mol |
| `D_ln_fugacity_coefficients_DT` | Temperature derivative at fixed density, K⁻¹ |
| `D_ln_fugacity_coefficients_DP` | Pressure derivative at fixed temperature, Pa⁻¹ |
| `Ares` | Reduced residual Helmholtz energy, dimensionless |
| `AresD`, `AresT`, `AresTT` | m³/mol, K⁻¹, K⁻² |
| `Hres`, `Gres` | Residual enthalpy and Gibbs energy, J/mol |
| `GresD` | Residual Gibbs density derivative, J m³/mol², from implementation |
| `Cvres`, `Cpres` | Residual heat capacities, J/(mol K) |
| `kappaT`, `alpha` | Isothermal compressibility (Pa⁻¹), isobaric expansivity (K⁻¹) |

The `test*` fields and reset helpers are internal diagnostics/scratch. `critical_coordinates` holds Pc, Tc, rhoc and `sat` holds dens_sat, Psat (pressure,
temperature and molar density conventions above). `StandardProperties`, `FlashOpts`, `IsocurveOpts` and `result_T_P` are described in their respective sections.

Example excerpt from [examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp](../examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp). Variables are initialized in the
cited program.

```cpp
read_pcsaft_database(ncomp, components, database_path, types, pcsaft_type, parameters);
```

## EOS and association

Header: [PCSAFT/pcsaft_association.hpp](../PCSAFT/pcsaft_association.hpp).

Evaluates hard-chain, dispersion, association and electrolyte contributions. Pass an initialized param, T in K, rho in mol/m³ and normalized composition. Results are
populated and resized by the function. It returns void. Check finite outputs and positive pressure for physical states. Pressure-based derivatives can be NaN when PD
is zero or nonfinite.

```cpp
auto pcsaft_T_rho(pcsaftProp &Results, double T, double rho,
  Vec<double> &x, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto b_PCSAFT(double &b, Vec<double> &z, param &parameters, int ncomp) -> void;
```

`b_PCSAFT` writes covolume b in m³/mol for composition z and ncomp species. `PcsaftTermsOutput`, hardChain, dispersion, association, ionic, resizing_vectors,
calculate_XA_suc_subs, calculate_XA_newton, global work arrays and test_derivatives are internal EOS implementation and diagnostic facilities. The dielectric
correlation helpers take K and Pa and yield relative permittivity, with temperature derivatives in K⁻¹ and K⁻² where supplied. The logarithmic correlation
dieletric_constant_of_water_3 ignores pressure. calculateDieletricConstantBasedMolFraction is an internal mixing helper.

```cpp
template<typename T>
auto dieletric_constant_of_water_1(T Temp, T Press) -> T
template<typename T>
auto dieletric_constant_of_water_2(T Temp, T Press, T &dielecConst,
  T &dielecConst_dT, T &dielecConst_dTT) -> void
template<typename T>
auto dieletric_constant_of_water_3(T Temp, T Press, T &dielecConst,
  T &dielecConst_dT, T &dielecConst_dTT) -> void
```

Example excerpt from [examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp](../examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp). Variables are initialized in the
cited program.

```cpp
pcsaft_T_rho(results, temp, dens, x_local, parameters_local, sigma_function_of_T,
      sigma_components, kij_function_of_T, components);
```

## Density roots and pressure-based properties

Header: [PCSAFT/density.hpp](../PCSAFT/density.hpp).

The two density routines take T (K), P (Pa), x and EOS parameters, writing molar density roots to rho and their number to n_rootsP. Topliss uses a legacy root
procedure; zbrak scans brackets and refines them. The zbrak implementation allows up to nine pressure roots. If n_rootsP is zero, ignore rho (it may retain previous
contents). thermoProps is evaluation workspace. The optional logging flag controls density failure diagnostics. Neither routine returns a status value. Roots are
enumerated in increasing density order by the zbrak scan.

```cpp
auto calculating_density_topliss(pcsaftProp &thermoProps, Vec<double> &rho, int &n_rootsP, double T, double P, Vec<double> &x,
  param &parameters ,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto calculating_density_zbrak(pcsaftProp &thermoProps, Vec<double> &rho,int &n_rootsP, double T, double P, Vec<double> &x,
  param &parameters ,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}, bool log_density_failures = true) -> void;
```

### Properties at prescribed pressure

Header: [thermo_properties.hpp](../PCSAFT/thermo_properties.hpp).

`result_T_P` holds rho (mol/m³), Ares (dimensionless), Gres (J/mol) per root, and mu and ln_fugacity_coefficients (dimensionless) flattened as root × component. The
function solves density with zbrak and evaluates each root. Empty rho signals no roots or empty composition; other buffers may retain previous values. Check rho
before using them. All inputs follow the common conventions.

```cpp
auto pcsaft_T_P(result_T_P &properties, double T, double P, Vec<double> &x,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}, bool log_density_failures = true) -> void;
```

Example excerpt from [examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp](../examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp). Variables are initialized in the
cited program.

```cpp
pcsaft_T_P(roots, T, P, composition, parameters_local, sigma_function_of_T,
      sigma_components, kij_function_of_T, components);
```

## Parameter derivatives

Header: [PCSAFT/pressure_parameter_derivatives.hpp](../PCSAFT/pressure_parameter_derivatives.hpp).

The analytical sensitivity interfaces return bool and populate a result with valid and status. Call with positive T and density or pressure, nonempty x, n-component
m, sigma, epsilon and n² kij entries. Derivatives use the native parameter units in the conventions table. These routines have narrower model support than the
general EOS. The pressure implementation contains hard-chain and dispersion contributions; use neutral non-associating parameters. Association vectors must be empty,
even when their entries would be zero. Fugacity additionally rejects nonzero charges. Density derivatives inherit pressure derivative restrictions.

### Pressure derivatives

Header: [PCSAFT/pressure_parameter_derivatives.hpp](../PCSAFT/pressure_parameter_derivatives.hpp).

```cpp
auto evaluate_pressure_parameter_derivatives_analytic(
  PressureParameterDerivativesResult &out_result, double T, double rho,
  const Vec<double> &x, const param &parameters) -> bool;
```

PressureParameterDerivativesResult contains pressure_pa (Pa) and dP_dm, dP_dsigma, dP_depsilon (n entries) and dP_dkij (n²). Derivatives are at fixed T, rho and x,
in Pa per parameter unit.

Status strings: `invalid_state`, `parameter_size_mismatch`, `association_not_supported_in_stage06`, `charge_size_mismatch`, `ok`.

### Fugacity derivatives

Header: [PCSAFT/fugacity_parameter_derivatives.hpp](../PCSAFT/fugacity_parameter_derivatives.hpp).

```cpp
auto evaluate_fugacity_parameter_derivatives_analytic(
  FugacityParameterDerivativesResult &out_result, double T, double rho,
  const Vec<double> &x, const param &parameters) -> bool;
```

FugacityParameterDerivativesResult contains lnphi (n dimensionless entries) and dlnphi_dm, dlnphi_dsigma, dlnphi_depsilon (n² each), dlnphi_dkij (n³). Rows
correspond to output species, columns to parameter index. Derivatives are at fixed T, rho and composition, in inverse parameter units.

Status strings: `invalid_state`, `parameter_size_mismatch`, `association_not_supported_in_stage07`, `charge_size_mismatch`, `ionic_not_supported_in_stage07`, `ok`.

### Density derivatives

Header: [PCSAFT/density_parameter_derivatives.hpp](../PCSAFT/density_parameter_derivatives.hpp).

```cpp
auto evaluate_liquid_density_parameter_derivatives_analytic(
  DensityParameterDerivativesResult &out_result, double T, double P,
  const Vec<double> &x, const param &parameters,
  double mixture_molar_mass_kg_per_mol) -> bool;
```

DensityParameterDerivativesResult contains n_roots, density_roots_mol_m3, rho_molar_mol_m3, rho_mass_kg_m3 and dP_drho_pa_m3_per_mol. drho_molar_dm,
drho_molar_dsigma, drho_molar_depsilon, drho_molar_dkij and their drho_mass counterparts give density per native parameter unit. The supplied mixture molar mass
(kg/mol) must be positive and is held fixed. The largest root is used and the implicit derivative is -(dP/dparameter)/PD.

Status strings: `invalid_state`, `density_solve_failed`, `invalid_pressure_density_derivative`, `ok`. Pressure failure status may also propagate (or
pressure_derivative_unavailable).

No direct invocation of these three interfaces was found in examples/ or tests/. The fixed-state EOS example above demonstrates the state and parameter inputs. The
derivative-specific implementations reside in pcsaft_association.cpp and density.cpp.

## Parameter gradients

Header: [PCSAFT/parameter_gradients.hpp](../PCSAFT/parameter_gradients.hpp).

GradientIndexContract records npseudo, fit_kij_factor, full_beta_size and ordered_parameters. Each GradientParameterDescriptor has full_beta_index (zero-based),
pseudo_index (zero-based, -1 for the factor), is_kij_factor and name. Slots are m, sigma, epsilon for each pseudo-component in that order; an optional kij_factor_F
follows. Active indices preserve supplied order. ScalarWithGradient stores value and gradient (value units divided by parameter units). Supply valid indices in
range, with a consistent ordering.

```cpp
auto full_beta_parameter_name_from_index(int npseudo, bool fit_kij_factor,
  std::size_t full_beta_index) -> String;
auto build_gradient_index_contract(int npseudo, bool fit_kij_factor,
  const Vec<std::size_t> &active_beta_full_indices) -> GradientIndexContract;
auto zero_scalar_with_gradient(ScalarWithGradient &out_state,
  std::size_t gradient_size) -> void;
auto add_scaled_gradient(Vec<double> &out_gradient, const Vec<double> &in_gradient,
  double scale) -> bool;
auto compose_product_gradient(double lhs_value, const Vec<double> &lhs_gradient,
  double rhs_value, const Vec<double> &rhs_gradient, Vec<double> &out_gradient) -> bool;
auto run_gradient_infra_synthetic_checks(const GradientIndexContract &contract) ->
  GradientInfraValidationSummary;
```

The name and contract functions return metadata. zero_scalar_with_gradient resets value and sizes the gradient. add_scaled_gradient accumulates scale times
in_gradient; compose_product_gradient applies the product rule. Both return false on unequal input vector lengths, true otherwise. GradientInfraValidationSummary
(diagnostic) contains index_conflicts, ordering_ambiguities, composition_divergences, total_checks, pass_checks, max_abs_error and check_log_rows. Error units depend
on the test value. No direct usage in examples/ or tests/ was found for this header.

## Numerical utilities

Header: [PCSAFT/math_algorithms.hpp](../PCSAFT/math_algorithms.hpp).

These routines support density and equilibrium. Density bracketing and refinement (newton_bissection*, zbrak*, bissection), density_log_stream, LU and determinant
routines are internal numerical infrastructure. The generic norm, average, matrix operations and mixed error are usable independently; units follow the supplied
numeric values. For matrix operations provide row-major buffers of sufficient size. mixed_error requires nonempty equal-length vectors and nonzero denominators. norm
flags 0, 1 and other select maximum, Manhattan and Euclidean norms. idxMaxAbsVec and idxMinAbsVec replace entries by their absolute values. Empty vectors return zero
for average, norm and index helpers. matMul writes into preallocated a; c1 must equal r2. Some preconditions are enforced only by assert.

```cpp
template<typename T>
auto mixed_error(Vec<T> const& deltaX, Vec<T> const& X, T const& absE) -> double
template<typename T>
auto getVectorAverage(Vec<T> const& v) -> double
template<typename T>
auto norm(Vec<T> const& v, int flag) -> double
template<typename T>
auto normInfMatrix(Vec<T> const& A, int ncol, int nlines) -> double
template<typename T>
auto idxMaxAbsVec(Vec<T> &v) -> int
template<typename T>
auto idxMinAbsVec(Vec<T> &v) -> int
template<typename T>
auto matMul(Vec<T> &a, Vec<T> const&M, Vec<T> const&b, int r1, int c1, int r2, int c2,
  bool print_a) -> void
```

Example excerpt from
[examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3/mainCo2reservoir.cpp](../examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3/mainCo2reservoir.cpp).
Variables are initialized in the cited program.

```cpp
const double norm_eq = norm(equation_residuals, 2);
```

## Phase equilibrium

Header: [Utilities/equilibrium/equilibrium.hpp](../Utilities/equilibrium/equilibrium.hpp).

Compute vapor-liquid equilibrium using the same ordered species in both phases. Supply initial phase compositions, lnK storage, positive T and P, and initialized
parameters. Bubble calculations specify the liquid composition; dew calculations specify the vapor composition. The unspecified pressure or temperature is an initial
guess and output. Flash returns phase compositions and vapor fraction for feed z. niterNewton reports iterations. The void routines have no uniform failure code;
check convergence and physical residuals before consuming results.

```cpp
auto createFlashOpts (FlashOpts &opts, bool EvalAnalyticalJacobian, int MaxNewtonIter, double NewtonTol,
  bool Verbose) -> void;
auto flashAtConst_T_and_P_finding_beta(Vec<double> &lnK, double T,double P, Vec<double> &x_liq,
  Vec<double> &x_vap, Vec<double> &z, double &beta, param &parameters, FlashOpts &opts,
  int &niterNewton,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto Bubble_P(Vec<double> &lnK, double T,double &P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto Dew_P(Vec<double> &lnK, double T,double &P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto Bubble_T(Vec<double> &lnK, double &T,double P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto Dew_T(Vec<double> &lnK, double &T,double P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
```

FlashOpts fields are MaxNewtonIter (count), NewtonTol (solver tolerance, unit not stated in code), EvalAnalyticalJacobian (bool), Verbose (bool) and
PhysicalStopPolicy (false by default). The physical stopping policy checks isofugacity at 1e-10, material balance and normalization at 1e-12 and relative root
pressure at 1e-9; Rachford-Rice residual target is 1e-13. See [convergence policy](pabsch-convergence-policy.md).

Example excerpt from [examples/pcsaft/cpp/electrolytes_pabsch_et_al/water_co2/main.cpp](../examples/pcsaft/cpp/electrolytes_pabsch_et_al/water_co2/main.cpp).
Variables are initialized in the cited program.

```cpp
flashAtConst_T_and_P_finding_beta(lnK,T[i],P[i],x_liq,x_vap,z,betaAux,parameters,opts,nIterNewton,
      sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
```

### Phase selection and root quality

Header: [phase_root.hpp](../Utilities/equilibrium/phase_root.hpp). Phase flag 0 denotes liquid and 1 vapor. The routines supply ln(phi) and derivatives at fixed T/P
(temperature K⁻¹, pressure Pa⁻¹, composition dimensionless). Set calculation flags to request values or derivatives. convergeDensity/out_density_found reports root
availability. PhaseRootQuality contains ok, pressure_error (Pcalc/P - 1), pd (Pa m³/mol), density (mol/m³). phase_root_is_valid checks positive mechanical slope and
relative pressure tolerance 1e-9. PhaseRootControl provides pressure_tolerance, density_seed (mol/m³, positive to continue a branch), require_valid_root and
log_density_failures.

```cpp
auto phase_root_is_valid(const PhaseRootQuality &root) noexcept -> bool;
auto getlnFugAndDerivfromTP(int flagPhase, Vec<double> &lnFug, Vec<double> &DlnFugDP,
  Vec<double> &DlnFugDT, Vec<double> &DlnFugDx, double T, double P, Vec<double> &x,
  param &parameters, bool calc_lnFug, bool calc_DlnFug, bool &convergeDensity,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String>{},
  PhaseRootQuality *out_root = nullptr) -> void;
auto evaluate_phase_fugacity(int flagPhase, Vec<double> &out_ln_fug, Vec<double> &out_dp,
  Vec<double> &out_dt, Vec<double> &out_dx, double T, double P, Vec<double> &x, param &parameters,
  bool calc_ln_fug, bool calc_derivatives, bool &out_density_found,
  pcsaft_par_as_func_of_T sigma_at_temperature, const Vec<Pair<String, int>> &sigma_components,
  kij_as_func_of_T kij_at_temperature, const Vec<String> &components,
  PhaseRootQuality *out_root, PhaseRootControl root_control) -> void;
```

### Phase envelopes and stability

EquilibriumType selects Bubble, Dew or FractionalBeta. stabilityAnalysis searches at fixed P from T0 in steps dT (K), at most niter steps, writing T and incipient
composition w; flag 0 searches vapor in liquid and 1 liquid in vapor. computeIsocurve writes the T, P, phase densities, isothermal compressibilities and x/y compositions of the continuation to an open stream (lnK is written only to the verbose log), starting at
T0/P0. IsocurveOpts fields control Newton iteration (MaxNewtonIter, NewtonTol, EvalAnalyticalJacobian), step sizes (TargetIter, MaxDeltaSpec, MinDeltaSpec,
MaxPercVarSpecVariable), interpolation (UseCubicInterpolation, MaxCondInterpol), specification switching (ChangeSpecfVarBasedOnSensi), critical point search
(CritPointTol, CalculateCritPoint, T_interval in K) and Verbose. Specification step and tolerance units are dependent on the chosen variable; unit not stated in code
for individual option fields. These functions return void. No common convergence code is exposed.

```cpp
auto stabilityAnalysis(int flag, double T0, double &T, double dT, double P, int niter, Vec<double> &z, Vec<double> &w,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto createIsocurveOpts(IsocurveOpts &opts, bool EvalAnalyticalJacobian, int MaxNewtonIter, double NewtonTol,
  int TargetIter, double MaxDeltaSpec, double MinDeltaSpec, double MaxPercVarSpecVariable, double CritPointTol, bool UseCubicInterpolation,
  double MaxCondInterpol, bool ChangeSpecfVarBasedOnSensi, bool CalculateCritPoint,
  Pair<double,double> T_interval, bool Verbose,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto computeIsocurve(std::ofstream &file, double T0, double P0, double &beta,
  EquilibriumType &EquiType,Vec<double> &z, int idx, param &parameters,
  IsocurveOpts &opts,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto flashMichelsen(Vec<double> &lnK, double &T,double &P, Vec<double> &x, Vec<double> &y,
  Vec<double> &z, double &beta, param &parameters, int idx, int ncomp, FlashOpts &opts,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto critPropMixture(double &Tc, double &Pc, Vec<double> &z, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto HeidemanKhalil_Tc_Rhoc(double &rhoc, double &Tc, double &Pc, param &parameters,
  Vec<double> &z, int ncomp, int maxIterT, int maxIterRho, double hrho, double hT,
  double tol, bool &converge, int &nIterDensity,double &deterQ, double &B,
  double &C, double &D, double &DPDrho,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
auto trackCriticalPoints(Vec<double> &Tc, Vec<double> &Rhoc,
  int npointsT, int npointsRho, Vec<double> &z, param &parameters,
  Pair<double,double> &T_interval,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
```

flashMichelsen solves equilibrium at specified continuation conditions. critPropMixture and HeidemanKhalil_Tc_Rhoc evaluate critical pressure (Pa), temperature (K)
and, where returned, density (mol/m³). trackCriticalPoints outputs temperature and density vectors. HeidemanKhalil_Tc_Rhoc reports converge and nIterDensity; its
hrho and hT are step sizes and DPDrho is the pressure slope (Pa m³/mol). Units of deterQ, B, C, D and tol: unit not stated in code. trackCriticalPoints takes sample
counts and a temperature interval in K. The objective callbacks for DIRECT, Jacobian assembly, initial estimates, critical-point equation helpers, numerical
difference helpers and EquilibriumDebugMonitor are internal.

## Phase-equilibrium sensitivities

Header: [Utilities/equilibrium/equilibrium.hpp](../Utilities/equilibrium/equilibrium.hpp).

The forwarding headers bubble_parameter_derivatives.hpp and flash_parameter_derivatives.hpp include equilibrium.hpp. Inputs are positive T (K), P or pressure guess
(Pa), normalized feed, vapor composition guesses, initialized parameters and options. These implicit derivative routines inherit the core analytical parameter
restrictions above. compute_derivatives=false requests values only; the bubble routine can optionally omit kij derivatives. On success valid is true and status is ok
or ok_value_only. Failures return false with status describing invalid inputs, density failure, invalid derivatives, reconstruction or linear-solve failures.
BubblePressureParameterDerivativesResult includes bubble_pressure_pa, lnK, x_liq, y_vap and dPb_dm, dPb_dsigma, dPb_depsilon, dPb_dkij (Pa per parameter unit).
FlashTPParameterDerivativesResult includes beta, lnK, x_liq, y_vap, rho_liq_mol_m3, rho_vap_mol_m3 and derivative families dbeta_*, dx_liq_*, dy_vap_*, drho_liq_*
and drho_vap_* (output units per parameter unit). The suffixes dm, dsigma, depsilon, dkij follow the core derivative layouts.

```cpp
auto evaluate_bubble_pressure_parameter_derivatives_michelsen(
  BubblePressureParameterDerivativesResult &out_result, double T, const Vec<double> &z,
  const Vec<double> &y_vap_guess, double pressure_guess_pa, const param &parameters,
  const FlashOpts &bubble_opts, bool compute_derivatives = true,
  bool compute_kij_derivatives = true,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> bool;
auto evaluate_flash_tp_parameter_derivatives_analytic(
  FlashTPParameterDerivativesResult &out_result, double T, double P,
  const Vec<double> &z, const Vec<double> &y_vap_guess, double beta_guess,
  const param &parameters, const FlashOpts &flash_opts,
  bool compute_derivatives = true,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> bool;
```

No direct example/test invocation was found. The binary flash example in the previous section shows the equivalent equilibrium state inputs.

## Electrolyte equilibrium

Header: [Utilities/equilibrium/equilibrium.hpp](../Utilities/equilibrium/equilibrium.hpp).

These specialized routines model water plus one other volatile component with fully dissociated electrolytes in the liquid phase. The first uses successive
substitution, the second and third Newton methods. All three assume four liquid components (CO2, H2O, cation, anion via liq_indx[0..3]) and two vapor components (CO2, H2O via vap_indx[0..1]). Use ordered phase parameters, initial x and
y mole fractions, maps liq_indx/vap_indx for component indices, ElecEstechiCoeff for ion stoichiometric coefficients, molality (mol/kg), T (K), P (Pa), nMaxIter and
tol (unit not stated in code). Supply actual component counts and temperature-dependent parameter metadata for each phase. All three mutate x and y and return void;
inspect isofugacity, normalization and salt constraints. The third uses physical residual checks.

```cpp
auto equilibrium_H2O_otherVolatileComponent_and_electrolytes(double T, double P,
  double molality, Vec<double> &ElecEstechiCoeff, Vec<int> &liq_indx, Vec<int> &vap_indx,
  int nMaxIter, double tol, Vec<double> &x, Vec<double> &y,
  param &parameters_Liq, param &parameters_Vap, const Vec<Pair<String, int>> &SigmaComponents_Liq = Vec<Pair<String, int>>{},
  const Vec<String> &components_Liq = Vec<String> {},const int &ncomp_Liq = 0,
  const Vec<Pair<String, int>> &SigmaComponents_Vap = Vec<Pair<String, int>>{},
  const Vec<String> &components_Vap = Vec<String> {},const int &ncomp_Vap = 0,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr, kij_as_func_of_T kij_function_of_T = nullptr,
  const bool &verbose = false) -> void;
auto equilibrium_H2O_otherVolatileComponent_and_electrolytes2(double T, double P,
  double molality, int nMaxIter, double tol, Vec<double> &x, Vec<double> &y,
  param &parameters_Liq, param &parameters_Vap, Vec<int> &liq_indx, Vec<int> &vap_indx,
  Vec<double> &ElecEstechiCoeff,
  const Vec<Pair<String, int>> &SigmaComponents_Liq = Vec<Pair<String, int>>{},
  const Vec<String> &components_Liq = Vec<String> {},const int &ncomp_Liq = 0,
  const Vec<Pair<String, int>> &SigmaComponents_Vap = Vec<Pair<String, int>>{},
  const Vec<String> &components_Vap = Vec<String> {},const int &ncomp_Vap = 0,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr, kij_as_func_of_T kij_function_of_T = nullptr,
  const bool &verbose = false) -> void;
auto equilibrium_H2O_otherVolatileComponent_and_electrolytes3(double T, double P,
  double molality, int nMaxIter, double tol, Vec<double> &x, Vec<double> &y,
  param &parameters_Liq, param &parameters_Vap, Vec<int> &liq_indx, Vec<int> &vap_indx,
  Vec<double> &ElecEstechiCoeff,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  const Vec<String> &components_Liq = Vec<String> {},const int &ncomp_Liq = 0,
  const Vec<Pair<String, int>> &SigmaComponents_Vap = Vec<Pair<String, int>>{},
  const Vec<String> &components_Vap = Vec<String> {},const int &ncomp_Vap = 0,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr, kij_as_func_of_T kij_function_of_T = nullptr,
  const bool &verbose = false) -> void;
```

Example excerpt from
[examples/pcsaft/cpp/electrolytes_pabsch_et_al/water_co2_na+_cl-/main.cpp](../examples/pcsaft/cpp/electrolytes_pabsch_et_al/water_co2_na+_cl-/main.cpp). Variables
are initialized in the cited program.

```cpp
equilibrium_H2O_otherVolatileComponent_and_electrolytes3(T[i],P[i],molality[i],nMaxIter,tol,x,y,
      parameters_Liq,parameters_Vap,liq_indx,vap_indx,ElecEstechiCoeff,SigmaComponents_Liq,species_names_Liq,ncomp_Liq,
      SigmaComponents_Vap,species_names_Vap,ncomp_Vap,
      sigma_function_of_T,kij_function_of_T,verbose);
```

## Reaction databases and stoichiometry

Header: [Utilities/equilibrium/reaction.hpp](../Utilities/equilibrium/reaction.hpp).

Phase enumerates g (gas), l (liquid), s (solid), aq (aqueous), sp. SpeciesAmount stores name, phase, charge (integer valence), nu (stoichiometric coefficient),
elements (element-to-atom-count map). Reaction stores id, equation, reactants and products. ReactionSet stores metadata (title, notes, units_raw JSON string) and
reactions. StoichSystem stores species (columns), nu (reaction × species, products positive and reactants negative) and col_index (zero-based mapping). Load a
balanced JSON reaction database; malformed input, missing file and unbalanced reactions can throw std::runtime_error. Explicit species columns must contain the
reaction species keys. The matrix and species lists are returned by value. compute_apparent_mu_from_lnK requires one lnK per reaction and positive T; returns
apparent standard chemical potentials in J/mol from the system nu * mu = -R*T*lnK. A minimum-norm pseudoinverse is used. Dimension mismatch throws. is_electroneutral
checks charge weighted by moles against tol, outputs total_charge (mol of elementary-charge equivalents), and can throw for incompatible dimensions or unknown
species.

```cpp
ReactionSet load_reaction_database(const std::string& database_path,
    std::ostream& os = std::cout, bool verbose = false);
Vec<String> unique_species(const ReactionSet& rs);
Vec<String> unique_species_with_charge_phase(const ReactionSet& rs);
StoichSystem build_stoichiometric_matrix(const ReactionSet& rs,
                                         const Vec<String>& species_columns,
                                         bool verbose = false,
                                         std::ostream& os = std::cout);
StoichSystem build_stoichiometric_matrix(const ReactionSet& rs,
                                         bool verbose = false,
                                         std::ostream& os = std::cout);
DVec compute_apparent_mu_from_lnK(const ReactionSet& rs,
                                  const DVec& lnK,
                                  double T,
                                  bool verbose = false,
                                  std::ostream& os = std::cout);
auto is_electroneutral(const Vec<double>& n_liq_solver_order,
                       const StoichSystem& stoich_sys,
                       const ReactionSet& reaction_set,
                       const std::vector<String>& species_order_solver,
                       double& total_charge,
                       double tol = 1e-12) -> bool;
bool check_components_in_db(const ReactionSet& rs,
    const Vec<String>& required_species,
    std::ostream& os = std::cout);
```

RequestedSpecies and SpeciesCatalog support name matching, with charge, phase and flags indicating whether each was supplied. check_components_in_db returns bool for
required species. Parsing, key construction, catalog maps and solve_linear_svd are internal helpers. ReactiveFlashResult and ActResult are legacy declared
containers. ReactiveFlashResult stores ok, message, reaction_set, stoich, n_liq_eq and n_vap_eq (mol), pH; ActResult stores ln_gamma_sys, a_sys (dimensionless) and
dln_a_dn_sys (mol⁻¹). ComputeLnKFn is a callback taking reaction count, T, P and output lnK vector.

Example excerpt from [examples/pcsaft/cpp/Chemical_potencial_from_logK/main.cpp](../examples/pcsaft/cpp/Chemical_potencial_from_logK/main.cpp). Variables are
initialized in the cited program.

```cpp
DVec mu_hat = compute_apparent_mu_from_lnK(reactionSet, lnK, T, true, ofs);
```

## Reactive phase equilibrium

Header: [Utilities/equilibrium/equilibrium.hpp](../Utilities/equilibrium/equilibrium.hpp).

The carbonate-system solver couples chemical equilibrium with vapor-liquid equilibrium for water/CO2 with six aqueous species and two vapor species, three reaction
coordinates, and supported fixed salt species. Use matching ordered stoichiometry and lnK, initial molar amounts, mole fractions, reaction coordinates and
total_species (feed mol), phase parameter sets and component indices. Residual vectors are updated. The result contains converged, outer_iterations,
inner_iterations, variable_norm, equation_norm, liquid_charge (moles of elementary-charge equivalents), and jacobian_* comparison diagnostics (indices, differences,
labels and ignored tiny-entry count). Units of solver norm fields: unit not stated in code. PhaseChemicalEquilibriumOptions flags are use_numerical_jacobian (default
true), compare_jacobians, log_jacobian_comparison, diagnose_initial_jacobian_only (default false). Set use_numerical_jacobian=false to request analytical Jacobians.
Check converged before using the returned state.

```cpp
auto solve_water_co2_phase_chemical_equilibrium(
  double T,
  double P,
  const Vec<double>& lnK,
  const Vec<Vec<double>>& stoich_matrix,
  Vec<double>& n_liq,
  Vec<double>& n_vap,
  Vec<double>& x_liq,
  Vec<double>& y_vap,
  Vec<double>& reaction_coordinates,
  const Vec<double>& total_species,
  Vec<double>& equation_residuals,
  Vec<double>& variable_residuals,
  param& parameters_Liq,
  param& parameters_Vap,
  const Vec<Pair<String, int>>& SigmaComponents_Liq,
  const Vec<Pair<String, int>>& SigmaComponents_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String>& components_Liq,
  const Vec<String>& components_Vap,
  const Vec<double>& infinite_dilution_ln_fugacity,
  double lnphi_pure_water,
  int co2_index,
  int water_index,
  int max_outer_iterations = 25,
  int max_inner_iterations = 40,
  double tolerance = 1e-10,
  std::ostream& os = std::cout,
  const PhaseChemicalEquilibriumOptions& options = {}
) -> PhaseChemicalEquilibriumResult;
auto thermodynamic_consistency_check(
  double T,
  double P,
  const Vec<double>& lnK,
  const Vec<Vec<double>>& stoich_matrix,
  const Vec<double>& n_liq,
  const Vec<double>& n_vap,
  param& parameters_Liq,
  param& parameters_Vap,
  const Vec<Pair<String, int>>& SigmaComponents_Liq,
  const Vec<Pair<String, int>>& SigmaComponents_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String>& components_Liq,
  const Vec<String>& components_Vap,
  const Vec<double>& infinite_dilution_ln_fugacity,
  double lnphi_pure_water,
  int co2_index,
  int water_index) -> ThermodynamicConsistencyResult;
```

ThermodynamicConsistencyResult reports lnQ_minus_lnK and water_ln_fugacity_ratio, co2_ln_fugacity_ratio, all dimensionless. Use it to assess chemical and
phase-equilibrium residuals.

Example excerpt from
[examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2/main.cpp](../examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2/main.cpp). Variables are
initialized in the cited program.

```cpp
auto solverResult = solve_water_co2_phase_chemical_equilibrium(T,P,lnK,
      stoich_matrix_solver_order,nliq,nvap,xliqNewton,xvapNewton,reaction_coordinates,
      total_species,equation_residuals,variable_residuals,
      parameters_Liq_rxn,parameters_Vap,SigmaComponents_Liq_rxn,SigmaComponents_Vap,
      sigma_function_of_T,kij_function_of_T,species_names_Liq_rxn,species_names_Vap,
      infinite_dilution_ln_fugacities,pure_water_ln_fugacity,
      co2Idx,waterIdx,max_outer_iterations,max_inner_iterations,tolMultSolver,out);
```

### Activities and fugacity from mole amounts

These functions evaluate standard-state fugacity references, liquid activities, mole derivatives, and pH. Provide phase-specific parameter arrays, species names and
positive mole totals. Reference lnphi vectors are dimensionless and aligned with liquid species. The water index selects the mole-fraction standard state; `co2_index` is accepted by
compute_liquid_activities but currently unused. compute_liquid_activities writes dimensionless activities and, when requested, mole derivatives (mol⁻¹). Water activity is mole-fraction based; solute
activities use molality relative to 1 mol/kg with infinite-dilution references. calculate_fugCoeff_from_moles writes ln(phi) and derivatives with respect to T, P,
composition and moles (K⁻¹, Pa⁻¹, dimensionless and mol⁻¹). try_calculate_fugCoeff_from_moles returns success and writes normalized out_x; use reusable correctly
sized buffers. calculate_pH writes dimensionless pH using the H+ and water indices. The void functions expose no general status code.

```cpp
auto compute_pure_water_ln_fugacity(
  const Vec<String> &species_names_Liq,
  const param &parameters_Liq,
  double T,
  double P,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents_Liq = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr) -> double;
auto compute_infinite_dilution_ln_fugacities(
  const Vec<String> &species_names_Liq,
  const param &parameters_Liq,
  double T,
  double P,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents_Liq = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr) -> Vec<double>;
auto compute_liquid_activities(
  Vec<double> &activities,
  Vec<double> &DactivitiesDn,
  const Vec<String> &components_Liq,
  const Vec<double> &n_liq,
  bool calculate_derivatives,
  double lnphi_pure_water,
  const Vec<double> &infinite_dilution_ln_fugacity,
  int co2_index,
  int water_index,
  double T,
  double P,
  param &parameters_Liq,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents_Liq,
  kij_as_func_of_T kij_function_of_T) -> void;
auto calculate_fugCoeff_from_moles(
  int flagPhase,
  bool calculate_derivatives,
  const Vec<double> &n,
  double T,
  double P,
  Vec<double> &lnFugCoeff,
  Vec<double> &DlnFugCoeffDT,
  Vec<double> &DlnFugCoeffDP,
  Vec<double> &DlnFugCoeffDx,
  Vec<double> &DlnFugCoeffDn,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void;
auto try_calculate_fugCoeff_from_moles(
  int flagPhase,
  const Vec<double> &n,
  double T,
  double P,
  Vec<double> &lnFugCoeff,
  Vec<double> &DlnFugCoeffDT,
  Vec<double> &DlnFugCoeffDP,
  Vec<double> &DlnFugCoeffDx,
  Vec<double> &DlnFugCoeffDn,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components, Vec<double> &out_x) -> bool;
auto calculate_pH(double &pH, double T, double P, const DVec &n, int HplusIdx, int WaterIdx,
  const DVec &infinite_dilution_ln_fugacities,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void;
auto calculate_absolute_chemical_potentials
(
  Vec<double> &mu_absolute,
  Vec<double> &dmu_i_dnj,
  double nmol, // number of moles in this phase
  int phaseFlag, // 0 for liquid, 1 for vapor
  Vec<double> &G_std, // standard Gibbs energy for each component
  Vec<double> &x,
  int ncomp,
  param &parameters,
  double T,
  double P,
  double Pr, // reference pressure in Pa, usually 1 bar = 1e5 Pa
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}
) -> void;
```

calculate_absolute_chemical_potentials writes the reduced mixing contribution ln(x) + ln(phi) and its mole Jacobian (mol⁻¹) into preallocated arrays. Despite the
name and G_std/Pr arguments, the implementation only uses the mixing contribution. See equilibrium.cpp. Component-copy helpers, kij read/write helpers, suffix
matching and derivative comparison containers are internal.

## Gibbs minimization

Header: [Utilities/equilibrium/gibbs_polish.hpp](../Utilities/equilibrium/gibbs_polish.hpp).

The Gibbs objective and constraint functions in equilibrium.hpp are NLopt callbacks (internal implementation interfaces), configured in examples using
gibbsMinimization/MinimizationData. Their context contains phase-specific parameters, names, component counts, sigma/kij callbacks, standard Gibbs vectors (reduced
by RT), T (K), P and Pr (Pa), molality (mol/kg), water index and debug/optimizer bookkeeping. MinimizationData also holds feed and ion mole amounts, ionic
stoichiometric coefficients and fixed-ion settings. The objective uses mole amounts and returns the RT-scaled Gibbs objective. See the full examples for constraint
setup.

The public polishing interface refines a feasible binary water/CO2 split. GibbsPolishPhase refers to EOS parameters, sigma_components and species in water, CO2, then
ion order. GibbsPolishProblem contains temperature (K), pressure (Pa), total_moles (two volatile amounts, mol), ion_moles (fixed liquid ion amounts, mol), liquid and
vapor phase contexts, and optional temperature callbacks. Supply a feasible interior liquid_moles (two amounts in mol). All referenced objects must remain alive.

GibbsSplitState holds liquid_moles, x, y (mole fraction), mu_liquid/vapor (reduced potentials), residual (two log fugacity differences), jacobian (2×2, residual per
mole), roots (PhaseRootQuality), liquid_total and vapor_total (mol), residual_norm, gibbs (RT scaled), balance_error (mol). beta() gives vapor mole fraction
including ions. GibbsPolishResult contains status, iterations, residual_before, gibbs_before, beta_before, and state. Success statuses converged and
already_converged indicate the log fugacity residual target of 1e-6. active_limit, singular_jacobian, invalid_root and no_progress indicate failure to refine; state
retains the input split.

```cpp
auto gibbs_polish_status_name(GibbsPolishStatus status) noexcept -> std::string_view;
auto evaluate_gibbs_split(const GibbsPolishProblem &problem, std::array<double, 2> liquid_moles)
  -> GibbsSplitState;
auto polish_gibbs_split(const GibbsPolishProblem &problem, std::array<double, 2> liquid_moles)
  -> GibbsPolishResult;
```

Example excerpt from
[examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/1-NaCl_CO2_H2O_minimization/main.cpp](../examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/1-NaCl_CO2_H2O_minimization/main.cpp).
Variables are initialized in the cited program.

```cpp
const auto polish = polish_gibbs_split(problem, {n[0], n[1]});
```

### Reactive Gibbs polishing

Header: [reactive_gibbs_polish.hpp](../Utilities/equilibrium/reactive_gibbs_polish.hpp). ReactiveMoles has eight entries in order H2O, CO2, H+, OH-, HCO3-, CO3--,
H2O(v), CO2(v). SaltedReactiveMoles inserts fixed Na+ just before vapor species. Amounts are mol. ReactiveGibbsProblem and SaltedReactiveGibbsProblem contain
temperature, pressure, element_totals (C,H,O in mol of atoms), liquid/vapor contexts, stoichiometry, lnK, mu_std_liquid/vapor (J/mol), lnphi_infinite and lnphi_water
(dimensionless), reference_pressure (Pa), lower/upper mole bounds and callbacks. Salted problem adds sodium_total (mol). Initial amounts and bounds must describe a
feasible carbonate feed. ReactiveGibbsState and SaltedReactiveGibbsState contain moles, residual (three lnQ-lnK plus two ln(fL/fV)), jacobian (5×5 in solver
coordinates), balance (C,H,O,charge and, for salt, Na), roots, gibbs and gibbs_raw (RT scaled), gibbs_scale, reaction_norm and phase_norm. Unit of gibbs_scale: unit
not stated in code. Results hold before, after, attempted, status, iterations, density_failures, accepted, interior_seed. Salted result also holds energy_reference.
Use accepted to determine whether the refinement was accepted. Failures preserve the input SLSQP state. Status strings include converged, already_converged,
invalid_problem, invalid_root, active_limit, balance_worsened, gibbs_increase, singular_jacobian, no_progress, iteration_limit. The check_*_jacobian calls are
diagnostics only (centered-difference comparison).

```cpp
auto polish_reactive_gibbs(const ReactiveGibbsProblem &problem, ReactiveMoles initial) -> ReactiveGibbsResult;
auto polish_salted_reactive_gibbs(const SaltedReactiveGibbsProblem &problem, SaltedReactiveMoles initial) -> SaltedReactiveGibbsResult;
auto check_reactive_gibbs_jacobian(const ReactiveGibbsProblem &problem, ReactiveMoles initial) -> double;
auto check_salted_reactive_gibbs_jacobian(const SaltedReactiveGibbsProblem &problem, SaltedReactiveMoles initial) -> double;
```

Example excerpt from
[examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_minG/main.cpp](../examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_minG/main.cpp).
Variables are initialized in the cited program.

```cpp
const auto polished = polish_reactive_gibbs(polish_problem, initial);
```

Example excerpt from
[examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_minG/main.cpp](../examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_minG/main.cpp).
Variables are initialized in the cited program.

```cpp
const auto polished = polish_salted_reactive_gibbs(polish_problem, initial);
```

## Standard properties

Header: [Utilities/standardProperties/standardProp.hpp](../Utilities/standardProperties/standardProp.hpp).

StandardProperties contains species, phase (s/l/g/aq), a, b, c (heat capacity correlation parameters, unit not stated in code), G_r and H_r (J/mol), Cp_r (J/mol/K).
standard_G_at_T_Pr computes Gibbs energy at T and reference pressure. standard_G_at_T_P writes the dimensionless G/(RT) at temperature T and pressure P using reference
Tr and Pr, EOS workspace propTP and propTrho, component index idxComp, model type and temperature callbacks. Use valid standard property records and component
indices. extract_single_component_parameters writes the pure-component EOS data into a suitable parameter object. The integration routines and volume integrands are
internal helpers. The public routines return void and expose no common status code.

```cpp
auto extract_single_component_parameters(const param &full_parameters,
    int component_index, param &single_comp_parameters, enum PcsaftEOSModel pcsaft_type) -> void;
auto standard_G_at_T_Pr(double &G_T_Pr, const StandardProperties& p, double T, double Tr,
  double Pr) -> void;
auto standard_G_at_T_P(double &G_T_P, const StandardProperties &p,
  double T, double Tr, double Pr, double P, result_T_P &propTP,
  pcsaftProp &propTrho, param &parameters, int idxComp,
  enum PcsaftEOSModel pcsaft_type,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;
```

Example excerpt from
[examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/CO2_H2O_G_standard_at_T_and_P/main.cpp](../examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/CO2_H2O_G_standard_at_T_and_P/main.cpp).
Variables are initialized in the cited program.

```cpp
standard_G_at_T_P(G, liquid_props[i], T, Tr, Pr, P, propTP, propTrho, parameters_Liq,
          i, A_PCSAFT, sigma_function_of_T, SigmaComponents_Liq,
          kij_function_of_T, species_names_Liq);
```

## Parameter database I/O

Header: [databases/pcsaft/reading.hpp](../databases/pcsaft/reading.hpp).

The bundled PC-SAFT parameter files use the repository's line-oriented YAML-like format. Supply nspecies, exact species names, file path, mapping from database model
labels to PcsaftEOSModel, preallocated pcsaft_type and param vectors. The reader fills pure parameters in species order and reports missing species by printing a
message. kij is supplied by the caller. The model-label vector is populated in database scan order. The reader returns void; an unopened file prints an error and
calls exit(0). Numeric parse failures can throw from std::stod. getSigmaComponentsPair maps changingSigma names to species indices; size the output for the selected
species count. read_standard_properties reads matching StandardProperties records from the user-supplied standardProps.yaml, appending records in file order. The LTFD_STANDARD_PROPS environment variable overrides the input path. A missing file
prints acquisition instructions and exits with failure. Check output species and count. split_string and get_param are internal parser functions.

```cpp
auto read_pcsaft_database(int nspecies, Vec<String> species, String file,
  Map<String,PcsaftEOSModel> types,Vec<String> &pcsaft_type, param &parameters) -> void;
auto getSigmaComponentsPair(int ncomp, int ncompChangindSigma, Vec<String> &species_names,
  Vec<String> &changingSigma, Vec<Pair<String,int>> &SigmaComponents) -> void;
auto read_standard_properties(const String& file_path,
                              const Vec<String>& component_names,
                              Vec<StandardProperties>& properties) -> void;
```

Example excerpt from [examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp](../examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp). Variables are initialized in the
cited program.

```cpp
read_pcsaft_database(ncomp, components, database_path, types, pcsaft_type, parameters);
```

## Documentation gaps

- No installed public-header list or versioned API contract is defined by CMake.
- Fixed-state and phase-equilibrium parameter derivatives and gradient helpers
  lack direct invocations in the checked-in examples/tests; these sections
  document the exported declarations and implementation restrictions.
- Legacy void solvers, database readers and standard-property functions lack
  a uniform structured error or convergence result.
- The GresD unit in definitions.hpp differs from its implementation.
  The ln_fugacity comment also differs from the implemented expression.
- Units of some solver tolerances, continuation settings and standard
  property coefficients are unspecified in the declarations.
- Auxiliary CCE, saturation, statistical analysis, imported optimizers and
  regression libraries are identified in the target inventory; their
  independent APIs are outside this equilibrium/EOS reference.
- Internal diagnostics and implementation helpers are named where needed
  for orientation. Their interfaces are not treated as stable user contracts.
