# Projeto Shell LTFD LRAP

A C++ implementation of the PC-SAFT and electrolyte PC-SAFT equations of state developed at UFRJ's Laboratory for Advanced Oil Recovery (LRAP). Project documentation credits Fellipe Carvalho de Oliveira.

The repository contains the thermodynamic core, parameter readers, numerical libraries, diagnostics and reactive equilibrium examples. Version 1.0 was handed over on 2026-12-06; see [the final report](docs/relatorio-final.md) (Portuguese) and [the final audit](docs/audit-final.md). Remaining scientific limitations are documented there.

## Documentation

- [User guide](docs/USAGE.md) — installation, reproducible examples, testing and troubleshooting.
- [API reference](docs/API.md) — library interfaces.
- [Contributing](CONTRIBUTING.md) — bug reports, support and contribution guidelines.

## Build and run

Install C, C++20 and Fortran compilers, CMake 3.26–3.31 and Python 3.9+ (see `docs/USAGE.md` for CMake 4.x). Use an out-of-source build. On Ubuntu, the relevant packages are gcc, g++, gfortran, cmake, and python3.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```


The unfiltered CTest command runs every test, including unresolved investigations, and returns failure if any test fails. The Born diagnostic uses the original Makefile's -O2 profile for its finite-difference comparison. The source checksum manifest, tests/local-source-sha256.json, records original and transferred hashes and portability edits.

- PCSAFT/ contains the equations of state and analytical derivative routines.
- databases/pcsaft/ contains parameter tables and their reader.
- Utilities/ contains numerical libraries and equilibrium, reaction and standard-property routines.
- examples/pcsaft/cpp/ contains diagnostic and equilibrium executables.
- tests/ contains output checks and saved local regression summaries.

## Test categories and validation

Every CTest test belongs to exactly one category (`engineering`, `regression`, `investigation`). Full validation is local. GitHub Actions runs only the engineering tests, on pushes to `main` that change code, data or tests; the consolidated regressions and the scientific investigations are started manually. The final validation of `v1.0` ran in a clean clone with spaces in the source and build paths: 49 tests, 5/5 engineering, 5/5 consolidated regressions, 22/39 investigations (32/49 overall; 24/47 at the start of the finalization). The 17 failed investigations in that validation comprised `water_co2_minG` and the 16 Gibbs series under the log-fugacity criterion `max_i |ln f_i^L - ln f_i^V| <= 1e-6`. See [the final audit](docs/audit-final.md) and [the evidence](docs/evidence/final-2026-12-06/). Subsequent reactive polishing and same-model cross-validation resolved the salt-free minG discrepancy ([phase 10 evidence](docs/evidence/phase10/water-co2-minG-crossval.md)). After the post-SLSQP Newton polish, the regenerated references and the minG cross-validation, the full suite on commit 1b1377e (52 tests, including the three polish tests) passed 52/52 ([log](docs/evidence/phase10/ctest-full-head.txt)). Seven structural cases without an original reference are frozen as non-regression baselines (`tests/references/baseline_*.json`), which detect changes but are not scientific validation.

```sh
python3 tests/check_ci_partitions.py build
ctest --test-dir build -L '^engineering$' --no-tests=error --output-on-failure
ctest --test-dir build -L '^regression$' --no-tests=error --output-on-failure
ctest --test-dir build -L '^investigation$' --no-tests=error --output-on-failure
```


The investigations include Born, NaHCO3, both reactive Gibbs variants, the Pabsch flash cases, the integrated and historical Gibbs series, CCE, logK and structural diagnostics. They are not marked expected-fail, skipped or allowed to fail silently. New tests without remote approval evidence remain in the investigation category. Promotion requires documented evidence under the original acceptance criteria and resolution of relevant scientific issues.

## Third-party components

NLopt 2.7.1 is bundled under `third_party/nlopt` (upstream commit `09b3c2a6da71cabcb98d2c8facc6b83d2321ed71`). CMake builds the shared library locally, with C++ algorithms enabled and unused language bindings disabled. No package installation or network fetch of NLopt is required. The optional `-DPCSAFT_USE_SYSTEM_NLOPT=ON` is reserved for controlled comparison with the previous installed library. See `third_party/nlopt/IMPORT.md` for source identity, selection and licensing. The combined upstream library is LGPL-2.1-or-later; the project is not thereby relicensed. Preserve all upstream notices and review distribution obligations before public release.

The local DIRECT implementation is preserved in Utilities/direct/ with its original AUTHORS, COPYING and README, and the [upstream NLopt copyright notice](Utilities/direct/NLOPT-COPYRIGHT). Its standalone smoke test checks a known convex objective.

The project also builds the authorized local quadrature and ODRPACK variants. A GNU Fortran compiler is tested in addition to C and C++20. The quadrature smoke test checks the integral of x² over [0,1]. The ODRPACK smoke test exercises the local C++/Fortran bridge and analytic Jacobians on an exact linear fit. These are functional tests, not thermodynamic regressions. Original author notices and local modifications are retained; private repository authorization is not a public license. Deferred dependencies and data still require provenance review as applicable.

## Running individual examples

After the normal build, list and run the original examples with the standard-library-only launcher:

```sh
python3 tools/run_example.py --build build --list
python3 tools/run_example.py --build build gibbs_k_no3
python3 tools/run_example.py --build build cce_methanol_isobutane
```

Each execution uses a fresh directory under the build tree with the original relative layout and the versioned inputs, plus the local standard-state file when required. The eight salted Gibbs examples use the original historical feed by default; the integrated CTests separately generate fresh feed. The full original calculated CCE input is versioned, not synthesized. For a multi-config generator select `--config Release`. Before building, `python3 tests/check_diagnostic.py --check-sources` verifies the original inventory and hashes, and `python3 tools/run_example.py --check-inputs` stages all 37 sources without running the solver. The engineering test verifies that all original example executables are present and that their bundled input files can be staged. The two standard-property examples require the external data described below. On Linux the check also confirms the actual dynamic NLopt provider and version. No claim of scientific approval follows from this structural check. The checked-in upstream blob and data hashes require original line endings; Git attributes disable checkout line-ending conversion.

## Portability

The sigma_temperature_smoke test only exercises the original input initialization; the numerical derivative blocks in that source are commented out and a corresponding numerical reference is not yet verified.

The checkout may be located in any directory, including a path containing spaces. Do not hardcode machine-specific absolute paths, usernames or installation locations in source files, build scripts, data references or examples. Use paths relative to the project or case directory, CMake dependency discovery and configurable inputs. CMake and runtime code may resolve absolute paths dynamically from the current checkout. Run diagnostics with CTest so their working directories are set correctly. All legacy reactive, Pabsch, Gibbs, CCE, logK, and direct diagnostic tests run in fresh staged runtime directories without writing outputs into the source tree; this isolation and space-path build were runtime-verified across all 49 CTest targets.

## Water–CO₂ reactive equilibrium

The original salt-free case uses the published 37-point series from Ascani et al. (2022), supporting information, Table 7, pp. 12–14, with experimental data attributed to Peng et al. (2013), Journal of Supercritical Fluids 82, 129–137. The reaction JSON cites Duan (2008). NaCl and KCl follow Tables 9 and 10, with experimental data attributed to Li et al. and Mutailipu et al., respectively. All 42 points passed the original local regression tolerances in Actions run 46915575473.

The NaHCO3 series follows Table 8. All 29 points reproduce the saved PC metrics within the original tolerances; the electroneutrality violation of case 23 was fixed (the reactive solver now also requires a neutral liquid, see [the evidence](docs/evidence/phase2/nahco3-case23-before-after.md)). The salt-free Gibbs-minimization variant originally used its own 37-point PC reference (Actions run 46919239402). These local regression baselines do not establish scientific approval.

The salt-free `water_co2_minG` applies a damped Newton polish after SLSQP, using analytical derivatives in five feasible log-mole coordinates. The polisher returns `invalid_problem` for incompatible EOS parameter dimensions, nonpositive or nonfinite phase totals or mole fractions, or a feed that violates `O = H/2 + 2C` beyond relative roundoff. It preserves an already converged feasible state and reduces the trace seed perturbation to respect the original bounds. Acceptance requires reaction residuals at most `1e-8`, phase log-fugacity differences at most `1e-6`, stable density roots, and preservation of the Gibbs energy and individual balances within scaled roundoff. `PhaseRootControl::log_density_failures` defaults to enabled. The reactive polish disables it and records rejected root evaluations in the case report after Newton. Run `ctest --test-dir build -R 'polish|allocation'` for Jacobian and allocation checks. The reactive Jacobian diagnostic invokes `water_co2_minG --check-polish-jacobian` in the staged case directory. The historical pH reference has been regenerated from the 37 polished points after cross-validation against the Newton solver for both ionic models. The maximum absolute pH differences were 1.004e-8 for DebyeHuckelOnly and 2.048e-9 for DebyeHuckelBorn. The original metrics are retained in `legacy_metrics`, with the original comparator and tolerances. See [per-point evidence and reproduction commands](docs/evidence/phase10/water-co2-minG-crossval.md). Both salt-free executables accept `--ionic-model=DebyeHuckelOnly` or `--ionic-model=DebyeHuckelBorn` in the staged case directory. The default is DebyeHuckelOnly for minG and DebyeHuckelBorn for Newton. The report records the selected model. Both salt-free CTests and the three polishing CTests pass.

The `water_co2_NaHCO3_minG` example uses SLSQP on dimensionless G/RT, with all seven liquid species in the Gibbs objective. Fixed sodium bounds and the C, H and charge equations impose the complete C/H/O/Na and electroneutrality balances. The same five-dimensional analytic Newton polish then enforces the three carbonate reactions and both volatile log-fugacity differences. For positive sodium feeds it uses log H+, OH−, CO3²−, vapor H2O and liquid CO2 amounts and reconstructs HCO3−, while the zero-sodium points use the salt-free coordinates with exactly zero Na. Both bicarbonate drivers use DebyeHuckelBorn. The energy check uses a feasible projection of the returned SLSQP point when its balances exceed roundoff, preserving all independent amounts. The report retains the raw NLopt status. Positive statuses and roundoff-limited status `-4` require a physically accepted polish. The regression checker derives C/H/O/Na totals and bounds from the configured feed and verifies the polished equilibrium, energy and density roots. It also requires the printed summary (amounts, mole fractions, phase totals, molalities, pH and G = R T G/RT_raw) to match the reported polished amounts, so the final consistency residuals refer to that state; the reference regeneration script refuses to write when a saved Gibbs objective differs from the polished state. `tests/check_water_co2_NaHCO3_minG_tamper.py <report>` replays adversarial mutations of a genuine report (swapped polished amounts, altered G, duplicated feed, NLopt statuses -1, 0 and unvalidated -4) and requires all of them to be rejected. The reference field `norm_equations` stores G in J. Run `ctest --test-dir build -R water_co2 --output-on-failure`; the bicarbonate Jacobian diagnostic uses `CHECK_POLISH_JACOBIAN=1` in the staged case directory. All 29 points satisfy the chemical and phase residual limits of 1e-8. Same-model cross-validation gives maximum absolute pH and phase fraction differences of 9.120e-10 and 9.467e-11. The regenerated reference retains its original tolerances and `legacy_metrics`. See the [cross-validation and per-point residuals](docs/evidence/phase10/water-co2-NaHCO3-minG-crossval.md).

The open CO2 reservoir variant uses the same 29 input conditions but a distinct fixed-fugacity boundary condition. Its structural investigation does not compare outputs against the closed-system reference; a matching historical baseline remains pending.

Run an individual case:

```sh
ctest --test-dir build -R '^water_co2$' --output-on-failure
```


## Pabsch nonreactive electrolyte flash

The eight salted examples use all 211 conditions in the order of Tables S2–S9, Pabsch et al. (2020), supporting information (DOI 10.1021/acs.jced.0c00704). Their saved references contain all 1266 mole fractions. Four fixed local paths per source were replaced with project-relative paths; equations and stopping criteria are unchanged. The isolated tests check the table, physical normalization, charge and molality equation, and the original reported iteration criterion or status. They do not establish independent isofugacity.

The salted flash solvers and the binary flash now stop on a physical policy (isofugacity 1e-10, closures 1e-12, density-root pressure 1e-9, dP/drho > 0), with a local polish of inaccurate density roots and the `dy0` stopping condition corrected; the legacy squared-step norm is kept as a printed diagnostic. All 249 conditions satisfy the policy and NaCl/KCl now pass. Global phase stability (TPD) is not tested. See [the policy](docs/pabsch-convergence-policy.md), [the before/after evidence](docs/evidence/phase3/pabsch-before-after.md) and [the earlier audit](docs/pabsch-validation.md). The legacy solubility-versus-molality directory implements a 20-point pressure sweep at 400 K and fixed 5 mol/kg NaCl; its reference table comes from stdout, not the empty output.dat. The binary flash has 18 source-matched xCO2 values from a historical worksheet, but lacks a beta reference, case-specific tolerance and solver status. Both reproduced their available saved values exactly in Actions run 46949967018 and remain investigations pending scientific assessment.

## Integrated Pabsch–Gibbs cases

The eight integrated Gibbs tests generate fresh flash outputs in isolated runtime trees. The 211 historical feed rows differ from the current producer reference; 69 exceed its original regression tolerance. The original integration audit found that all 211 historical consumer points exceeded the former local-vs-flash mole-fraction threshold of 1e-12. Standard Gibbs terms remain zero. The strict integrated investigations report chemical-potential differences. The NaCl/KCl squared-change criterion of the producer is now printed as a diagnostic only; it no longer fails the integrated tests. See [the pairing audit](docs/pabsch-gibbs-integration.md).

Run an individual case with `ctest --test-dir build -R '^gibbs_k_no3_integrated$' --output-on-failure`. To audit the historical files without executing the solver, run `python3 tests/check_gibbs_kno3.py --case k_no3 --historical-report PATH_TO_ORIGINAL_REPORT --historical-input PATH_TO_ORIGINAL_INPUT`. This checks exact file hashes and historical metrics, and returns failure for the original scientific discrepancy. Other salts are selected using the keys in `tests/gibbs_case_config.json`. All eight integrated series subsequently executed all 211 points (run 46955253660); the later run 46996129608 and the local bundled build both reported 0/8 passing integrated CTests and 0/8 passing historical CTests. The bundled historical-input replay completed all 211 points: 3/8 series passed numeric comparison (`mg_cl2`, `ca_cl2`, `na_hco3`), 5/8 diverged (25 of 1688 metrics); all 8/8 failed the original `1e-12` scientific criterion. The local 5-variant controlled matrix (`bundled-o3`, `bundled-o2`, `restored-bundled-o2`, `system-o2`, `restored-system-o2`) produced identical compared metrics in `summary.json` across all five divergent series (full raw `otimizacao_*.txt` files were not compared for binary identity), ruling out optimization profile, NLopt provider, and removed unused reads under the evaluated conditions for those pre-polish runs. Most of the 25 historical replay deltas are consistent with SLSQP stopping before isofugacity was reached; three of the affected points (NaCl case 17, NaNO3 case 1, Mg(NO3)2 case 3) already met the 1e-6 isofugacity criterion before polishing and still differed in `max_abs_delta`, so the cause is not fully established for every point. The five affected series now use Newton-polished reference metrics and retain the original metrics in `legacy_metrics`. See the [regeneration evidence](docs/evidence/phase10/gibbs-historical-regeneration.md), [controlled reconciliation](research/gibbs_replay/README.md) and [structured matrix evidence](docs/evidence/gibbs-replay-matrix-2026-12-04.json).

The two Gibbs/chemical-potential derivative diagnostics are included as structural investigations. They print four analytic-versus-numeric comparisons each, but no corresponding saved numerical baseline or original error threshold is established. Passing the structural check does not establish derivative accuracy.

All eight salted Gibbs consumers reevaluate the SLSQP split with PC-SAFT and, when required, applies a damped Newton step in the liquid H2O and CO2 mole amounts. Each publishes the local split once the maximum absolute log-fugacity difference is at most `1e-6`, with fixed liquid ion moles and stable pressure roots. The `GIBBS_POLISH` line in each timestamped report records the NLopt and Newton statuses, iteration count and before/after metrics. Run the two MgCl2 cases and the centered-difference Jacobian diagnostic with `ctest --test-dir build -V -R '^gibbs_(mg_cl2_(integrated|historical)|polish_jacobian)$'`. See the [per-point results](docs/evidence/gibbs-mgcl2-polish.md).

## Imported cases

`water_toluene_acetic_acid` (19 tie-line points, Ziegenfuss and Maurer 1994, compared with the original report) and `water_co2_NaHCO3_expe_data` (84 experimental conditions, compared with the original regression summary) were imported on 2026-12-05 together with `databases/pcsaft/ascani2022.yaml`. The toluene example's original segmentation fault at process exit was fixed by restoring `std::clog` before its log stream is destroyed.

## CCE and apparent standard chemical potentials

The methanol/isobutane CCE example reads the first calculated bubble-point row from the complete original versioned input (Gross and Sadowski 2001/2002 parameters). Its six-point historical result is summarized, with no saved numerical threshold. The reaction-constant example reconstructs nine supplied constants for sixteen species. The inputs are decimal logarithms (log10 K) that the example now converts to natural logarithms, and the pseudoinverse reports a numerical rank of 9 ([the evidence](docs/evidence/phase2/logk-before-after.md)). Both tests are structural investigations, not scientific approvals.

## External standard-property database and historical replay

The standard-state data from Table 3 of Leal et al. (2024), [ChemRxiv](https://doi.org/10.26434/chemrxiv-2024-b2hhb), are supplied locally by the user under the source's CC BY-NC-ND 4.0 terms. Prepare the file using [the placeholder schema](databases/pcsaft/standardProps.example.yaml) and the [conversion instructions](docs/USAGE.md#external-standard-state-data). Save it as `databases/pcsaft/standardProps.yaml` or set `LTFD_STANDARD_PROPS` to its absolute path. The repository excludes this data file. The two standard-property CTests skip when the file is absent. See [third-party notices](THIRD_PARTY_NOTICES.md).

```sh
ctest --test-dir build -R 'gibbs_(standard_tp|binary)_bundled' --output-on-failure
ctest --test-dir build -R '^gibbs_.*_historical$' --output-on-failure
```

The eight original Gibbs input tables are included in `tests/fixtures/gibbs/` and verified against their historical SHA-256 hashes. The historical replay compares the same-input results and original scientific criteria separately. It does not replace the integrated tests with fresh flash outputs. No raw historical reports are necessary for executing these tests. The separate optional raw-report audit still requires the archival report and compares it against the original metrics. To regenerate the five authorized references and their evidence from a Release build, run `python3 tests/regenerate_gibbs_historical.py build --date 2026-12-19`.

## Experimental archives

The 14 experimental GitHub workflows (SVD, Pabsch policy and transport studies) were removed at hand-over (decision of 2026-12-05); their recipes remain available in the Git history before the hand-over commit. Candidate sources under `research/` are retained for scientific traceability. They are not required for any of the 37 original examples or their default CTest suite. The controlled Gibbs matrix (`research/gibbs_replay/run_matrix.py`) can use system NLopt only when explicitly requested as a historical comparison. Do not confuse these optional controls with mandatory project dependencies.

## Project handoff

Start with [PROJECT_STATE.md](PROJECT_STATE.md) for the current status and working constraints, [the final audit](docs/audit-final.md), [the previous audit](docs/audit-2026-12-04.md) and [the earlier reconciliation audit](docs/audit-2026-12-03.md) for verified evidence, and [docs/archive/PROJECT_HISTORY.md](docs/archive/PROJECT_HISTORY.md) for the preserved prior chronology. The [implementation and validation plan](docs/superpowers/plans/2026-12-02-pcsaft-implementation-validation.md) lists planned executables and checks. The [source manifest](docs/import-manifest.json) records the files considered for import; the two previously deferred cases were imported on 2026-12-05.

## References

- Gross and Sadowski (2001), [10.1021/ie0003887](https://doi.org/10.1021/ie0003887)
- Held et al. (2014), [10.1016/j.cherd.2014.05.017](https://doi.org/10.1016/j.cherd.2014.05.017)
- Ascani et al. (2022), [10.1039/D2CC02943J](https://doi.org/10.1039/D2CC02943J)
- Duan and Li (2008), [10.1016/j.gca.2008.07.025](https://doi.org/10.1016/j.gca.2008.07.025)
- Leal et al. (2016), [10.1016/j.chemgeo.2016.05.029](https://doi.org/10.1016/j.chemgeo.2016.05.029)
- Leal et al. (2024), [10.26434/chemrxiv-2024-b2hhb](https://doi.org/10.26434/chemrxiv-2024-b2hhb)

Project-owned code is released under the BSD 3-Clause License (see [LICENSE](LICENSE)). Third-party code and data remain under their own licenses and notices (see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).
