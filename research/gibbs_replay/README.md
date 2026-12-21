# Controlled reconciliation of the five historical Gibbs discrepancies

The historical replay on run 46996129608, job 143875911516, evaluated all 211 cases with identical input hashes. It found 25 out-of-tolerance metrics among 1688: five beta and twenty max_abs_delta values, across five series and 20 distinct cases. All objective values, T/P, and delta_count were within their original rules. Three series passed the numeric comparison; all eight failed the original local-versus-isofugacity scientific criterion, a failure also present historically.

| Series | Failed metrics | Affected points | Maximum absolute beta difference | Maximum absolute max_abs_delta difference |
|---|---:|---:|---:|---:|
| NaCl | 10 | 8 | 2.1292e-6 | 1.11219e-5 |
| KCl | 9 | 6 | 2.2817e-6 | 1.55591e-5 |
| NaNO3 | 2 | 2 | 1.272e-7 | 2.0137e-6 |
| KNO3 | 1 | 1 | 3.137e-7 | 1.9491e-6 |
| Mg(NO3)2 | 3 | 3 | 9.441e-7 | 1.1906e-5 |

Same-input divergence is real; a near-identical objective does not prove identical minimizers, physical convergence or cause. The historical 211/211 original local/flash failures are pre-existing in the saved historical reports; the 25 numeric differences required controlled evaluation to test migration, build, and library hypotheses, and their exact root cause remains undetermined (see Matrix results below).

## Direct source and build evidence

All five original Drive main.cpp files were reread byte-for-byte. The only source differences are removal of six unused standard-property declarations/reads and the comment describing them. G_std terms are unchanged. The four reversible edit blocks per source reconstruct the original UTF-8 file exactly; original-reads.json includes the original and migrated SHA-256 values for independent verification at execution.

All five original Makefiles specify FCOPT=-O2, CCOPT=-std=c++2a -O2, C/Fortran also -O2, and link -lgfortran -lnlopt -lm. The previous CMake Release build used -O3 and NDEBUG. The original Makefiles also list extra translation units (including oil characterization) not required by these cases and use direct object linking rather than static project libraries; exact original link layout is not established. All five original ELF executables have compiler comment GCC (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0 and dynamically require libnlopt.so.0. The exact original NLopt package revision cannot be inferred from the SONAME alone. Previous GitHub runner used Ubuntu NLopt 2.7.1-5build2. The vendored upstream 2.7.1 is the corresponding source tag, not guaranteed to reproduce Debian/Ubuntu patches or flags.

## Matrix

Run locally from the cloned repository, with CMake, Python, Git and C/C++/Fortran compilers; no Drive, network download or external data:

```sh
python3 research/gibbs_replay/run_matrix.py --output build/gibbs-reconciliation --cc gcc-13 --cxx g++-13 --fortran gfortran-13
```

Compiler switches are optional; select the original GCC 13 family when available. The three default variants compare bundled-o3, bundled-o2, restored-bundled-o2. Explicitly add system-o3, system-o2 and restored-system-o2 only on a machine with the historical system NLopt installed; these are optional controls, not project prerequisites. All profiles use the identical historical inputs, unchanged references and original tolerances. The restored profile replaces only the five original main.cpp files in disposable Git worktrees and requires exact original SHA-256 before compilation. The wrapper stages the exact standard-properties file, even for the migrated source. No production file is changed. Logs preserve linker resolution, build configuration and individual metrics, and summary.json distinguishes numeric and scientific status. Nonzero return codes are preserved.

CI was blocked before runner steps started after the monthly included minutes were exhausted, so the controlled matrix was executed locally on commit `69e1fe1` with GCC/G++/GFortran `13.3.0` (`Ubuntu 13.3.0-6ubuntu2~24.04.1`) and CMake `3.28.3`. All three default variants (`bundled-o3`, `bundled-o2`, `restored-bundled-o2`) and both explicit system-library controls (`system-o2`, `restored-system-o2`, linking local system `libnlopt.so.0` v2.7.1) completed all five series and produced **identical compared metrics in `summary.json`** across all 25 out-of-tolerance values and 20 points (identical to `bundled-o3` and to the pre-vendored Ubuntu CI run `46996129608`); checked `replay_gibbs_historical.py` stdout logs for `na_cl` and `k_cl` also matched across `bundled-o3`, `bundled-o2`, and `system-o2`. Full raw `otimizacao_*.txt` output files were not compared for binary identity.

Under the evaluated conditions, these experiments exclude three causal hypotheses — optimization profile (`-O3 -DNDEBUG` vs `-O2`), NLopt provider (`third_party/nlopt` 2.7.1 vs Ubuntu `2.7.1-5build2` vs local system `libnlopt.so.0` v2.7.1), and the removed unused `standardProps.yaml` reads — and **no migration defect was identified**. However, the exact root cause of the 25 historical replay divergences remains **undetermined** (other untested factors such as exact original Makefile direct object link layout, extra translation units, or the historical build/runtime state on the original execution date remain unestablished). No numeric changes are promoted. Preserved structured evidence: [the machine-readable matrix summary](../../docs/evidence/gibbs-replay-matrix-2026-12-04.json) and [the reconciliation audit](../../docs/audit-2026-12-04.md).

All five cases actively select GN_ORIG_DIRECT_L and LD_SLSQP, with maximum evaluations 500 and 1000 respectively. Randomized alternative algorithms are commented out. This does not establish exact determinism across builds or libraries. The comparison records the resolved shared-library version and SHA-256; system profile results are only exact historical controls if the actual package/compiler identity is established. Do not publish unredacted local CMakeCache.txt or linker logs containing personal paths.
