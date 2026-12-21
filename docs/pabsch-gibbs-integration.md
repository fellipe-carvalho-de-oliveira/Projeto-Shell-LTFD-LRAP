# Pabsch–Gibbs integration audit — 2026-12-02

> Reconciliation note (2026-12-03): this report preserves the original sequence of experiments. Statements about external historical feeds and pending execution in earlier sections describe the state at that time. All eight feeds are now bundled; current replay results and pending work are summarized in [the audit](audit-2026-12-03.md) and [the controlled comparison](../research/gibbs_replay/README.md).

Commit 5cd0c7d8f1594fa2156621f79a1dca8c0e2c88ba: engineering/regressions 9/9 ([run 46941231015](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46941231015)); scientific 6/12 ([run 46941230889](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46941230889)). All 211 flash points and 1266 fractions pass the original numeric tolerances. NaCl has 8/47 and KCl 11/37 points failing squared change. KCl points 3,10,12,13,14,15,19,20,21,22,29; maximum squared change 1.33778e-22 against 1e-30, maximum count 300. The six successive-substitution tests passed their table and declared-convergence checks, but the documented dy0 stopping-condition finding remains. Do not promote yet.

## Pairing audit

All eight consumer source T/P/molality arrays agree exactly in value and order with the respective producer arrays. All eight original molFracEquilibrium.dat files differ numerically from the current producer references in every row. Comparing with the original producer regression rule (abs=1e-8 OR relative scaled by max(1, abs(a), abs(b)) <=1e-6), 69/211 historical rows fail. Neither the cause of the difference nor the historical producer source version is established. Do not treat new input as reproduction of old output.

| System | Rows | Distinct rows | Rows outside tolerance | Max absolute difference |
| --- | ---: | ---: | ---: | ---: |
| NaCl | 47 | 47 | 27 | 5.335692e-5 |
| KCl | 37 | 37 | 22 | 4.724163493763367e-5 |
| MgCl2 | 4 | 4 | 4 | 7.343662e-5 |
| CaCl2 | 8 | 8 | 5 | 7.127615e-5 |
| NaNO3 | 24 | 24 | 5 | 1.791547e-6 |
| KNO3 | 3 | 3 | 2 | 1.855085e-6 |
| Mg(NO3)2 | 8 | 8 | 4 | 3.918642e-6 |
| NaHCO3 | 80 | 80 | 0 | 7.75815e-7 |

The consumers have active standardProps.yaml reads, but all eight initialize G_std_Liq and G_std_Vap to zero. Verify dead-read status individually before removing a loader. The original report label "Molalidade (KCl)" occurs even for other salts; species and stoichiometry identify the actual system. The directory name 8-NaHNO3_CO2_H2O_minimization is legacy; source species are HCO3- and Na+. Do not infer thermodynamics from the name.

## KNO3 pilot

Original source and historical summary identified by the source hash manifest. Raw report SHA-256 79d90d825b2366d7aad86a99d76a418c1d5810120cf7f672793ca99df8b34a9a; normalized 0eb822f91100dc44bd70e12a4e83de653774d4fabcec679779c1ee28065dd728; historical input SHA-256 4efc1bfb8b61c7448a88001f57980ac81357ce35257e45466b6bd98e80a8b821. Local audit independently recomputed all hashes and reproduced 24/24 metrics and 18/18 isofugacity values. The three original reports all fail the local-versus-isofugacity criterion 1e-12: differences 7.3430328784e-7, 1.4706842257e-6 and 3.1195155955e-6. Maximum |muL-muV| for Local (in units printed by the source) 6.0712609000007633e-5. Historical run time 55 s. Raw report and input file remain outside Git.

Only six unused declarations/reads and their explanatory comment were changed. In the original source, standardPropsPath has exactly three occurrences; liquid_props and vapor_props each two. The loader mutates only the supplied vectors and emits console diagnostics; neither vector is used by the calculation. Standard Gibbs terms remain zero; no objective, constraints, algorithm, or tolerance modified. This intentionally removes an unused I/O dependency, not a standard-state thermodynamics correction. Legacy report label remains for traceability.

The integrated wrapper runs the actual flash in an isolated tree, validates all original producer checks, copies output.dat byte-for-byte to the consumer, checks the reported case order and isofugacity row against the actual generated feed, reports objective/beta/chemical-potential and molality differences, and requires the original local-vs-flash criterion. The historic report is not a new acceptance baseline. Historical audit mode requires the two exact original files and checks their hashes, metrics, and the original failed convergence criterion. No historical raw data is embedded. The producer's dy0 caveat prevents scientific promotion even if the integrated test passes. Compile/run pending on GitHub.

## Complete historical audit and integrated cases

All seven remaining reports, their exact input tables, and source files were audited. The normalized hashes match the historical summaries. All 208 additional points (1664 metrics and 1248 feed fractions) match exactly; combined with KNO3, 211 points, 1688 metrics and 1266 feed fractions. Every point fails the original local-versus-isofugacity criterion 1e-12. All three printed composition rows per point are finite, normalized and charge-balanced at the saved absolute tolerance. No new tolerance is introduced.

| System | Points (all fail) | Max local vs flash | Max local chemical-potential difference | Max molality deviation | Elapsed seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| na_cl | 47 | 0.000052613144462 | 0.00037001825 | 0.0002286817 | 630 |
| k_cl | 37 | 0.000046749328921 | 0.00048823543 | 0.000204453 | 518 |
| mg_cl2 | 4 | 0.000072562981879 | 0.00000146812 | 0.0003133249 | 45 |
| ca_cl2 | 8 | 0.000070578994028 | 0.0000319713 | 0.0003049861 | 83 |
| na_no3 | 24 | 0.0000017919240625 | 0.000070491437 | 0.0000055345 | 354 |
| mg_no3 | 8 | 0.0000022898391589 | 0.000481695531 | 0.000013768 | 162 |
| na_hco3 | 80 | 7.7430600082e-7 | 0.000150333347 | 8.237e-7 | 1357 |

Elapsed time is the final cumulative report time, not the sum of intermediate cumulative values. The exact raw report and feed hashes are stored in tests/gibbs_case_config.json; raw reports and feeds stay outside Git. In each source the six unused standard-property declarations/reads were verified individually and removed; the standard Gibbs terms stay zero. Each CTest uses the actual flash producer. For NaCl/KCl only, squared-change failures are retained and the otherwise verified feed may continue to Gibbs as an investigation; any such producer failure still fails the integrated test. Other producer errors stop execution. No substitution of saved input or historical objective targets. Divalent salts use the original anion-to-cation ratio of two. The legacy NaHNO3 directory actually contains NaHCO3. Remote build and execution remain unverified. Scientific CI splits disjoint core/flash and integrated-Gibbs subsets without relaxing failures.

## Remote pilot — 2026-12-02

Run [46949967018](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46949967018), commit 7119a6b: real KNO3 producer completed, all 18 fractions passed (max absolute deviation 2e-11), then the actual consumer completed. The three local-vs-isofugacity differences were 6.4857657955e-7, 1.2282490879e-6, 2.8035898736e-7; all exceed 1e-12. Max chemical potential difference 0.000170010755; max molality delta 2.6446e-6. No numerical settings changed. Scientific failure, not an execution failure.

## Reconciliation of all eight integrated cases (original scope)

Run [46955253660](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46955253660), job 143727617227: all eight migrated consumers compiled and executed all 211 points. All fresh producer tables passed their original numeric tolerances; NaCl/KCl still reported the original squared-change failure. The integrated comparator uses the newly calculated feed and does not assert reproduction of the old Gibbs metrics with a different feed. All eight integrated CTests failed their original scientific checks. From the 211 printed per-case differences, 210 exceed the original 1e-12 criterion; one KCl point is within it (this alone is not a complete convergence-status audit).

| Salt | Points | Historical max local vs flash | Fresh integrated max local vs flash | Fresh max abs(muL-muV) | Fresh max molality deviation |
| --- | ---: | ---: | ---: | ---: | ---: |
| NaCl | 47 | 5.2613144462e-5 | 1.6813026634e-6 | 3.0166035000001035e-4 | 6.4248e-6 |
| KCl | 37 | 4.6749328921e-5 | 1.4957509255e-6 | 1.6459161000000055e-4 | 6.7047e-6 |
| MgCl2 | 4 | 7.2562981879e-5 | 8.8687755251e-8 | 2.036799999771688e-6 | 1.876e-7 |
| CaCl2 | 8 | 7.0578994028e-5 | 6.7868580998e-8 | 2.468420000012461e-6 | 2.895e-7 |
| NaNO3 | 24 | 1.7919240625e-6 | 1.1106861675e-7 | 7.973112000000254e-5 | 6.691e-7 |
| KNO3 | 3 | 3.1195155955e-6 | 1.2282490879e-6 | 1.7001075500000518e-4 | 2.6446e-6 |
| Mg(NO3)2 | 8 | 2.2898391589e-6 | 1.1369473081e-6 | 4.02641322999997e-4 | 4.2677e-6 |
| NaHCO3 | 80 | 7.7430600082e-7 | 7.4851206261e-7 | 4.951113660000006e-4 | 6.215e-7 |

The maximum composition discrepancy is smaller in each fresh integrated series, but different feeds prevent causal attribution or a claim of numeric regression equivalence. All 211 historical cases already failed the original local-vs-flash criterion. Distinguish pre-existing scientific limitations from migration defects.

The researcher has delimited the project to the original Drive inventory. A new optional **same-input replay** wrapper, `tests/replay_gibbs_historical.py` (d966343), verifies the original input SHA-256, copies the original bytes into a disposable case tree, executes the migrated Gibbs executable, compares its eight existing metrics using the saved regression tolerances, and reports regression and original scientific criteria separately. It does not replace the real-producer integrated test, publish raw feeds, change the solver, or change historical tolerances. The wrapper's replay has not yet been executed with the externally supplied historical inputs. Example from the repository root, after CMake build:

```sh
python3 tests/replay_gibbs_historical.py --case k_no3 \
  --historical-input /path/to/original/molFracEquilibrium.dat build/gibbs_k_no3
```

A nonzero result is retained when either regression or scientific criteria fail; the two statuses distinguish the failure classes. Paths in the example are user-supplied, not hard-coded in the software. No new global stability investigation is required for the original migration scope.

## Bundled historical inputs — 2026-12-02

The researcher required a self-contained repository. The eight exact historical input files are now under tests/fixtures/gibbs/<case>/molFracEquilibrium.dat, with SHA-256 values unchanged from tests/gibbs_case_config.json. These are calculated model inputs, not laboratory data. The replay wrapper defaults to these files; the original scientific failure exit behavior and metric comparisons are unchanged. CTest registers eight historical tests separately from the eight integrated cases. The raw report archive remains external and is not required by the replay. CI results pending.

## Same-input replay results and controlled comparison

See [the reconciliation record](../research/gibbs_replay/README.md). All 211 points executed in run 46996129608, with 25 metrics out of tolerance across five series. The original scientific discrepancies remain. A disposable-worktree matrix is prepared to test optimization profile, NLopt provider and exact original standard-property reads without changing equations or tolerances. No result from the new profiles is available yet.
