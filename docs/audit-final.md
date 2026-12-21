# Auditoria final — v1.0 (2026-12-06)

Validação do commit `53eb927` em clone limpo, com espaços nos caminhos de código e de compilação, compilação Release, Ubuntu 24.04 x86_64, GCC/G++/GFortran 13.3.0, CMake 3.28.3, NLopt 2.7.1 empacotado, sem acesso ao Drive. Registros brutos sanitizados (`<SRC>`/`<BUILD>`) em [docs/evidence/final-2026-12-06/](evidence/final-2026-12-06/): `CMakeCache.txt`, `configure.log`, `build.log`, `LastTest.log`, `ctest.log`, `summary.json` (um registro por teste), `ldd.txt` e a segunda passada dos baselines de não regressão.

## Integridade

| Verificação | Resultado |
|---|---|
| `tests/check_diagnostic.py --check-sources` | 166/166 hashes, 133/133 candidatos, 162/162 blobs NLopt, 169 arquivos sem caminho fixo |
| `tools/run_example.py --check-inputs` | 37/37 fontes com entradas em staging |
| `tests/check_ci_partitions.py` | 49 testes em partições disjuntas (5 engenharia, 5 regressão, 39 investigação) |
| Configuração e compilação | sem erros; `ldd` de todos os executáveis usa a `libnlopt` empacotada |
| Árvore de fontes após os testes | sem alterações |

## ctest completo (49 testes)

32 aprovados, 17 reprovados (linha de base de 2026-12-05: 24 de 47).

| Categoria | Total | Aprovados | Reprovados |
|---|---:|---:|---:|
| engenharia | 5 | 5 | 0 |
| regressão consolidada | 5 | 5 | 0 |
| investigação | 39 | 22 | 17 |

Reprovados que passaram a aprovados em relação à linha de base: `water_co2_NaHCO3`, `water_co2_NaHCO3_minG`, `pabsch_water_co2_na_cl`, `pabsch_water_co2_k_cl`, `chemical_potential_from_logk`, `born_term`. Novos e aprovados: `water_co2_NaHCO3_expe_data`, `water_toluene_acetic_acid`. Nenhum teste aprovado na linha de base passou a reprovar.

Os 17 reprovados são os mesmos da linha de base e são limitações científicas documentadas:

* `water_co2_minG`: diferença de pH até 0,0188 contra a referência salva, `max |ln Q − ln K|` = 41,7, `max |ln(fL/fV)|` = 7,5e-4 (valores idênticos à auditoria de 2026-12-04).
* 16 testes `gibbs_*_integrated` e `gibbs_*_historical`: 338 de 422 pontos acima de `max_i |ln f_i^L − ln f_i^V| ≤ 1e-6`, máximo 4,7e-4 ([detalhes](evidence/phase4/gibbs-criterion-and-divergences.md)).

## Baselines de não regressão

Os sete casos sem referência original (`cce_methanol_isobutane`, `gibbs_total_derivatives`, `chemical_potential_derivatives`, `gibbs_standard_tp_bundled`, `gibbs_binary_bundled`, `water_co2_NaHCO3_reservoir`, `pabsch_water_co2`) passaram em duas execuções consecutivas no clone limpo (a primeira dentro do ctest completo, a segunda em `ctest_baseline_second_pass.log`). São baselines de não regressão, não validação científica.

## Matriz de reconciliação Gibbs

Os três perfis padrão (`bundled-o3`, `bundled-o2`, `restored-bundled-o2`) foram reexecutados sobre o commit final; resultado em [evidence/final-2026-12-06/gibbs-matrix-summary.json](evidence/final-2026-12-06/gibbs-matrix-summary.json). Os três perfis produzem resultados idênticos entre si. As mesmas 25 métricas históricas permanecem fora de tolerância, nas mesmas séries (NaCl 10, KCl 9, NaNO3 2, KNO3 1, Mg(NO3)2 3), com os mesmos valores máximos de diferença de `beta` e de `max_abs_delta` da linha de base. Só mudou a diferença máxima de energia de Gibbs de NaCl (1,41e-9 para 5,0e-10) e KCl (2,4e-9 para 1,8e-9), por efeito do refinamento de raízes de densidade da fase 3. A causa das 25 divergências permanece indeterminada.

## Limitações e decisões do destinatário

Ver as seções 8 e 10 de [relatorio-final.md](relatorio-final.md).

## ctest completo no HEAD final

O `ctest` completo foi repetido no commit `5f9f32e` (HEAD da tag `v1.0`), em clone limpo com espaços nos caminhos: 32/49 aprovados, 17 reprovados, com o mesmo status por teste da validação de `53eb927` ([resumo](evidence/final-2026-12-06/summary-final-head.json)). Árvore de fontes limpa após os testes.
