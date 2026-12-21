# Fase 4 — Gibbs: critério 1e-6 e divergências históricas

## 4.1 Resultado dos 16 testes com o critério `max_i |ln f_i^L − ln f_i^V| ≤ 1e-6`

Execução em 2026-12-05 sobre o HEAD da Fase 6 (build local `Release`, GCC 13). O critério antigo (fração molar `1e-12`) permanece como diagnóstico impresso. Resultado bruto: [gibbs-16-tests-2026-12-05.json](gibbs-16-tests-2026-12-05.json).

| teste | pontos | pontos acima de 1e-6 | maior \|ln f^L − ln f^V\| | tempo (s) |
|---|---:|---:|---:|---:|
| gibbs_k_no3_integrated | 3 | 3 | 1.700e-04 | 44 |
| gibbs_na_cl_integrated | 47 | 32 | 3.413e-04 | 564 |
| gibbs_k_cl_integrated | 37 | 26 | 2.150e-04 | 488 |
| gibbs_mg_cl2_integrated | 4 | 1 | 1.810e-06 | 42 |
| gibbs_ca_cl2_integrated | 8 | 4 | 7.147e-06 | 86 |
| gibbs_na_no3_integrated | 24 | 22 | 6.892e-05 | 304 |
| gibbs_mg_no3_integrated | 8 | 7 | 4.026e-04 | 124 |
| gibbs_na_hco3_integrated | 80 | 71 | 3.400e-04 | 1001 |
| gibbs_k_no3_historical | 3 | 3 | 6.623e-05 | 34 |
| gibbs_na_cl_historical | 47 | 35 | 4.668e-04 | 440 |
| gibbs_k_cl_historical | 37 | 30 | 4.342e-04 | 388 |
| gibbs_mg_cl2_historical | 4 | 2 | 1.239e-06 | 39 |
| gibbs_ca_cl2_historical | 8 | 4 | 5.093e-06 | 65 |
| gibbs_na_no3_historical | 24 | 21 | 5.457e-05 | 238 |
| gibbs_mg_no3_historical | 8 | 7 | 2.940e-04 | 101 |
| gibbs_na_hco3_historical | 80 | 70 | 4.210e-04 | 760 |

**Total: 0/16 testes aprovados; 338 de 422 pontos acima de 1e-6** (as demais verificações dos testes, como comparação de tabela com a referência, balanços e política física do produtor, passam). A diferença de fugacidade entre fases fica entre 1e-6 e 5e-4 em todas as séries, ou seja, o minimizador (DIRECT + SLSQP, tolerância absoluta de G de 1e-12) não impõe a isofugacidade ao nível 1e-6. Nenhuma correção de cálculo foi autorizada para isso (exigiria mudar tolerância/formulação do minimizador, Seção 5 do plano); a limitação fica registrada e é decisão do destinatário.

## 4.2 As 25 divergências históricas (investigação limitada)

- **Reprodução determinística.** A matriz `bundled-o3` foi reexecutada em 2026-12-05 sobre o commit base `d2e4e7f` ([resumo](gibbs-matrix-bundled-o3-d2e4e7f.json)) e reproduziu exatamente as 25 métricas fora de tolerância da auditoria de 2026-12-04 (NaCl 10, KCl 9, NaNO3 2, KNO3 1, Mg(NO3)2 3), com as mesmas diferenças máximas. A divergência não é ruído entre execuções.
- **Primeiro ponto divergente por série** (contra a referência histórica salva): NaCl caso 9, KCl caso 10, NaNO3 caso 1, KNO3 caso 3, Mg(NO3)2 caso 3. Os pontos anteriores coincidem dentro das tolerâncias.
- **Natureza da diferença.** As métricas que divergem são `beta` (≤ 2,3e-6) e `max_abs_delta` (≤ 1,6e-5); os valores de G (global e local), T, P e `delta_count` coincidem (diferença de G ≤ 2,4e-9). `max_abs_delta` e `beta` são da mesma ordem que o resíduo de parada do minimizador (4.1), portanto refletem em qual iteração o SLSQP/DIRECT encerra em uma região em que G é plano, não uma mudança de solução.
- **Comparação byte a byte entre perfis.** Já registrada em 2026-12-04: logs de saída padrão idênticos entre `bundled-o3`, `bundled-o2` e `system-o2`; `summary.json` idêntico em todos os perfis. Os `otimizacao_*.txt` completos da execução histórica não foram preservados, então a iteração exata de divergência não pode ser localizada.
- **Classificação: causa indeterminada.** Perfil de otimização, provedor do NLopt e remoção das leituras não usadas de `standardProps.yaml` estão excluídos (auditoria de 2026-12-04). Resta diferença de toolchain/CPU na referência original, que não pode ser testada sem os compiladores antigos (fora do escopo, decisão 9). Nenhum defeito de migração foi identificado.
