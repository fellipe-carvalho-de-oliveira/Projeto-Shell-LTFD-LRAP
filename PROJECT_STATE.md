# Estado canônico — Projeto Shell LTFD LRAP

Atualização: 2026-12-04. O histórico anterior foi preservado integralmente em [docs/archive/PROJECT_HISTORY.md](docs/archive/PROJECT_HISTORY.md) (blob Git `62e2e056e3d7da5d8a0228be2c6690bec0dd409d`, acrescido dos registros de 2026-12-04). Este arquivo substitui os estados antigos como ponto de retomada. Relatório final de auditoria e reconciliação: [docs/audit-2026-12-04.md](docs/audit-2026-12-04.md); evidências estruturadas: [ctest-validation-2026-12-04.json](docs/evidence/ctest-validation-2026-12-04.json) e [gibbs-replay-matrix-2026-12-04.json](docs/evidence/gibbs-replay-matrix-2026-12-04.json) (auditoria anterior: [docs/audit-2026-12-03.md](docs/audit-2026-12-03.md)).

## Regras vigentes

- Repositório privado pessoal `fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP`, branch `main`, commits normais, sem force-push. A proteção de branch foi adiada pelo pesquisador. Não alterar visibilidade, custos, licenças ou acesso sem autorização.
- Escopo: migrar, organizar, tornar autocontido e validar o recorte original de `Programas_posdoc` (Google Drive somente leitura). Não ampliar a pesquisa nem promover algoritmos experimentais automaticamente. Os dois casos explicitamente adiados no manifesto permanecem fora do recorte. Não importar dados de laboratório, relatórios brutos, petróleo/PVT, PDFs, credenciais, binários ou saídas geradas. Não gravar identificadores privados da origem.
- Tudo que os 35 exemplos e testes do recorte utilizam deve estar no repositório. Compiladores, CMake, Python e bibliotecas do runtime do sistema constituem a cadeia de compilação. Dependências científicas específicas devem ser versionadas; NLopt 2.7.1 está incluído. Receitas opcionais de comparação com sistema/BLAS/LAPACK são experimentais e não integram a entrega obrigatória.
- Preservar fontes, referências, autoria, licenças de terceiros, critérios e tolerâncias originais. Corrigir apenas defeitos de migração/portabilidade comprovados, com registro. Não mascarar reprovações científicas; distinguir divergência numérica, limitação preexistente, falha operacional e ausência de referência. Mudanças nos cálculos exigem autorização.
- Sem caminhos pessoais/absolutos fixos. Usar layout relativo e resolução dinâmica; validar caminho com espaços. Continuar autonomamente, consultar apenas decisões críticas. Conferir HEAD e evidências ao retomar; não declarar execução sem log.

## Inventário confirmado

| Item | Situação |
|---|---|
| Manifesto original | 127/127 candidatos presentes, todos registrados |
| Registro SHA-256 original/dados | 159 entradas: 133 idênticas, 26 com ajustes documentados (159/159 verificadas localmente) |
| NLopt upstream | 162/162 blobs idênticos ao commit `09b3c2a6da71cabcb98d2c8facc6b83d2321ed71` (v2.7.1) |
| Exemplos e smoke targets | 35 fontes C++ originais + 3 alvos de smoke compilados e verificados |
| Dados | bancos, JSON, 8 feeds Gibbs (211 linhas) e arquivo CCE integral original presentes |
| Artefatos de compilação/relatórios | nenhum binário, log ou saída gerado na árvore de fontes |

## Última execução verificada (ambiente local, revisão `0d9a9474ec3dfc41398ce4b773cf4e1e71a696f3`)

Execução integral realizada exclusivamente no ambiente computacional local (Ubuntu 24.04 `x86_64`, GCC/G++/GFortran `13.3.0`, CMake `3.28.3`, Python `3.13.9`) em clone limpo com espaços nos caminhos de origem e de compilação, utilizando `third_party/nlopt` 2.7.1 sem acesso ao Drive:

- **Integridade e staging**: `check_diagnostic.py --check-sources` (159/159 hashes, 127/127 candidatos, 162/162 blobs NLopt, 162 verificações de portabilidade), `tools/run_example.py --check-inputs` (35/35 fontes), `check_ci_partitions.py` (47/47 testes em partições disjuntas).
- **Engenharia (`ctest -L '^engineering$'`)**: **5/5 aprovados** (`quadrature_smoke`, `direct_smoke`, `odrpack_smoke`, `sigma_temperature_smoke`, `bundled_example_inputs`). Verificação de `ldd` em todos os 35 executáveis confirmou uso exclusivo da `libnlopt.so.0` (v2.7.1) empacotada no build; execução direta via `tools/run_example.py` validada em diretórios isolados; árvore de fontes limpa após todos os testes.
- **Regressões consolidadas (`ctest -L '^regression$'`)**: **5/5 aprovados** (`water_co2`, `water_co2_NaCl`, `water_co2_KCl`, `kij_temperature`, `electrolyte_derivatives`), dentro das tolerâncias originais.
- **Investigações (`ctest -L '^investigation$'`)**: **14/37 aprovados, 23/37 reprovados** — exatamente equivalente à linha de base pré-empacotamento (`1f3a6d6`: `14/21` núcleo/flash, `0/8` Gibbs integrado, `0/8` Gibbs histórico). Total geral: **24/47 aprovados** (acréscimo do novo teste `bundled_example_inputs`). Nenhuma regressão introduzida.
- **Reconciliação Gibbs (`research/gibbs_replay/run_matrix.py`)**: executados os três perfis padrão (`bundled-o3`, `bundled-o2`, `restored-bundled-o2`) e os dois controles opcionais com biblioteca do sistema (`system-o2`, `restored-system-o2`) sobre `na_cl`, `k_cl`, `na_no3`, `k_no3` e `mg_no3`. Todos os 5 perfis produziram **métricas comparadas idênticas em `summary.json`** nas 25 métricas divergentes (20 pontos; máximas idênticas ao CI anterior `46996129608`), e os logs `stdout` de `na_cl`/`k_cl` coincidiram entre `bundled-o3`, `bundled-o2` e `system-o2` (os arquivos brutos `otimizacao_*.txt` não foram comparados quanto à identidade binária). Os demais 3 sistemas (`mg_cl2`, `ca_cl2`, `na_hco3`) passaram a regressão numérica com mesma entrada; todos os 8/8 permanecem reprovados no critério científico original `1e-12` (preexistente nos relatórios históricos). **Conclusão**: os experimentos excluíram `-O2`/`-O3`, provedor NLopt (`third_party/nlopt` 2.7.1, Ubuntu `2.7.1-5build2` e `libnlopt.so.0` local v2.7.1) e leituras removidas de `standardProps.yaml` nas condições avaliadas, e **nenhum defeito de migração foi identificado**, mas **a causa exata das 25 diferenças permanece indeterminada**.
- **Limitação de preservação de artefatos**: resultados estruturados e métricas das variantes padrão e dos 47 CTests foram preservados em `docs/evidence/`; diretórios temporários de build, `CMakeCache.txt`, `LastTest.log` e `summary.json` bruto dos controles do sistema foram removidos na limpeza de `d033c90` (não reconstruídos artificialmente).

## Situação das etapas e política de CI

- **Etapa 3 (migração, organização, portabilidade e autossuficiência integral)**: **concluída e verificada** ([docs/audit-2026-12-04.md](docs/audit-2026-12-04.md)).
- **Etapa 4 (reconciliação numérica)**: **concluída sem aprovação científica integral** ([research/gibbs_replay/README.md](research/gibbs_replay/README.md), [docs/audit-2026-12-04.md](docs/audit-2026-12-04.md)).
- **CI remoto**: franquia mensal de 2000 minutos de Actions esgotada; não disparar reexecuções remotas nem alterar orçamento sem autorização. Runs após `1f3a6d6` falharam antes das etapas de compilação por bloqueio de cota, não por defeito de código.
- **Limitações científicas originais e divergências abertas (fora do escopo de correção sem autorização)**:
  - Limitações verificadas nos próprios relatórios originais: `water_co2_NaHCO3` (caso 23 eletroneutralidade), `pabsch_water_co2_na_cl` (8/47), `pabsch_water_co2_k_cl` (11/37), `water_co2_NaHCO3_minG` (`nlopt_status=-4` no ponto 20 histórico e ponto 9 atual, além de resíduos), 8/8 Gibbs `1e-12` local vs isofugacidade (211/211 históricos e integrados), `chemical_potential_from_logk` (12 modos ativos / convenção log10 vs ln) e ressalva `dy0` na série Pabsch.
  - Divergências vs referências salvas com causa ainda indeterminada (sem defeito de migração identificado nas condições testadas): 25 métricas históricas de replay Gibbs em 5 séries (`na_cl`, `k_cl`, `na_no3`, `k_no3`, `mg_no3`), diferenças de pH/trajetória em `water_co2_minG`/`water_co2_NaHCO3_minG` e diferenças finitas em `born_term`.
  - Investigações estruturais sem baseline/tolerância próprios: `cce_methanol_isobutane`, `gibbs_total_derivatives`, `chemical_potential_derivatives`, `gibbs_standard_tp`, `gibbs_binary`, `water_co2_NaHCO3_reservoir`, `pabsch_water_co2` (referência parcial).

## Pendências exclusivas de governança/coordenação

1. Acesso do coordenador ao repositório privado quando seu login GitHub for informado.
2. Definição de licença pública para o código próprio e revisão de redistribuição de terceiros/dados (`Utilities/odrpack` wrappers locais, `Utilities/ortho_poly_routines`, `databases/pcsaft/standardProps.yaml`, além dos avisos LGPL de NLopt e MIT de DIRECT) antes de qualquer abertura de visibilidade.
3. Os dois casos adiados no manifesto (`water_toluene_acetic_acid` e `water_co2_NaHCO3_expe_data`) permanecem excluídos até autorização de redistribuição dos dados externos.
