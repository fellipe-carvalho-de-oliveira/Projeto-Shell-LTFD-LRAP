# Estado canônico — Projeto Shell LTFD LRAP

Atualização: 2026-12-03. O histórico anterior foi preservado integralmente em [PROJECT_HISTORY.md](PROJECT_HISTORY.md) (blob Git 62e2e056e3d7da5d8a0228be2c6690bec0dd409d). Este arquivo substitui os estados antigos como ponto de retomada. Relatório de reconciliação: [docs/audit-2026-12-03.md](docs/audit-2026-12-03.md).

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
| Registro SHA-256 original/dados | 159 entradas: 133 idênticas, 26 com ajustes documentados |
| NLopt upstream | 162/162 blobs idênticos ao commit 09b3c2a6da71cabcb98d2c8facc6b83d2321ed71 |
| Exemplos | 35 fontes C++ com alvo previsto; 13 documentos LaTeX/BibTeX de referência |
| Dados | bancos, JSON, 8 feeds Gibbs (211 linhas) e arquivo CCE original presentes |
| Artefatos de compilação/relatórios | nenhum binário ou log versionado na árvore auditada |

A evidência SHA-256 de 158 entradas vem do último CI executado; a comparação de árvores comprovou sua identidade até a base de auditoria. O 159º arquivo CCE foi conferido em bytes, SHA-256 e blob Git. A checagem do upstream NLopt é por identidade dos blobs. O launcher e os testes foram ajustados para preparar árvores isoladas. A verificação estática não substitui build/teste da revisão nova.

## Última execução com evidência científica

Revisão `1f3a6d687e9f55d90f077ba3bda414935a7b4475`, anterior à incorporação de NLopt. Usou Ubuntu NLopt 2.7.1-5build2. [Engenharia e regressões 46996129675](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46996129675): 4/4 engenharia e 5/5 regressões, 35 executáveis compilados. [Investigações 46996129608](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46996129608): 14/21 núcleo/flash, 0/8 Gibbs integrado e 0/8 replay histórico. Total 23/46; reprovações restritas às investigações. Não usar isso como aprovação científica global. A configuração atual acrescenta o teste de staging/ligação (47 esperados; registro real pendente).

Replay histórico: 211 pontos, 1688 métricas, 25 fora dos limites (20 max_abs_delta e 5 beta), 20 pontos afetados; três séries aprovadas numericamente (MgCl2, CaCl2, NaHCO3). Cinco divergentes (NaCl, KCl, NaNO3, KNO3, Mg(NO3)2). Todas as oito falham o critério científico original; os 211 casos históricos já falhavam local/flash 1e-12. A causa da divergência de reprodução não foi demonstrada. A matriz `research/gibbs_replay/run_matrix.py` usa worktrees e perfis O2/O3, NLopt interno/sistema e restauração exata das leituras de propriedades padrão; não executada. [Relatório](research/gibbs_replay/README.md).

Pabsch legado: NaCl 8/47 e KCl 11/37 não atingiram o critério quadrático original; demais casos passaram seus comparadores disponíveis. Candidatos experimentais 249/249 condições locais aprovadas, não promovidos, não equivalem a estabilidade global. TPD exploratório não é requisito de encerramento. Born, NaHCO3 reativo, dois Gibbs reativos e logK mantêm discrepâncias registradas. Os dois testes com standardProps.yaml passaram estruturalmente; a origem bibliográfica por coeficiente permanece desconhecida. Não há licença pública confirmada para o projeto próprio; preserve LGPL e avisos NLopt/DIRECT, e lacunas de proveniência ODRPACK/quadratura.

## Bloqueio e política de CI

Franquia mensal de 2000 minutos de Actions integralmente consumida, confirmada por notificação do GitHub. Runs posteriores a 1f3a6d6 terminam em poucos segundos antes das etapas de compilação; não são evidência de defeito científico ou de compilação. Não repetir dispatch/reexecuções nem aumentar orçamento sem autorização. O workflow de engenharia automática limita-se ao build/smoke, cancela pushes superados; regressões completas e investigação são explícitas, e os 14 workflows experimentais são manuais. Seus controles antigos usam NLopt do sistema explicitamente; não promovem mudanças ao núcleo. Testes e tolerâncias permanecem.

## Retomada obrigatória, na ordem

1. Em clone limpo, sem Drive nem NLopt instalado, executar `python3 tests/check_diagnostic.py --check-sources` e `python3 tools/run_example.py --check-inputs`; configurar em diretório com espaços e compilar. Executar CTest engenharia, conferir 35 exemplos, 47 testes esperados e ligação NLopt 2.7.1; executar as 5 regressões consolidadas e comparar sem flexibilizar critérios.
2. Confirmar os 37 testes de investigação na nova revisão e executar matriz local de Gibbs conforme README em research/gibbs_replay; separar efeitos O2/O3, biblioteca e leituras. Não atribuir causa sem resultados. Corrigir apenas falhas de migração comprovadas.
3. Consolidar resultados por executável, proveniência/licenças e manual de execução; confirmar que nenhum arquivo de saída foi gerado na árvore de fontes. Preservar o recorte original e documentar falhas científicas preexistentes. Não declarar etapas 3/4 ou projeto concluídos enquanto faltarem as verificações.
4. Entrega/coordenação: acesso do coordenador quando seu login for informado; licença pública e revisão de redistribuição pendentes.

O relatório da auditoria lista alterações e limites; as referências originais não foram modificadas.
