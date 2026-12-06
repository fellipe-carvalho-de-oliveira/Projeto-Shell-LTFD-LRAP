# Estado canônico — Projeto Shell LTFD LRAP

Atualização: 2026-12-06 (entrega `v1.0`). O histórico anterior está em [docs/archive/PROJECT_HISTORY.md](docs/archive/PROJECT_HISTORY.md). Relatório final (português): [docs/relatorio-final.md](docs/relatorio-final.md) e [PDF](docs/relatorio-final.pdf). Auditoria final: [docs/audit-final.md](docs/audit-final.md). Plano executado: [docs/plano-finalizacao.md](docs/plano-finalizacao.md). Auditorias anteriores: [2026-12-04](docs/audit-2026-12-04.md) e [2026-12-03](docs/audit-2026-12-03.md).

## Regras vigentes

- Repositório privado `fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP`, branch `main`, commits diretos, sem proteção de branch (decisão do pesquisador). Visibilidade, licença definitiva, proteção de branch e retomada da CI remota ficam para o destinatário.
- Licença provisória proprietária ([LICENSE](LICENSE)), preservando os avisos de terceiros.
- Validação local (sem GitHub Actions): clone limpo com espaços nos caminhos, `cmake` Release e `ctest` completo. Sem caminhos absolutos/pessoais em arquivos versionados.
- Mudança de cálculo: commit próprio, evidência antes/depois em `docs/evidence/` e critérios físicos (isofugacidade, balanços, carga, pressão) sem piora.
- Código novo segue `AGENTS.md`; os exemplos originais foram preservados.

## Inventário

| Item | Situação |
|---|---|
| Manifesto de origem | 133/133 arquivos presentes e registrados (127 originais + 6 dos casos importados) |
| Registro SHA-256 | 166 entradas verificadas por `tests/check_diagnostic.py --check-sources` |
| NLopt | 162/162 blobs idênticos ao commit `09b3c2a6da71cabcb98d2c8facc6b83d2321ed71` (v2.7.1) |
| Exemplos | 37 fontes C++ originais mais 3 alvos de smoke |
| Testes | 49 no CTest: 5 engenharia, 5 regressão, 39 investigação |

## Resultado da validação final (commit `9798d6e`)

32/49 aprovados (linha de base: 24/47). Engenharia 5/5, regressões consolidadas 5/5, investigações 22/39. Evidência em [docs/evidence/final-2026-12-06/](docs/evidence/final-2026-12-06/).

## Correções aplicadas em 2026-12-05

1. Limpeza: 14 workflows experimentais removidos, histórico arquivado, licença, variáveis não inicializadas.
2. Constantes log10 K convertidas para ln K e posto numérico da pseudoinversa (12 modos para 9 reações corrigido); eletroneutralidade exigida na convergência do solver reativo (NaHCO3 caso 23); reinício do SLSQP após parada por arredondamento (NaHCO3 minG, `nlopt_status=-4` eliminado).
3. Política física de parada dos flashes de Pabsch promovida à biblioteca (249/249 condições).
4. Critério de Gibbs: `max_i |ln f_i^L − ln f_i^V| ≤ 1e-6`; resultado dos 16 testes registrado.
5. `born_term` julgado pelas derivadas analíticas.
6. Casos importados: `water_toluene_acetic_acid` (crash ao encerrar corrigido) e `water_co2_NaHCO3_expe_data`.
7. Sete baselines de não regressão (`tests/references/baseline_*.json`), não validação científica.

## Limitações remanescentes

* 17 testes reprovados: `water_co2_minG` (pH até 0,0188 contra a referência; `max |lnQ−lnK|` = 41,7) e os 16 testes Gibbs com eletrólitos (isofugacidade entre 1e-6 e 4,7e-4).
* Resíduos de equilíbrio químico na minimização de Gibbs com NaHCO3 (até 9,6): exigem reformular as variáveis do minimizador.
* 25 divergências históricas da reprodução de Gibbs: reproduzíveis, causa indeterminada ([evidência](docs/evidence/phase4/gibbs-criterion-and-divergences.md)).
* Sem análise de estabilidade global (TPD).
* Procedência e redistribuição de `databases/pcsaft/standardProps.yaml` não confirmadas.

## Acesso

Em 2026-12-06 foi enviado convite a `plclage` com permissão `write`. O papel `admin` pedido pelo pesquisador não pode ser atribuído a colaborador em repositório de conta pessoal (a API retorna 422 também para `maintain`); obter `admin` exige transferir a propriedade do repositório ou movê-lo para uma organização, ações que não foram executadas por alterarem acesso além do convite.

## Pendências do destinatário

Ver a seção 10 do [relatório final](docs/relatorio-final.md).
