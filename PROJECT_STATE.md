# Estado canônico — Projeto Shell LTFD LRAP

Atualização: 2026-12-22 (preparação para publicação aberta e JOSS; entrega `v1.0` em 2026-12-06). **Plano vigente: [docs/plano-publicacao-joss.md](docs/plano-publicacao-joss.md)** — Fases A, C e D concluídas em 2026-12-21 e Fase B em 2026-12-22: repositório **público**, release `v1.1.0`, metadados do artigo completos. Fase E (desenvolvimento aberto por PRs) em curso; submissão ao JOSS a partir de 2027-06-22. O histórico anterior está em [docs/archive/PROJECT_HISTORY.md](docs/archive/PROJECT_HISTORY.md). Relatório final (português): [docs/relatorio-final.md](docs/relatorio-final.md). Auditoria final: [docs/audit-final.md](docs/audit-final.md). Plano executado: [docs/plano-finalizacao.md](docs/plano-finalizacao.md). Auditorias anteriores: [2026-12-04](docs/audit-2026-12-04.md) e [2026-12-03](docs/audit-2026-12-03.md).

## Regras vigentes

- Repositório público `fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP` desde 2026-12-21 (liberação da Shell), branch `main`. A partir de agora, mudanças por PR para formar o histórico aberto exigido pelo JOSS ([plano de publicação](docs/plano-publicacao-joss.md), Fase E). Histórico reescrito duas vezes em 2026-12-21: para remover `databases/pcsaft/standardProps.yaml` (dados CC BY-NC-ND, agora fornecidos pelo usuário) e as seis rotinas Fortran de terceiros substituídas por Golub–Welsch próprio, trocando também os e-mails dos commits pelo `noreply` do GitHub; clones anteriores devem ser refeitos.
- Licença BSD 3-Clause ([LICENSE](LICENSE)), decidida em 2026-12-19 após autorização da Shell para tornar o repositório público; avisos de terceiros em [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
- Validação completa local: clone limpo com espaços nos caminhos, `cmake` Release e `ctest` completo. O GitHub Actions executa só os testes de engenharia em pushes na `main` que alterem código, dados ou testes; as regressões consolidadas são de disparo manual. Sem caminhos absolutos/pessoais em arquivos versionados.
- Mudança de cálculo: commit próprio, evidência antes/depois em `docs/evidence/` e critérios físicos (isofugacidade, balanços, carga, pressão) sem piora.
- Código novo segue `AGENTS.md`; os exemplos originais foram preservados.

## Inventário

| Item | Situação |
|---|---|
| Manifesto de origem | Cobertura dos 126 candidatos originais verificada por `tests/check_diagnostic.py --check-sources` |
| Registro SHA-256 | 173 entradas verificadas por `tests/check_diagnostic.py --check-sources` |
| NLopt | 162/162 blobs idênticos ao commit `09b3c2a6da71cabcb98d2c8facc6b83d2321ed71` (v2.7.1) |
| Exemplos | 37 fontes C++ originais mais 3 alvos de smoke |
| Testes | 54 no CTest (6 engenharia, 5 regressão, 43 investigação) |

## Resultado da validação final (commit `53eb927`)

32/49 aprovados (linha de base: 24/47). Engenharia 5/5, regressões consolidadas 5/5, investigações 22/39. Evidência em [docs/evidence/final-2026-12-06/](docs/evidence/final-2026-12-06/). Em 2026-12-20, após o polimento de Newton pós-SLSQP, a regeneração das referências e a validação cruzada do minG, a suíte completa no commit `1b1377e` (52 testes, incluindo os 3 de polimento) passou 52/52 ([log](docs/evidence/phase10/ctest-full-head.txt)).

## Correções aplicadas em 2026-12-05

1. Limpeza: 14 workflows experimentais removidos, histórico arquivado, licença, variáveis não inicializadas.
2. Constantes log10 K convertidas para ln K e posto numérico da pseudoinversa (12 modos para 9 reações corrigido); eletroneutralidade exigida na convergência do solver reativo (NaHCO3 caso 23); reinício do SLSQP após parada por arredondamento (NaHCO3 minG, `nlopt_status=-4` eliminado).
3. Política física de parada dos flashes de Pabsch promovida à biblioteca (249/249 condições).
4. Critério de Gibbs: `max_i |ln f_i^L − ln f_i^V| ≤ 1e-6`; resultado dos 16 testes registrado.
5. `born_term` julgado pelas derivadas analíticas.
6. Casos importados: `water_toluene_acetic_acid` (crash ao encerrar corrigido) e `water_co2_NaHCO3_expe_data`.
7. Sete baselines de não regressão (`tests/references/baseline_*.json`), não validação científica.

## Gibbs em 2026-12-19

O polimento de Newton pós-SLSQP levou os 422 pontos das séries integradas e históricas ao limite de isofugacidade de `1e-6`. A maior parte das 25 divergências históricas em `beta` e `max_abs_delta` é compatível com a parada do SLSQP antes da isofugacidade; três pontos (NaCl caso 17, NaNO3 caso 1, Mg(NO3)2 caso 3) já atendiam ao critério de 1e-6 antes do polimento e continuaram divergindo em `max_abs_delta`, de modo que a causa não está estabelecida para todos os pontos. As cinco referências afetadas foram regeneradas, com as métricas originais preservadas em `legacy_metrics`. [Evidência por ponto](docs/evidence/phase10/gibbs-historical-regeneration.md).

## Água–CO₂ em 2026-12-20

O polimento reativo aprovou os 37 pontos de `water_co2_minG` para ambos os modelos iônicos. A validação cruzada com `water_co2` registrou máximo |ΔpH| de 1,004e-8 em DebyeHuckelOnly e 2,048e-9 em DebyeHuckelBorn. A referência de pH minG foi regenerada com os pontos polidos do modelo padrão DebyeHuckelOnly, preservando `legacy_metrics` e as tolerâncias originais. O modelo padrão de Newton continua DebyeHuckelBorn. Os dois CTests sem sal e os três CTests de polimento passaram. [Evidência por ponto e reprodução](docs/evidence/phase10/water-co2-minG-crossval.md).

Em `water_co2_NaHCO3_minG`, a inclusão do termo de Na+ no Gibbs e o polimento reativo analítico com Na fixo resolveram os resíduos nos 29 pontos. Os máximos finais de |lnQ − lnK| e |ln(fL/fV)| foram 9,682e-10 e 9,662e-10. Todos os códigos NLopt foram positivos (25 com status 3, 4 com status 4). A validação cruzada DebyeHuckelBorn com `water_co2_NaHCO3` obteve máximo |ΔpH| = 9,120e-10 e máxima diferença de fração molar = 9,467e-11. A referência minG foi regenerada após essa aprovação, preservando `legacy_metrics` e as tolerâncias originais. O verificador do CTest exige que o resumo final (mols, frações, molalidades, pH e G = R·T·G/RT_raw) corresponda ao estado polido reportado, e a regeneração da referência recusa G divergente; `tests/check_water_co2_NaHCO3_minG_tamper.py` confirmou a rejeição de mols trocados, G adulterado, alimentação duplicada e status NLopt −1, 0 e −4 sem polimento validado. Os 41 CTests do filtro `water_co2|polish|gibbs|pabsch` passaram (41/41) no build Release `-O3`, com zero novos warnings nas unidades verificadas. [Log](docs/evidence/phase10/ctest-water-co2-NaHCO3-minG.txt). [Evidência por ponto e reprodução](docs/evidence/phase10/water-co2-NaHCO3-minG-crossval.md).

## Limitações remanescentes

* Sem análise de estabilidade global (TPD).

## Acesso

Em 2026-12-06 foi enviado convite a `plclage` com permissão `write`. O papel `admin` pedido pelo pesquisador não pode ser atribuído a colaborador em repositório de conta pessoal (a API retorna 422 também para `maintain`); obter `admin` exige transferir a propriedade do repositório ou movê-lo para uma organização, ações que não foram executadas por alterarem acesso além do convite.

## Pendências do destinatário

Ver a seção 10 do [relatório final](docs/relatorio-final.md).
