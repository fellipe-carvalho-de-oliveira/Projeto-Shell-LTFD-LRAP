# Plano de finalização — Projeto Shell LTFD LRAP

Data: 2026-12-05. Base: `a4d0d0c`. Este plano registra as decisões do pesquisador e a sequência de execução até a entrega. Prevalece sobre as restrições de `PROJECT_STATE.md` onde houver conflito (por exemplo, as mudanças de cálculo listadas abaixo passam a estar autorizadas).

## 1. Objetivo e destinatário

Entregar o repositório o mais rápido possível a uma pessoa que decidirá o futuro do projeto. Critério de aceite: escopo técnico concluído, correções científicas autorizadas aplicadas, limitações remanescentes documentadas com honestidade, release `v1.0` e relatório final em português.

## 2. Decisões do pesquisador (2026-12-05)

| # | Tema | Decisão |
|---|---|---|
| 1 | Critério de aceite | Técnico + governança; reprovações remanescentes documentadas |
| 2 | Prazo/destino | O mais rápido possível; destinatário único decide depois |
| 3 | Acesso | Convidar `plclage` com permissão `admin` |
| 4 | Proteção de branch | Nenhuma. Não ativar nada |
| 5 | Visibilidade | Privado; destinatário decide |
| 6 | Licença | Proprietária (todos os direitos reservados), arquivo `LICENSE` explícito |
| 7 | Terceiros/dados | Manter tudo; origem considerada pública, sem restrição |
| 8 | Casos adiados | Autorização total: importar `water_toluene_acetic_acid` e `water_co2_NaHCO3_expe_data` |
| 9 | 25 divergências Gibbs | Investigação simples e limitada; se inconclusiva, documentar como indeterminada. Não ampliar escopo |
| 10 | Critério Gibbs | Trocar `1e-12` por `1e-6` em diferença de log de fugacidade |
| 11 | Pabsch | Promover para produção (parada física + `local-polish`; política física do binário) |
| 12 | TPD/estabilidade global | Fora do escopo |
| 13 | Limitações originais | Corrigir todas |
| 14 | Avisos de não inicialização | Corrigir, provando resultados inalterados |
| 15 | `born_term` | Usar derivada analítica no critério |
| 16 | 7 casos estruturais | Congelar saídas atuais como baseline de não regressão |
| 17 | 35 exemplos vs AGENTS.md | Preservar originais; AGENTS.md só para código novo |
| 18 | CI | Validação local basta; não usar Actions |
| 19 | Workflows experimentais | Remover os 14 (manter `validate.yml` e `scientific-investigations.yml`) |
| 20 | Evidências | Validação integral no HEAD final com logs brutos preservados |
| 21 | Entrega | Tag/release `v1.0` + relatório final em português |
| 22 | `PROJECT_HISTORY.md` | Arquivar em `docs/archive/` |
| 23 | Commits | Direto na `main`, com push |
| 24 | Interrupções | Só em situação crítica (Seção 5) |
| 25 | Extras | Nenhum |

## 3. Regras de execução

- Código novo segue `AGENTS.md` (comentário acima de cada bloco novo, sem UB, `-Wall -Wextra` limpo nos arquivos alterados, derivadas analíticas, sem `std::endl`).
- Toda mudança de cálculo: registrar saída antes/depois (métricas por ponto) em `docs/evidence/`, com commit próprio e mensagem explicando o motivo.
- Referência salva só pode ser atualizada quando a mudança decorre diretamente de correção autorizada e os critérios físicos (isofugacidade, balanço, carga, pressão) não pioram. Registrar a referência antiga no histórico do Git e o diff no relatório.
- Sem caminhos absolutos/pessoais em arquivos versionados; logs brutos preservados devem ser sanitizados (substituir raízes de checkout/build por `<SRC>`/`<BUILD>`).
- Não usar GitHub Actions (cota esgotada). Toda validação é local, em clone limpo com espaços no caminho.
- Google Drive (`Programas_posdoc`) apenas leitura.

## 4. Fases

### Fase 0 — Linha de base
1. Clone limpo em caminho com espaços; build `Release`; `ctest` completo (47). Confirmar 24/47 e salvar resultado por teste em `docs/evidence/baseline-2026-12-05.json`.
2. Rodar `research/gibbs_replay/run_matrix.py` perfil `bundled-o3` e guardar `summary.json` e os `otimizacao_*.txt` (fora da árvore de fontes) para a Fase 4.

Verificação: números idênticos a `docs/evidence/ctest-validation-2026-12-04.json`.

### Fase 1 — Limpeza sem efeito numérico
1. Remover os 14 workflows experimentais de `.github/workflows/`; atualizar referências no README e docs.
2. Mover `PROJECT_HISTORY.md` para `docs/archive/PROJECT_HISTORY.md`; ajustar links.
3. Adicionar `LICENSE` proprietário (todos os direitos reservados, Fellipe Carvalho de Oliveira / LRAP-UFRJ), preservando os avisos de terceiros existentes.
4. Corrigir não inicialização em `reading.cpp:147` (`test`, `n_param`) e `math_algorithms.cpp:119` (`imax`) com valores seguros e tratamento explícito do ramo `default`/pivô inválido.

Verificação: `ctest` completo com resultados e métricas idênticos à Fase 0; nenhum aviso novo.

### Fase 2 — Correções das limitações originais (item 13)
Para cada uma: localizar causa, corrigir, comparar antes/depois, commit separado.
1. `chemical_potential_from_logk`: unificar convenção log10 vs ln nos 12 modos ativos.
2. `water_co2_NaHCO3` caso 23: corrigir violação de eletroneutralidade.
3. `water_co2_NaHCO3_minG`: eliminar `nlopt_status=-4` (pontos 9/20) e resíduos; revisar escala/tolerância/ponto inicial sem trocar o algoritmo. Reavaliar diferenças de pH/trajetória em `water_co2_minG` e `water_co2_NaHCO3_minG`.
4. Condição de parada da composição do vapor na substituição sucessiva (correção `dy0`): incorporada na Fase 3.

Verificação: regressões consolidadas 5/5 continuam aprovadas (ou referência atualizada conforme Seção 3); critérios físicos dos casos corrigidos satisfeitos.

### Fase 3 — Promoção Pabsch (item 11)
1. Portar para a biblioteca de produção (`PCSAFT/`) a parada física (isofugacidade, balanço, normalização, carga, pressão 1e-9) com a correção `dy0` e o refinamento `local-polish` da raiz (apenas quando o erro de pressão excede 1e-9; derivada analítica `PD`).
2. Aplicar a política física ao flash binário (Rachford-Rice com resíduo e atualização antes da aceitação).
3. Atualizar os testes Pabsch para os critérios físicos de `docs/pabsch-convergence-policy.md`; manter o comparador histórico como diagnóstico.
4. Verificar que os demais consumidores da rotina de densidade não mudam além das tolerâncias.

Verificação: 249/249 condições Pabsch aprovadas; varredura reproduz os 40 valores históricos; regressões consolidadas 5/5.

### Fase 4 — Gibbs (itens 9 e 10)
1. Critério: substituir `1e-12` por `max_i |ln f_i^α − ln f_i^β| ≤ 1e-6` nos 8 testes integrados e 8 históricos; documentar.
2. Investigação limitada das 25 divergências: (a) comparar byte a byte `otimizacao_*.txt` entre perfis; (b) localizar o primeiro ponto/iteração divergente contra a referência salva; (c) se a causa não aparecer, registrar como indeterminada. Sem containers de compiladores antigos nem novos experimentos.

Verificação: resultado dos 16 testes Gibbs registrado; divergências classificadas.

### Fase 5 — `born_term` (item 15)
Substituir o critério por diferenças finitas pela comparação com a derivada analítica; diferenças finitas ficam só como diagnóstico informativo.

Verificação: teste aprovado pelo critério analítico.

### Fase 6 — Casos adiados (item 8)
1. Importar do Drive (leitura) `water_toluene_acetic_acid` (com YAML de linhas de amarração) e `water_co2_NaHCO3_expe_data`; registrar SHA-256 em `tests/local-source-sha256.json` e no manifesto; remover `deferred_cases`.
2. Aplicar apenas ajustes de portabilidade (caminhos relativos), registrados.
3. Adicionar alvos CMake, staging em `tools/run_example.py` e CTest; se houver saída original no Drive, usá-la como referência, senão baseline estrutural (Fase 7).

Verificação: inventário 37/37 fontes; staging e `ldd` OK.

### Fase 7 — Baselines de não regressão (item 16)
Após todas as mudanças de cálculo, congelar as saídas de `cce_methanol_isobutane`, `gibbs_total_derivatives`, `chemical_potential_derivatives`, `gibbs_standard_tp`, `gibbs_binary`, `water_co2_NaHCO3_reservoir`, `pabsch_water_co2` (e dos casos da Fase 6 sem referência original) em `tests/references/`, com tolerâncias explícitas e rótulo "baseline de não regressão, não validação científica".

Verificação: os testes passam a comparar e são aprovados duas vezes seguidas em builds limpos.

### Fase 8 — Validação final e evidências (item 20)
1. Clone limpo do HEAD em caminho com espaços; integridade (`check_diagnostic.py --check-sources`, `run_example.py --check-inputs`, `check_ci_partitions.py`), build, `ctest` completo, matriz Gibbs `bundled-o3`.
2. Preservar em `docs/evidence/final-<data>/` (sanitizados): `CMakeCache.txt`, `configure.log`, `build.log`, `LastTest.log`, `summary.json`, resumo JSON por teste, `ldd`.
3. Árvore de fontes limpa após os testes.

### Fase 9 — Documentação e entrega
1. Atualizar `README.md`, `PROJECT_STATE.md` (estado final), auditoria final `docs/audit-final.md`.
2. Relatório final em português `docs/relatorio-final.md` (contexto, escopo, o que foi migrado, correções aplicadas com antes/depois, resultados de testes, limitações remanescentes, como compilar/rodar, decisões pendentes do destinatário) e PDF gerado localmente (xelatex ou LibreOffice).
3. Push na `main`; tag anotada `v1.0`; release GitHub com o PDF anexado.
4. Convidar `plclage` como colaborador `admin`.

Verificação: `gh release view v1.0` com o anexo; convite pendente/aceito listado.

## 5. Paradas críticas (únicos motivos para consultar o pesquisador)

- Drive inacessível ou arquivo dos casos adiados ausente/hash divergente do manifesto.
- Correção autorizada que piora algum critério físico ou quebra regressão consolidada sem justificativa física clara.
- Correção que exigiria trocar algoritmo/modelo (não apenas defeito localizado).
- Qualquer ação que altere visibilidade, custos, cobrança ou acesso além do convite a `plclage`.
- Perda de dados ou necessidade de reescrever histórico Git.

## 6. Pendências que ficam para o destinatário

Visibilidade pública, licença definitiva, proteção de branch, estabilidade global (TPD) e eventual retomada da CI remota.
