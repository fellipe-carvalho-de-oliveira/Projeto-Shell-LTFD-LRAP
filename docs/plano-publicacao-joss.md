# Plano de publicação aberta e submissão ao JOSS

Criado em 2026-12-21. Decisões do pesquisador registradas nesta data. Este plano substitui, para a publicação, as restrições de visibilidade do [plano de finalização](plano-finalizacao.md).

## 1. Situação em 2026-12-21 (registro inicial, anterior às Fases A–D)

Estado atual em [PROJECT_STATE.md](../PROJECT_STATE.md).

- Repositório **privado**; `main` em `49ebed1`; `ctest` 53/53 (Release).
- Licença BSD 3-Clause; avisos de terceiros em [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md).
- `paper.md` e `paper.bib` redigidos no formato JOSS (Markdown obrigatório; PDF gerado pelo Inara/ConTeXt, não por LaTeX). Declaração de IA cita Claude Opus 5.5 e 5.6 (Claude Code), GPT-6.2-sol (OpenAI Codex) e Claude Sonnet 5.5 (GitHub Copilot).
- `databases/pcsaft/standardProps.yaml` (dados CC BY-NC-ND de Leal et al. 2024) deixou de ser distribuído; o usuário prepara o arquivo localmente ([USAGE](USAGE.md#external-standard-state-data)). Testes dependentes viram SKIPPED sem o arquivo.
- Histórico reescrito em 2026-12-21 (`git filter-repo`) para remover `standardProps.yaml` de todos os commits; force push de `main` e da tag `v1.0`; hashes citados nos documentos atualizados. Clones anteriores a essa data precisam ser refeitos.
- Rotinas AUTOQUAD de Paulo L. C. Lage autorizadas sob BSD-3 pelo autor (2026-12-21).
- Auditoria das rotinas Fortran de `Utilities/ortho_poly_routines/`: [evidência](evidence/licensing/audit-fortran-ortho-poly-2026-12-21.md). ORTHPOL (`dcheb.f`, `dgauss.f`, `drecur.f`) está sob licença ACM não comercial, incompatível com BSD-3/OSI; `d1mach.f`, `ErrMsg.f` e `imtql2.for` têm licença não confirmada. Só `dgauss.f` é chamado.

## 2. Requisitos do JOSS que guiam o plano

- Repositório público há **mais de seis meses** antes da submissão, com histórico iterativo (releases, issues, PRs); despejo de commits é recusado. Desenvolvimento privado não conta.
- Licença aprovada pela OSI; todo código incluído precisa poder ser redistribuído.
- Declaração de uso de IA com ferramentas e versões.

## 3. Fases

### Fase A — Substituir ORTHPOL e remover Fortran de terceiros (delegar) — CONCLUÍDA 2026-12-21 (ctest 54/54)

Executar via skill `delegar`, nível `dificil` (algoritmo numérico), com revisão delegada antes de aplicar. Tarefa:

1. Implementar em C++ (seguindo `AGENTS.md`) o método de Golub–Welsch (1969) para nós e pesos gaussianos a partir dos coeficientes de recorrência α_k, β_k: QL implícito com deslocamentos na matriz de Jacobi simétrica tridiagonal, acompanhando só a primeira componente dos autovetores (memória O(n)); pesos w_k = β_0 · v_{1k}². Escrever a partir da literatura (Golub & Welsch 1969, Math. Comp. 23:221–230; Gautschi 2004, *Orthogonal Polynomials: Computation and Approximation*), **sem transcrever** `dgauss.f`, `imtql2.for` ou código ORTHPOL/EISPACK. Saída ordenada; código de erro em vez de exceção; sem alocação no laço.
2. Antes de trocar, gerar uma referência com o `dgauss.f` atual (nós e pesos para os casos usados pelo projeto e para regras conhecidas) e comparar com a nova rotina; registrar a diferença máxima em `docs/evidence/`.
3. Trocar a chamada `dgauss_` em `Gauss-Christoffel.c:238` pela nova rotina, mantendo a interface pública de `Gauss-Christoffel.h` exceto as declarações Fortran removidas.
4. Remover `dcheb.f`, `dgauss.f`, `drecur.f`, `d1mach.f`, `ErrMsg.f`, `imtql2.for` do repositório e do `CMakeLists.txt` (~62–72). Verificar que nada mais os referencia. O compilador Fortran continua necessário por causa do ODRPACK.
5. Adicionar CTest próprio da quadratura: Gauss–Legendre e Gauss–Hermite (valores tabelados), nós ordenados, pesos positivos, reprodução dos momentos até grau 2n−1, entradas inválidas (β ≤ 0, n = 0).
6. Atualizar `THIRD_PARTY_NOTICES.md` (remover a linha ORTHPOL/SBDART/EISPACK e manter só AUTOQUAD de Lage), `tests/local-source-sha256.json` (via `tools/update_source_hash.py`), `docs/import-manifest.json`, `docs/API.md` e, se citado, `paper.md`.

Critério de aceite: build Release sem novos warnings; diferença nova × antiga em nós/pesos no nível de arredondamento (registrar valor); `ctest` completo 53/53 + novo teste; `grep` sem referências aos seis arquivos.

### Fase B — Pendências do autor (pesquisador) — CONCLUÍDA 2026-12-22

- [x] ORCID, ROR da afiliação, financiamento/identificador do projeto em `paper.md` (2026-12-22).
- [x] DOI do relatório Kraft (1988) em `paper.bib`: nenhum encontrado em Crossref, DataCite ou catálogos (2026-12-22).
- [x] Comprovante da autorização de Paulo Lage guardado fora do repositório (confirmado pelo pesquisador em 2026-12-22).
- [x] Lista de ferramentas de IA da declaração conferida e fechada; correções feitas com IA revisadas (confirmado pelo pesquisador em 2026-12-22).

### Fase C — Segunda reescrita do histórico — CONCLUÍDA 2026-12-21 (seis Fortran removidos de todos os commits; e-mails trocados pelo noreply do GitHub; backups `pre-rewrite-2-2026-12-21.bundle` e `commit-map-2-2026-12-21.txt`)

Remover de todos os commits os seis arquivos Fortran da Fase A, com o mesmo procedimento de 2026-12-21:

1. `git bundle create <fora do repo>/pre-rewrite-<data>.bundle --all` e verificar.
2. Clone novo (`git clone --no-local`), buscar tags, `git filter-repo --invert-paths --path Utilities/ortho_poly_routines/dcheb.f ...` (os seis caminhos) e, no mesmo passo, `--mailmap <fora do repo>/mailmap-fase-c.txt` para trocar os e-mails pessoais de autor, committer e tagger pelo `noreply` do GitHub (decisão do pesquisador, 2026-12-21). Conferir depois com `git log --all --format='%ae %ce'` e `git for-each-ref refs/tags --format='%(taggeremail)'`.
3. Conferir: nenhum commit contém os arquivos; árvore final idêntica à `main` antes da reescrita.
4. Force push de `main` e das tags; sincronizar o repositório local (`fetch --force`, `reset --hard origin/main`, `reflog expire`, `gc --prune=now`).
5. Atualizar hashes citados em documentos com o `commit-map` (guardar cópia fora do repo), renomear arquivos com hash no nome, atualizar `tests/local-source-sha256.json`, rodar `ctest` completo e registrar a evidência.

Backups da primeira reescrita: `~/GoogleDrive/Downloads/ltfd-private-data/` (`pre-rewrite-2026-12-21.bundle`, `commit-map-2026-12-21.txt`, `standardProps.yaml`).

### Fase D — Tornar público — CONCLUÍDA 2026-12-21 (repositório público, release `v1.1.0`, issues #1 TPD e #2 validação dos casos estruturais). **Prazo JOSS de seis meses conta a partir de 2026-12-21: submissão possível a partir de 2027-06-22.**

1. Confirmar Fases A–C concluídas e `git log --all` sem material restrito.
2. Tornar o repositório público; avisar colaboradores para clonar de novo.
3. Criar release **`v1.1.0`** (já existe a tag `v1.0`; não usar `v0.1.0`), com notas de versão.
4. Ativar issues; abrir issues para as limitações conhecidas (TPD, validação científica dos 7 casos estruturais, etc.).

### Fase E — Desenvolvimento aberto (≥ 6 meses)

- Trabalho por PRs (mesmo solo), commits regulares e espaçados, releases periódicas.
- Registrar uso do software por terceiros, se houver.

### Fase F — Submissão ao JOSS

- A partir de 2027-06-22 (seis meses após a Fase D, concluída em 2026-12-21).
- Atualizar `paper.md` (impacto, histórico, declaração de IA), gerar o PDF com o Inara ou pela GitHub Action do JOSS e submeter.

## 4. Regras

- Execução de código via skill `delegar`; diffs grandes passam por revisão delegada; evidência de `ctest` antes de cada commit.
- Ações irreversíveis ou externas (reescrita de histórico, tornar público, submissão) só com confirmação explícita no momento.
