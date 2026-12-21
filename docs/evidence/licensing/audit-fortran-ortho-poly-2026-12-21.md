# Auditoria de licenças — rotinas Fortran de `Utilities/ortho_poly_routines/` (2026-12-21)

Síntese da auditoria somente leitura feita por agente em 2026-12-21. O relatório completo foi entregue na sessão de trabalho e está resumido aqui com as conclusões, as fontes e as decisões tomadas. Esta é uma análise técnica e documental, não um parecer jurídico.

## Conclusões por arquivo

| Arquivo | Origem | Relação com o original | Licença | Compatível com BSD-3 público? | Confiança |
|---|---|---|---|---|---|
| `dcheb.f` | ORTHPOL, W. Gautschi, ACM TOMS Algorithm 726 (1994) | Idêntico byte a byte ao módulo da Netlib | ACM Software License Agreement (uso não comercial) | Não | Muito alta (origem), alta (licença) |
| `dgauss.f` | ORTHPOL, idem | Idêntico byte a byte | ACM Software License Agreement | Não | Muito alta / alta |
| `drecur.f` | ORTHPOL, idem | Só um comentário alterado (linha 149) | ACM Software License Agreement | Não | Muito alta / alta |
| `d1mach.f` | Linhagem PORT/SLATEC, via SBDART/DISORT (cabeçalho RCS de 2000-07-13) | Versão abreviada e modificada; `d1mach(5)` devolve ln 2 em vez de log10 2 | Licença histórica não confirmada; SBDART atual é GPLv3 | Não confirmado | Baixa (licença) |
| `ErrMsg.f` | DISORT `ErrPack.f` rev. 2.1 (2000-03-27), provavelmente via SBDART | Corpo praticamente literal | Licença histórica não confirmada | Não confirmado | Baixa (licença) |
| `imtql2.for` | EISPACK IMTQL2 | Modernização sintática; `pythag` trocado por `dsqrt(x*x+y*y)` (risco de overflow) | Original em domínio público; autoria das modificações desconhecida | Não confirmado | Baixa (modificações) |

## Fontes principais

- Gautschi, W. (1994). Algorithm 726: ORTHPOL — a package of routines for generating orthogonal polynomials and Gauss-type quadrature rules. ACM Transactions on Mathematical Software, 20(1), 21–62. Distribuições comparadas: Netlib (`netlib.org/toms/726`) e CALGO (`calgo.acm.org`).
- CALGO: "Use of ACM Algorithms is subject to the ACM Software Copyright and License Agreement". Texto do contrato (reprodução ScanCode `LicenseRef-scancode-acm-sla`, categoria Non-Commercial): "solely for academic, research and other similar noncommercial uses"; "Any User wishing to make a commercial use of the Software must contact ACM". A página oficial da ACM ficou bloqueada durante a auditoria.
- SLATEC: "The Library is in the public domain". PORT3: "In general, contents of the PORT3 library are available by license". SBDART (repositório atual): GPLv3.
- EISPACK: "EISPACK/2 is in the public domain, and there are no restrictions on its distribution" (anais de Software Standards in Chemistry, 1979).
- JOSS: "There should be an OSI approved license included in the repository"; Open Source Definition §6 proíbe restrição de campo de uso (inclui uso comercial).

## Uso efetivo no projeto (análise estática)

- `CMakeLists.txt` (bloco ~62–72) compila os seis arquivos.
- Única chamada efetiva: `dgauss_` em `Utilities/ortho_poly_routines/Gauss-Christoffel.c:238`.
- `dcheb.f` e `drecur.f` só aparecem declarados em `Gauss-Christoffel.h`; dependem de `d1mach.f` → `ErrMsg.f`. `imtql2.for` não é chamado (só em comentário). `dgauss.f` não chama `imtql2.for`.

## Decisão (2026-12-21, pesquisador)

Remover os seis arquivos e substituir `dgauss.f` por implementação própria em C++ do método de Golub–Welsch (QL implícito na matriz de Jacobi, só a primeira componente dos autovetores, memória O(n)), escrita a partir da literatura, sem LAPACK e sem transcrever o código ORTHPOL. Depois, reescrever o histórico Git para remover os seis arquivos de todos os commits, imediatamente antes de tornar o repositório público. Plano: [docs/plano-publicacao-joss.md](../../plano-publicacao-joss.md).
