# Investigação de regressão de Born — 2026-12-02

## Evidência verificável

- Revisão executada: `c2c31eb81d7e2a6bf06451fdb8db33e57dad1c3e`.
- [GitHub Actions 46903214661](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46903214661), job 143538208145, concluído com falha de regressão de Born; hashes de 27 arquivos aprovados; kij(T) e derivadas eletrolíticas aprovados.
- O relatório completo foi exposto pelo comparador. O programa executou e registrou 66 comparações no estado T=298 K, P=101325 Pa, x=(0,25;0,25;0,25;0,25), rho=40466,42055596 mol/m³.
- As métricas agregadas reproduzem exatamente as duas execuções remotas anteriores. A referência local corrente permanece diferente no máximo absoluto e seu rótulo.

## Análise numérica

| Grandeza | Analítica | Diferença finita | Erro escalado do relatório |
| --- | ---: | ---: | ---: |
| Px[0] | -1,657968908257e6 | -1,657968601365e6 | 1,851011179181e-7 |
| Px[1] | 6,531222615723e8 | 6,531222612638e8 | 4,724502295053e-10 |
| PDD | 1,902009983324 | 1,902087445695 | 4,072492639848e-5 |
| dlnphi_dT[2] | -12,87125457050 | -12,87210272166 | 6,589064597228e-5 |

O erro escalado do diagnóstico usa max(1, |analítico|, |numérico|), e portanto não é o erro relativo convencional para valores inferiores a 1. O comparador de regressão verifica a correspondência entre métricas locais e remotas; não impõe diretamente suas tolerâncias a cada derivada. Não confundir esses critérios. Das 66 linhas de comparação reconhecidas, 20 apresentam erro escalado acima de 1e-6 (descrição, não um novo critério de aprovação).

Na varredura do modelo Born, PDDD numérico varia de 5,375850682594 (h_rho/rho=1e-7) a 2,572403844092e-4 (1e-5); valor analítico 2,532147843180e-4. PTT numérico se aproxima do analítico 64,71307061631 à medida que o passo cresce de 0,001 a 0,1 K. Evidência clara de sensibilidade ao passo e cancelamento numérico nessas diferenças finitas, mas não prova que essa seja a única causa da divergência PC/GitHub. As discrepâncias em dlnphi_dT têm sinal e magnitude semelhantes para os quatro componentes; a varredura existente não testa essa derivada especificamente. Os erros máximos não demonstram equivalência das derivadas analíticas entre ambientes.

## Riscos existentes

- Avisos GCC: reading.cpp:147 (test e n_param possivelmente não inicializados; ramo default do switch não os atribui); math_algorithms.cpp:119 (imax possivelmente não inicializado; matrizes singulares/não finitas podem prejudicar seleção do pivô). Não se confirmou que esses caminhos tenham sido percorridos no caso Born. Não alterar fontes ou tolerâncias sem autorização.
- Não foi possível obter o relatório local completo, Makefile original, ambiente e revisão que geraram a referência local. A comparação linha a linha entre PC e GitHub continua bloqueada.
- Os fontes candidatos que ainda não estão no GitHub devem ser obtidos da árvore original em modo somente leitura. Não reconstruir fontes a partir de descrições nem introduzir substituições silenciosas.

## Triagem de dependências externas

- ODRPACK: [Netlib](https://netlib.org/odrpack/) disponibiliza a versão 2.01 e distingue d_odr.f, d_lpkbls.f e d_mprec0.f. [Instruções originais](https://netlib.org/odrpack/readme) descrevem adaptação das constantes dependentes da máquina e a origem LINPACK/BLAS. [NIST](https://www.nist.gov/itl/math/software) identifica o pacote. Há evidência de distribuição pública do upstream; verificar os cabeçalhos, alterações locais e wrappers (inclusive odrfit.f) antes de importar. Não extrapolar os termos da distribuição original às modificações locais.
- DIRECT: nomes de arquivos correspondem à implementação incluída no NLopt ([CMake upstream](https://github.com/stevengj/nlopt/blob/master/CMakeLists.txt), [licenciamento](https://nlopt.readthedocs.io/en/latest/NLopt_License_and_Copyright/)). Comparar os arquivos locais, AUTHORS e COPYING; não substituir pela versão atual sem verificar equivalência e obter autorização caso a alteração afete cálculos.
- Quadratura: a literatura descreve AUTOQUAD (Lage, 1992), por exemplo [artigo sobre quadratura](https://new.scielo.br/j/bjce/a/gWRmdBknVm3ycJZ37tGMCcx/?lang=en). Isso não constitui licença ou autorização para redistribuir o código local. Manter bloqueada até evidência de direitos.
- Dados de terceiros e licença do código próprio: permanecem pendentes. Manter casos adiados e repositório privado.

## Retomada

Obter acesso somente leitura à origem, incluindo o relatório de Born e os arquivos do manifesto candidatos aprovados sob condição. Verificar correspondência dos hashes, metadados de compilação e referências antes de migrar. Priorizar diagnósticos independentes de dependências não liberadas. Não publicar materiais excluídos. Manter a falha explícita e preservar as tolerâncias.
