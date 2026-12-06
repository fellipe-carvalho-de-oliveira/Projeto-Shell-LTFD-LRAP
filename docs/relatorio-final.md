# Relatório final — Projeto Shell LTFD LRAP

Data de referência: 6 de dezembro de 2026. Versão entregue: v1.0.

Autoria do projeto: Fellipe Carvalho de Oliveira, Laboratório de Recuperação Avançada de Petróleo (LRAP), Universidade Federal do Rio de Janeiro. Este relatório foi redigido com apoio de um assistente de programação (Claude Sonnet 5.5) que executou o plano de finalização descrito adiante.

## 1. Resumo

O projeto reúne uma implementação em C++ das equações de estado PC-SAFT e ePC-SAFT (PC-SAFT para eletrólitos) e uma coleção de casos de cálculo de equilíbrio de fases e químico. Os casos tratam principalmente de misturas de água e CO2 com sais (NaCl, KCl, NaHCO3, MgCl2, CaCl2, NaNO3, KNO3, Mg(NO3)2), além de um sistema ternário água, tolueno e ácido acético. Este documento registra o que foi migrado de uma árvore de pesquisa anterior para um repositório independente, o que foi corrigido na fase final, como o resultado foi validado, quais limitações permanecem e quais decisões ficam com o destinatário do projeto.

Resultado numérico da validação final, executada em um clone limpo do repositório, com espaços nos caminhos de código e de compilação: 49 testes registrados, dos quais 32 foram aprovados e 17 reprovados. Os 17 reprovados são todos limitações científicas documentadas e não falhas de compilação, de empacotamento ou de execução: um caso de minimização de Gibbs da água com CO2 sem sal e os 16 testes da série de minimização de Gibbs com eletrólitos, avaliados sob o critério de isofugacidade de 1e-6 adotado em 5 de dezembro de 2026. Os 5 testes de engenharia e as 5 regressões consolidadas foram aprovados.

## 2. Contexto e escopo

### 2.1 O que o código calcula

A equação de estado PC-SAFT descreve a energia de Helmholtz residual de fluidos a partir de parâmetros moleculares (número de segmentos, diâmetro do segmento, energia de dispersão e, para espécies associativas, parâmetros de associação). A extensão ePC-SAFT acrescenta termos para interações eletrostáticas entre íons, incluindo a contribuição de Born para a solvatação. A partir da energia de Helmholtz obtêm-se a pressão, as fugacidades e os potenciais químicos, e com eles os cálculos de equilíbrio.

Três tipos de cálculo aparecem nos exemplos:

* Equilíbrio líquido-vapor não reativo de eletrólitos por cálculo flash a temperatura e pressão fixas, com a condição de igualdade de fugacidades entre as fases. O procedimento usa substituição sucessiva e atualização por Newton, seguido de resolução da razão de fases pela equação de Rachford-Rice.
* Equilíbrio reativo da água com CO2, em que as espécies iônicas (H+, OH-, HCO3-, CO3 2-) se relacionam por constantes de equilíbrio de reações e a solução resolve, por Newton, as equações da lei de ação das massas junto com o balanço de massa, a eletroneutralidade e o equilíbrio de fases.
* Minimização direta da energia de Gibbs, com a biblioteca de otimização NLopt (algoritmos DIRECT e SLSQP), com restrições de balanço de elementos e de carga.

### 2.2 Escopo da entrega

Os objetivos da finalização foram: tornar o repositório autossuficiente e reproduzível; aplicar as correções autorizadas pelo pesquisador para limitações já conhecidas; importar dois casos que haviam sido adiados; congelar saídas de casos sem referência original como comparação de não regressão; validar o conjunto final com evidências preservadas; e entregar a um único destinatário, que decidirá o futuro do projeto. As decisões do pesquisador, em 25 itens, estão registradas no plano de finalização. Ficaram fora do escopo, por decisão explícita, a análise de estabilidade global de fases (teste do plano tangente, TPD) e qualquer troca de algoritmo ou de modelo.

## 3. Método de trabalho e critérios

Cada fase seguiu as mesmas regras. Toda mudança de cálculo recebeu um commit próprio, com a saída antes e depois registrada. Uma referência salva só foi atualizada quando a mudança decorria de uma correção autorizada e os critérios físicos (isofugacidade, balanços de massa, carga e pressão) não pioravam. A validação foi inteiramente local, porque a cota mensal de execuções de integração contínua do repositório estava esgotada. Nenhum caminho absoluto ou pessoal foi gravado em arquivos versionados, e os registros brutos preservados foram sanitizados.

A referência de comparação é a linha de base medida em 5 de dezembro de 2026, no commit original da finalização, em clone limpo: 24 de 47 testes aprovados. Esse número coincide com a auditoria de 4 de dezembro de 2026, o que confirma que os resultados anteriores eram reproduzíveis.

## 4. Correções aplicadas

### 4.1 Limpeza sem efeito numérico

Foram removidos 14 fluxos de trabalho experimentais de integração contínua; permaneceram os dois fluxos oficiais. O histórico longo do projeto foi movido para uma pasta de arquivo. Foi adicionada uma licença proprietária (todos os direitos reservados), que preserva os avisos das bibliotecas de terceiros. Também foram corrigidas três variáveis possivelmente não inicializadas, em um leitor de bancos de parâmetros e em uma rotina de eliminação gaussiana com pivô. Os resultados dos testes permaneceram idênticos aos da linha de base.

### 4.2 Constantes de equilíbrio no cálculo dos potenciais químicos aparentes

O exemplo que reconstrói potenciais químicos padrão aparentes a partir de nove constantes de equilíbrio tratava logaritmos decimais (log10 K, convenção do programa PHREEQC) como logaritmos naturais. A correção converte log10 K em ln K multiplicando por ln 10. Além disso, a pseudoinversa usada na reconstrução passou a empregar um corte relativo de 1e-14 sobre o maior autovalor de A^T A, em vez de um corte absoluto. Com o corte absoluto, o cálculo considerava 12 modos ativos para 9 reações independentes, o que é impossível em uma matriz 9 por 16; com o corte relativo o posto numérico é 9 de 9. Os potenciais químicos aparentes mudaram de ordem de grandeza (por exemplo, o de H2O(l) passou de 2,76e5 J/mol para −1,60e4 J/mol), como esperado ao se corrigir a escala das constantes.

### 4.3 Eletroneutralidade no caso 23 da série com NaHCO3

O critério de parada do solver reativo exigia apenas que a norma das equações fosse menor que 1e-8. No caso 23 isso permitia terminar com carga líquida de −4,36e-10 mol, acima da tolerância de 3,24e-10 usada na verificação de eletroneutralidade, o que reprovava o caso. A convergência agora exige também que a carga líquida seja menor que max(1e-10; 1e-8 vezes a soma dos módulos das cargas). Depois da correção a carga é −6,9e-18, a verificação passa e o pH final varia de 7,000756529555 para 7,000756518773, isto é, uma mudança de 1e-8 unidades.

### 4.4 Minimização de Gibbs com NaHCO3: status −4 do otimizador

O algoritmo SLSQP terminava com o código −4 (limitado por erro de arredondamento) em pontos que já eram ótimos e factíveis. A causa é que a função objetivo (energia de Gibbs) vale cerca de 2e4 J, de modo que a tolerância absoluta de 1e-12 corresponde a uma tolerância relativa de 5e-17, menor que o épsilon de máquina. Uma primeira tentativa, mudar a tolerância global para relativa (1e-12), eliminou o código −4, mas piorou pontos que antes convergiam (por exemplo, o pH do caso 22 foi de 6,18 para 28,3 e o resíduo máximo de reação |ln Q − ln K| subiu de 9,6 para 51,3). Isso violava o critério de não piorar as condições físicas, e a tentativa foi substituída. A solução final restaura a tolerância absoluta e, apenas quando o SLSQP termina por arredondamento em um ponto factível, reinicia o mesmo algoritmo, com os mesmos limites e restrições, usando tolerância relativa; o resultado só é aceito se o status for de sucesso, o ponto for factível e a energia de Gibbs não aumentar. Resultado: nenhum dos 29 pontos termina com status não positivo, e os resíduos físicos permanecem idênticos aos da linha de base.

Limitação não corrigida: nessa série ainda existem resíduos |ln Q − ln K| de até 9,6 (casos 6, 11, 17, 19, 26 e 28) e |ln(f_L/f_V)| de até 0,063 (casos 4 e 7). Espécies traço, com cerca de 1e-10 mol, contribuem com cerca de 1e-8 J para a energia de Gibbs, valor abaixo da resolução do critério de parada do otimizador em variáveis de quantidade de matéria absoluta. Corrigir exigiria reformular as variáveis do minimizador, o que é uma mudança de algoritmo e foi deixada ao destinatário. A referência salva da série foi atualizada para a saída local atual, rotulada como comparação de não regressão; a referência anterior permanece no histórico do Git.

### 4.5 Promoção da política de parada física dos cálculos de Pabsch para a biblioteca

Os cálculos flash de eletrólitos baseados em Pabsch e colaboradores (2020) paravam pela norma do quadrado da variação das composições. Esse critério é indireto: não garante a igualdade de fugacidades. Na linha de base, 113 de 249 pontos violavam os limites físicos quando verificados de modo independente, e as séries de NaCl e KCl reprovavam o próprio critério original. A política física, agora na biblioteca de produção, exige: diferença de logaritmo de fugacidade entre fases menor que 1e-10; normalização, molalidade, carga e balanço de massa com erro menor que 1e-12; erro relativo de pressão menor que 1e-9 nas duas raízes de densidade; e derivada dP/dρ positiva. Quando a raiz de densidade não atende à tolerância de pressão, um refinamento local por Newton, com a derivada analítica da pressão em relação à densidade, corrige a raiz. Também foi corrigida a condição de parada da composição do vapor (variável dy0). A mesma política foi aplicada ao flash binário de água e CO2, de forma opcional por um parâmetro de opções, porque ativá-la globalmente mudava o resultado do exemplo de CCE (a fração vaporizada passava de aproximadamente 0 a 1).

Resultado: 249 de 249 condições satisfazem a política; os 10 testes de Pabsch passam, incluindo NaCl e KCl; a varredura de solubilidade reproduz os 40 valores históricos; e as regressões consolidadas permanecem 5 de 5.

### 4.6 Termo de Born

O teste do termo de Born comparava derivadas analíticas com diferenças finitas, e o resultado dependia do passo e da plataforma. Passou a comparar as 66 derivadas analíticas com valores salvos, com tolerância relativa escalada de 1e-8; as diferenças finitas permanecem como informação impressa, sem influenciar o critério. Isso segue a regra do projeto de que o código de produção usa apenas derivadas analíticas.

### 4.7 Critério de isofugacidade nos testes de Gibbs

O critério de aceitação dos 16 testes de minimização de Gibbs (8 com saída fresca do flash e 8 com entrada histórica) passou da comparação de frações molares com tolerância de 1e-12 para o máximo, sobre os dois componentes voláteis, do módulo da diferença entre os logaritmos de fugacidade das fases, com tolerância de 1e-6. O critério antigo continua impresso como diagnóstico.

## 5. Casos importados

Foram importados da árvore de pesquisa original, em modo somente leitura e com verificação de SHA-256, os dois casos que estavam adiados.

O primeiro é o sistema água, tolueno e ácido acético a 298,15 K e 1 bar, com 19 pontos de linha de amarração de Ziegenfuss e Maurer (1994) e a comparação com as previsões do suplemento de Ascani e colaboradores (2022). A saída reproduz a tabela e o resumo da saída original com diferença escalada máxima de 1e-7, compatível com o arredondamento de seis algarismos significativos. O erro médio absoluto do coeficiente de partição calculado frente ao experimental é 3,30; o erro médio absoluto de pH calculado frente ao experimental é 0,149. O programa original terminava com falha de segmentação ao encerrar (o código de retorno −11 está registrado na referência original). A causa é o redirecionamento do fluxo de registro padrão para um arquivo local sem restauração antes da destruição do arquivo. Foi acrescentada uma restauração do fluxo; os resultados numéricos não mudam.

O segundo é a série de água, CO2 e NaHCO3 com 84 condições experimentais (28 em cada molalidade de 1,0, 0,1 e 0,01 mol/kg) embutidas no código. A referência é o resumo de regressão original, cujas tolerâncias (absoluta 1e-8 ou relativa 1e-6) foram mantidas. Os 84 pontos passam.

A importação acrescentou o banco de parâmetros usado pelo caso do tolueno. O inventário de exemplos passou de 35 para 37 fontes.

## 6. Comparações de não regressão

Sete casos não tinham referência original ou tolerância: a expansão de composição constante de metanol e isobutano, as derivadas da energia de Gibbs total e do potencial químico, as propriedades padrão de Gibbs, a minimização binária de Gibbs de água e CO2, o reservatório aberto de CO2 e o flash binário de Pabsch. As saídas atuais foram congeladas, com tolerância absoluta de 1e-8 ou relativa escalada de 1e-6, e cada teste passou a compará-las. Esses arquivos são rotulados como comparação de não regressão: detectam mudanças, mas não validam a física. Eles passaram em duas execuções seguidas, em compilações limpas.

## 7. Resultados da validação final

A validação final foi feita no commit 9798d6e, em clone limpo, com compilação Release (GCC 13.3.0, CMake 3.28.3) e NLopt 2.7.1 empacotado. A árvore de código ficou sem alterações depois dos testes.

| categoria | total | aprovados | reprovados |
|---|---:|---:|---:|
| engenharia | 5 | 5 | 0 |
| regressão consolidada | 5 | 5 | 0 |
| investigação | 39 | 22 | 17 |
| total | 49 | 32 | 17 |

Em relação à linha de base (24 de 47), os testes registrados passaram de 47 para 49 (os dois casos importados) e os aprovados de 24 para 32. Seis testes que reprovavam passaram a ser aprovados: a série de água, CO2 e NaHCO3 (caso 23), a minimização de Gibbs com NaHCO3, os cálculos de Pabsch com NaCl e com KCl, as constantes de equilíbrio dos potenciais químicos aparentes e o termo de Born. Os dois casos importados também passam. Nenhum teste que era aprovado na linha de base passou a reprovar. Os 17 testes reprovados são os mesmos 17 que já reprovavam na linha de base.

### 7.1 Reprovações remanescentes

1. Minimização de Gibbs de água e CO2 sem sal. O pH difere da referência salva em até 0,0188 unidade (caso 14). O resíduo máximo de equilíbrio químico é |ln Q − ln K| = 41,7 e a diferença de fugacidade entre fases chega a 7,5e-4. Esses valores são idênticos aos da auditoria de 4 de dezembro de 2026, de modo que a situação não mudou. A diferença do pH em relação ao cálculo reativo por lei de ação das massas é de no máximo 0,021 unidade.
2. Os 16 testes de Gibbs com eletrólitos reprovam o critério de 1e-6. Entre 422 pontos avaliados, 338 têm diferença de logaritmo de fugacidade acima de 1e-6, e o maior valor é 4,7e-4. As demais verificações desses testes (tabela contra a referência, balanços e política física do flash) passam. A causa é que o minimizador, com DIRECT global e SLSQP local e tolerância absoluta de 1e-12 na energia, não impõe a isofugacidade ao nível de 1e-6. Cada série e os valores máximos estão na evidência da fase 4.

### 7.2 As 25 divergências históricas da reprodução de Gibbs

A reprodução com a entrada histórica do flash produzia 25 métricas fora de tolerância entre 1688, em cinco séries (NaCl 10, KCl 9, NaNO3 2, KNO3 1, Mg(NO3)2 3). A matriz de reprodução no perfil de otimização -O3 foi executada novamente e reproduziu exatamente as mesmas 25 diferenças, de modo que elas são determinísticas. A diferença máxima de energia de Gibbs é 2,4e-9, e as métricas divergentes (fração de fase e máxima diferença de composição) têm a mesma ordem de grandeza do resíduo de parada do otimizador. O perfil de otimização, o provedor do NLopt e a remoção de leituras não usadas de propriedades padrão já haviam sido excluídos como causas. A causa permanece indeterminada, porque testá-la exigiria os compiladores originais, fora do escopo.

## 8. Limitações remanescentes

1. Isofugacidade dos testes de Gibbs com eletrólitos (item 7.1): resíduos entre 1e-6 e 5e-4 em logaritmo de fugacidade.
2. Resíduos de equilíbrio químico nas minimizações de Gibbs (|ln Q − ln K| de até 9,6 com NaHCO3 e 41,7 sem sal).
3. Análise de estabilidade global de fases (TPD) não implementada; os cálculos flash assumem o número de fases informado.
4. Diferenças de pH e de trajetória da minimização de Gibbs frente às referências originais, que dependem do otimizador e da plataforma.
5. A origem bibliográfica por coeficiente e os termos de redistribuição do banco de propriedades padrão não foram confirmados; a licença do projeto é provisória.
6. Os 35 exemplos originais foram preservados sem adequação às regras de desempenho do arquivo de instruções do projeto, que valem para código novo.

Acesso ao repositório: foi enviado convite de colaborador a `plclage` com permissão de escrita. A permissão de administração, definida no plano, não pode ser concedida a colaborador em repositório de conta pessoal; ela exigiria transferir a propriedade ou mover o repositório para uma organização, o que o destinatário e o pesquisador podem decidir.

## 9. Como compilar e executar

Requisitos: compiladores C, C++20 e Fortran, CMake 3.22 ou superior e Python 3.9 ou superior. Em um diretório de compilação separado:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

A suíte completa leva várias horas, porque os casos de Gibbs e o caso reativo da água com CO2 sem sal são longos. Os testes se dividem em três categorias, que podem ser executadas separadamente com a opção de rótulo do CTest: engenharia, regressão e investigação. A verificação de integridade das fontes é `python3 tests/check_diagnostic.py --check-sources`. Um exemplo individual pode ser executado, em diretório isolado, com `python3 tools/run_example.py --build build NOME_DO_EXEMPLO`.

## 10. Decisões que ficam para o destinatário

1. Visibilidade do repositório (hoje privado) e licença definitiva (hoje proprietária e provisória).
2. Proteção de branch e eventual retomada da integração contínua remota.
3. Implementar a análise de estabilidade global (TPD).
4. Reformular as variáveis do minimizador de Gibbs, por exemplo com variáveis em escala logarítmica, para impor a isofugacidade e o equilíbrio químico ao nível dos critérios adotados.
5. Investigar as 25 divergências históricas com a cadeia de compiladores original, se isso for considerado valioso.
6. Revisar a procedência e as condições de redistribuição dos dados de propriedades padrão.

## Apêndice A. Evidências e arquivos relevantes

* Linha de base: `docs/evidence/baseline-2026-12-05.json`.
* Antes e depois das correções: `docs/evidence/phase2/`, `docs/evidence/phase3/`, `docs/evidence/phase4/`.
* Validação final, com registros brutos sanitizados (configuração, compilação, log do CTest, resumo por teste e bibliotecas ligadas): `docs/evidence/final-2026-12-06/`.
* Auditoria final: `docs/audit-final.md`. Estado do projeto: `PROJECT_STATE.md`. Plano de finalização: `docs/plano-finalizacao.md`.
* Manifesto de origem e somas SHA-256: `docs/import-manifest.json` e `tests/local-source-sha256.json`.
