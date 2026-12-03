# Plano de implementação e validação PC-SAFT e ePC-SAFT

> Historical plan (2026-12-02). The unchecked items below preserve the planning snapshot, not the current completion status. Consult [PROJECT_STATE.md](../../../PROJECT_STATE.md) and [the reconciliation audit](../../audit-2026-12-03.md) for current evidence.

**Objetivo** — disponibilizar a biblioteca C++ e os exemplos aprovados e comprovar, no GitHub Actions, a correspondência com os arquivos e resultados do PC.

**Execução** — manter o repositório na conta pessoal e trabalhar em `main` com commits de avanço normal. Preparar o envio em memória. Ler a árvore de origem sem modificá-la. Compilar e executar os casos em um runner limpo do GitHub.

**Ferramentas** — CMake, CTest, GitHub Actions, C++20, NLopt e Python 3. O runner atual é Ubuntu 24.04 com GCC 13. Confirmar o uso de Fortran, Eigen e Gnuplot a partir dos alvos que precisarem deles.

**Decisões e estado** — [PROJECT_STATE.md](../../../PROJECT_STATE.md).

## Escopo de implementação

O [manifesto da inspeção](../../import-manifest.json) lista os 127 arquivos candidatos pelo caminho relativo à árvore de origem. A aprovação do recorte é condicionada às verificações de inclusão. O registro de hashes em `tests/local-source-sha256.json` identifica os arquivos que já vieram da origem.

- Núcleo PC-SAFT/ePC-SAFT e derivadas analíticas em `PCSAFT/`. Leitura e bancos selecionados em `databases/pcsaft/`.
- Equilíbrio de fases, reações, saturação, CCE, propriedades padrão e análise estatística. A inclusão dos fontes de DIRECT, ODRPACK e quadratura depende da necessidade e dos termos de redistribuição da cópia usada.
- Casos da lista abaixo, documentação própria de métodos e implementação e referências verificadas. Manter o README em inglês, refletindo apenas o que o repositório oferece.
- Preservar as exclusões de `PROJECT_STATE.md`. Para inclusões de origem incerta, registrar a pendência e pedir decisão antes do envio. Mudanças de portabilidade aprovadas ficam na cópia enviada. Não incluir caminhos absolutos fixos; resolver dependências e caminhos de entrada em relação à árvore ou ao caso, ou por configuração explícita. Caminhos absolutos derivados automaticamente do checkout são permitidos. Conferir também uma árvore em localização arbitrária com espaços. Mudanças nos cálculos e alterações de tolerância exigem autorização.

## Tarefas e evidências

### 1. Fechar a seleção de arquivos e entradas

- [ ] Vincular cada executável às bibliotecas, arquivos de entrada e licenças que ele realmente usa. Conferir as rotinas de Paulo Lage, os termos do ODRPACK e a proveniência dos bancos e tabelas embutidas. Preservar avisos de terceiros aplicáveis.
- [ ] Registrar em `tests/local-source-sha256.json` o SHA-256 do arquivo original e o do conteúdo enviado, com a descrição de cada ajuste de caminho. Verificar o destino pessoal, a visibilidade privada, o manifesto aprovado e o SHA remoto.
- [ ] Para os oito casos salinos de Gibbs, preparar `molFracEquilibrium.dat` no runner a partir do `output.dat` do caso correspondente de Pabsch. Foram conferidas as mesmas sequências locais de temperatura, pressão e molalidade para os oito pares. Validar a ordem das frações e uma linha por ponto antes de executar Gibbs.
- [ ] Para CCE, identificar a origem do ponto de bolha usado em `Implementation_tests/Bubble P/Bubble_P_met_isob.dat` e comparar a execução com o `cce.out` local compatível. Documentar qualquer mudança aprovada no insumo.

### 2. Compilar e executar no GitHub Actions

- [ ] Em `CMakeLists.txt`, registrar um alvo e um teste CTest por fonte com ponto de entrada aprovado. Dar alvos separados a `main.cpp` e `mainCo2reservoir.cpp`. Compilar as dependências comuns com avisos habilitados e registrar o perfil de compilação de cada caso.
- [ ] Executar cada caso na sua pasta de trabalho no runner, com entradas verificadas. Rodar o produtor de frações de equilíbrio antes do caso Gibbs que as consome. Registrar separadamente falha de configuração, compilação, execução ou regressão.
- [ ] Em `.github/workflows/validate.yml`, checar os hashes do envio, configurar e compilar via CMake e executar o conjunto via CTest. Associar o SHA da execução à lista de arquivos validada. Manter saídas e logs de execução fora do Git.
- [ ] Em `tests/local-results.json`, registrar as referências locais verificadas e seus critérios. Usar `tests/check_diagnostic.py` para comparar a saída remota. Um caso só recebe o status de equivalência após a comparação com referência local correspondente. Registrar referência ausente ou incompatível como pendência.

### 3. Aplicar os critérios por família

| Família | O que validar |
| --- | --- |
| Equilíbrio químico e de fases | Cobertura dos pontos, convergência reportada, pH e frações molares finitos, e balanços de matéria e carga onde aplicáveis. Comparar as grandezas disponíveis com o resumo local, usando as tolerâncias existentes. |
| Série de Pabsch | Cobertura das condições de temperatura, pressão e molalidade, conclusão do flash e frações de fase ou solubilidade para cada condição. Comparar tabelas com as referências locais e verificar as frações usadas como entrada pelos casos de Gibbs. |
| Minimização de Gibbs | Relatórios de otimização, resultado de convergência, composições, molalidades e grandezas de Gibbs ou isofugacidade registradas pelo caso. Para as variantes de propriedades padrão e derivadas, usar as grandezas de saída do diagnóstico correspondente. |
| CCE | Pressão de bolha e série completa de frações, volume relativo, volume molar e densidade em função da pressão. Comparar com a saída local de um caso com a mesma entrada. |
| Diagnósticos | Usar o SHA-256 normalizado já utilizado no projeto para `kij(T)` e derivadas eletrolíticas. Para Born, comparar número de verificações, máximos e suas grandezas com as tolerâncias locais. Para `sigma(T)` e log K, identificar primeiro uma referência correspondente ao executável. |

- [ ] Investigar a divergência em Born comparando a versão dos fontes e o perfil de compilação que geraram a referência. A tentativa com `-O2` já reproduziu o perfil original e preservou a diferença. Manter a regressão explícita até fechar a comparação.
- [ ] Registrar, por executável, fonte, referência utilizada, compilação, saída, métricas e resultado no Actions. Os limiares já existentes vêm dos resumos locais. Onde faltarem referência ou tolerância, registrar a lacuna antes de afirmar equivalência.

### 4. Fechar a entrega

- [ ] Atualizar `README.md` com dependências confirmadas, comandos, autoria e referências. Manter pendentes as decisões de licença do código próprio e as condições para eventual abertura pública.
- [ ] Registrar a URL privada, SHA publicado, inventário enviado e excluído, resultado de cada executável e pendências. Com o login do coordenador, conceder escrita e verificar se o convite está pendente ou o acesso está ativo.
- [ ] Atualizar [PROJECT_STATE.md](../../../PROJECT_STATE.md) com a última execução verificada e o próximo ponto de retomada.

## Inventário dos executáveis

Caminhos relativos a `examples/pcsaft/cpp/`. O recorte inicial da inspeção tem 35 candidatos. Foram encontrados 26 resumos locais distintos e nove referências ainda a verificar. 35 fontes executáveis estão incorporados (dois exigem banco externo para execução); verificar PROJECT_STATE.md para o estado de validação.

### Equilíbrio químico e de fases

| Executável | Referência e situação |
| --- | --- |
| `Chemical_and_Phase_Equilibrium/water_co2/main.cpp` | Validado: 37 pontos, regressão remota aprovada. |
| `Chemical_and_Phase_Equilibrium/water_co2_KCl/main.cpp` | Validado: 2 pontos, regressão remota aprovada. |
| `Chemical_and_Phase_Equilibrium/water_co2_NaCl/main.cpp` | Validado: 3 pontos, regressão remota aprovada. |
| `Chemical_and_Phase_Equilibrium/water_co2_NaHCO3/main.cpp` | Importado: 29 pontos reproduzidos, caso 23 falha eletroneutralidade. |
| `Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_minG/main.cpp` | Importado: 29 pontos; regressão e consistência pendentes. |
| `Chemical_and_Phase_Equilibrium/water_co2_minG/main.cpp` | Importado: 37 pontos; regressão e consistência pendentes. |
| `Chemical_and_Phase_Equilibrium/water_co2_NaHCO3/mainCo2reservoir.cpp` | Importado byte a byte; 29 casos, investigação estrutural, referência própria pendente. |

### Série de Pabsch

| Executável | Referência e situação |
| --- | --- |
| `electrolytes_pabsch_et_al/CO2 solubility in function of molality/main.cpp` | Importado: 20 pontos de pressão, 40 valores reproduzidos exatamente no Actions. |
| `electrolytes_pabsch_et_al/water_co2/main.cpp` | Importado: 18 condições e xCO2 de planilha histórica parcial; beta, convergência e tolerância próprios não disponíveis. 18 valores xCO2 reproduzidos exatamente no Actions. |
| `electrolytes_pabsch_et_al/water_co2_ca+2_cl-/main.cpp` | 8 pontos reproduzidos; convergência declarada aprovada, condição dy0 pendente. |
| `electrolytes_pabsch_et_al/water_co2_k+_cl-/main.cpp` | 37 pontos reproduzidos, 11 não convergidos pelo critério original. |
| `electrolytes_pabsch_et_al/water_co2_k+_no3-/main.cpp` | 3 pontos reproduzidos; convergência declarada aprovada, condição dy0 pendente. |
| `electrolytes_pabsch_et_al/water_co2_mg+2_cl-/main.cpp` | 4 pontos reproduzidos; convergência declarada aprovada, condição dy0 pendente. |
| `electrolytes_pabsch_et_al/water_co2_mg+2_no3-/main.cpp` | 8 pontos reproduzidos; convergência declarada aprovada, condição dy0 pendente. |
| `electrolytes_pabsch_et_al/water_co2_na+_HCO3-/main.cpp` | 80 pontos reproduzidos; convergência declarada aprovada, condição dy0 pendente. |
| `electrolytes_pabsch_et_al/water_co2_na+_cl-/main.cpp` | Importado: 47 pontos reproduzidos, oito não convergidos pelo critério original. |
| `electrolytes_pabsch_et_al/water_co2_na+_no3-/main.cpp` | 24 pontos reproduzidos; convergência declarada aprovada, condição dy0 pendente. |

### Minimização de Gibbs

| Executável | Referência e situação |
| --- | --- |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/1-NaCl_CO2_H2O_minimization/main.cpp` | Importado: 47 pontos históricos auditados, todos falham comparação local/isofugacidade; investigação integrada remota pendente. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/2-KCl_CO2_H2O_minimization/main.cpp` | Importado: 37 pontos históricos auditados, todos falham comparação local/isofugacidade; investigação integrada remota pendente. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/3-MgCl2_CO2_H2O_minimization/main.cpp` | Importado: 4 pontos históricos auditados, todos falham comparação local/isofugacidade; investigação integrada remota pendente. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/4-CaCl2_CO2_H2O_minimization/main.cpp` | Importado: 8 pontos históricos auditados, todos falham comparação local/isofugacidade; investigação integrada remota pendente. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/5-NaNO3_CO2_H2O_minimization/main.cpp` | Importado: 24 pontos históricos auditados, todos falham comparação local/isofugacidade; investigação integrada remota pendente. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/6-KNO3_CO2_H2O_minimization/main.cpp` | Piloto integrado importado; 3 pontos históricos e 3 remotos falham critério original, integração executada. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/7-Mg(NO3)2_CO2_H2O_minimization/main.cpp` | Importado: 8 pontos históricos auditados, todos falham comparação local/isofugacidade; investigação integrada remota pendente. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/8-NaHNO3_CO2_H2O_minimization/main.cpp` | Importado: 80 pontos históricos auditados, todos falham comparação local/isofugacidade; investigação integrada remota pendente. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/CO2_H2O_G_standard_at_T_and_P/main.cpp` | Fonte incorporado; compilação e execução a verificar; banco externo e referência própria pendentes. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/CO2_H2O_minimization/main.cpp` | Fonte incorporado; 18 linhas de saída histórica parcial; execução opcional com banco externo, proveniência e tolerâncias pendentes. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/test_derivatives_of_Gtotal/main.cpp` | Importado: quatro comparações analítica/numérica; sem referência histórica numérica ou tolerância própria. Investigação estrutural remota pendente. |
| `minimizationGibbsEnergyTest_Phase_Equilibrium/teste_derivatives_of_chemical_potencial/main.cpp` | Importado: quatro comparações analítica/numérica; sem referência histórica numérica ou tolerância própria. Investigação estrutural remota pendente. |

### Diagnósticos e CCE

| Executável | Referência e situação |
| --- | --- |
| `Chemical_potencial_from_logK/main.cpp` | Importado: 9 reações, 16 espécies, referência parcial; convenção log10/ln e origem exata pendentes. |
| `teste_kij_as_func_of_T/water_co2_na+_cl-/main.cpp` | Validado. SHA-256 igual ao do PC. |
| `teste_sigma_as_T_func/main.cpp` | Referência própria a verificar. |
| `testes_derivadas_termo_eletrolitico/water_co2_na+_cl-/main.cpp` | Validado. SHA-256 igual ao do PC. |
| `verificacaoTermoBorn/main.cpp` | Comparado com o PC. Divergência em Born. |
| `Implementation_tests/CCE/cce.cpp` | Importado: primeira linha calculada e seis resultados históricos; investigação estrutural, sem tolerância própria. |

### Casos adiados por dados de terceiros

- `Chemical_and_Phase_Equilibrium/water_toluene_acetic_acid/main.cpp`. O YAML obrigatório com linhas de amarração fica pendente até confirmação de redistribuição.
- `Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_expe_data/main.cpp`. A variante traz medições experimentais embutidas e depende da verificação da origem e das condições de redistribuição.
