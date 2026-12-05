/*
===============================================================================
  MÓDULO:      main.cpp
  DATA:        2025-10-16
  VERSÃO:      0.1.0
  LICENÇA:     MIT License

  Copyright (c) 2025 <Fellipe Carvalho de Oliveira / LRAP/COPPE/UFRJ>

  Permissão é concedida, gratuitamente, a qualquer pessoa que obtenha uma cópia
  deste software e dos arquivos de documentação associados (o "Software"),
  para lidar com o Software sem restrição, incluindo, sem limitação, os direitos
  de usar, copiar, modificar, mesclar, publicar, distribuir, sublicenciar e/ou
  vender cópias do Software, e permitir às pessoas a quem o Software é fornecido
  que o façam, sujeitas às seguintes condições:

  O aviso de copyright acima e este aviso de permissão devem ser incluídos em
  todas as cópias ou partes substanciais do Software.

  O SOFTWARE É FORNECIDO "NO ESTADO EM QUE SE ENCONTRA", SEM GARANTIA DE
  QUALQUER TIPO, EXPRESSA OU IMPLÍCITA, INCLUINDO MAS NÃO SE LIMITANDO ÀS
  GARANTIAS DE COMERCIABILIDADE, ADEQUAÇÃO A UM DETERMINADO FIM E
  NÃO-INFRAÇÃO. EM NENHUM CASO OS AUTORES OU TITULARES DE DIREITOS AUTORAIS
  SERÃO RESPONSÁVEIS POR QUALQUER RECLAMAÇÃO, DANO OU OUTRA RESPONSABILIDADE,
  SEJA EM AÇÃO CONTRATUAL, DELITO OU DE OUTRA FORMA, DECORRENTE DE, FORA DE OU
  EM CONEXÃO COM O SOFTWARE OU O USO OU OUTRAS NEGOCIAÇÕES NO SOFTWARE.
===============================================================================

DESCRIÇÃO GERAL
---------------
Este arquivo fará parte de um pequeno utilitário para converter um conjunto de
constantes de equilíbrio de reações (log K) em "potenciais químicos padrão
aparentes" das espécies, \hat{μ}_i^°, de forma que um solver por minimização
da energia de Gibbs (GEM) reproduza exatamente as mesmas relações de equilíbrio
obtidas por um modelo Lei da Ação das Massas (LMA).

Neste módulo trabalharemos com o caso "Example 3 — Listing 1" apresentado no
artigo de Leal et al. (2016) como fonte de dados do PHREEQC.

REFERÊNCIAS
-----------
- Leal, A. M. M., Kulik, D. A., Saar, M. O. (2016). Enabling Gibbs energy minimization 
algorithms to use equilibrium constants of reactions in multiphase equilibrium calculations.
- PHREEQC (USGS): arquivo de entrada referente ao Example 3 (Listing 1).

NOTAS DE IMPLEMENTAÇÃO (resumo do que virá a seguir)
----------------------------------------------------
- Ler reações e log K do conjunto (via PHREEQC/databases equivalentes).
- Montar a matriz estequiométrica ν (linhas = reações, colunas = espécies).
- Resolver ν * \hat{μ}^° = - R T ln K via solução de menor norma (SVD).
- Validar reconstruindo ln K e comparando com os valores de entrada.
- Exportar \hat{μ}^° para uso em um solver GEM (e.g., Reaktoro/rotina própria).

SUPOSIÇÕES E CONVENÇÕES
-----------------------
- Temperatura T do caso conforme o input PHREEQC; R em unidades consistentes.
- Atividades/funções de atividade são tratadas no motor LMA (PHREEQC) ao gerar
  os log K; aqui focamos apenas na transformação log K -> \hat{μ}^°.
- Unidades de \hat{μ}^°: J/mol (ou kJ/mol), conforme R e T adotados.

TRANSCRIÇÃO DO CASO PHREEQC (Example 3 — Listing 1)
----------------------------------------------------
TITLE Example 3, part A.--Calcite equilibrium at log Pco2 = -2.0 and 25C.
SOLUTION 1 Pure water
    pH      7.0
    temp    25.0
EQUILIBRIUM_PHASES 1
    CO2(g)      -2.0
    Calcite     0.0
SAVE solution 1
END

TITLE Example 3, part B.--Definition of seawater.
SOLUTION 2 Seawater
    units   ppm
    pH      8.22
    pe      8.451
    density 1.023
    temp    25.0
    Ca      412.3
    Mg      1291.8
    Na      10768.0
    K       399.1
    Si      4.28
    Cl      19353.0
    Alkalinity  141.682 as HCO3
    S(6)    2712.0
END

TITLE Example 3, part C.--Mix 70% ground water, 30% seawater.
MIX 1
    1   0.7
    2   0.3
SAVE solution 3
END

TITLE Example 3, part D.--Equilibrate mixture with calcite and dolomite.
EQUILIBRIUM_PHASES 1
    Calcite     0.0
    Dolomite    0.0
USE solution 3
END

--TITLE Example 3, part E.--Equilibrate mixture with calcite only.
EQUILIBRIUM_PHASES 2
    Calcite     0.0
USE solution 3
END
-------------------------------------------------------------------------------

HISTÓRICO DE ALTERAÇÕES
-----------------------
- 0.1.0 (2025-10-16): criação da seção de comentários, licença e transcrição
  do caso PHREEQC (Example 3 — Listing 1). Implementação a ser adicionada.
- 0.1.1 (2025-10-17): ajustes na implementação da função de cálculo de mu aparentes.
- 0.1.2 (2026-12-05): constantes PHREEQC (log10 K) convertidas para ln K antes de
  chamar compute_apparent_mu_from_lnK; corte de posto da SVD tornado relativo.
===============================================================================
*/
#include "../../../../Utilities/equilibrium/reaction.hpp"

int main() 
{ 
  auto database_path = "reactions_ex3.json";
  double T = 298.15; // Pressão é irrelevante para o cálculo de mu aparentes a partir de lnK, o SUPCRT92 já vai me fornecer os lnK corretos para T e P desejadas.

  // The listed constants are PHREEQC log_k values (decimal logarithms; e.g. -13.9948 is log10 Kw at 25 C).
  // compute_apparent_mu_from_lnK expects natural logarithms, so convert explicitly: ln K = log10 K * ln(10).
  const Vec<double> log10K = {-13.99480, 10.33930, 16.68070, 1.97894, -11.80900, 2.92810, -9.83136, -22.99870, -8.50143};
  Vec<double> lnK(log10K.size());
  for (std::size_t i = 0; i < log10K.size(); ++i) lnK[i] = log10K[i] * std::log(10.0);
  
  auto reactionSet = load_reaction_database(database_path);

  // cria um arquivo de texto para inserir em compute_apparent_mu_from_lnK
  std::ofstream ofs("mu_aparentes.txt"); // se esse arquivo não existir vai imprimir na tela se vorbosidade = true

  // calcula mu aparentes e imprime comparacao lnK vs lnK_rec
  DVec mu_hat = compute_apparent_mu_from_lnK(reactionSet, lnK, T, true, ofs);

  ofs.close();
  return 0;
}
