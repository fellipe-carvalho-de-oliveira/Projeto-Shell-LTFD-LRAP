---
title: "A C++ PC-SAFT library for phase and chemical equilibrium in aqueous electrolyte systems"
tags:
  - C++
  - thermodynamics
  - electrolytes
  - carbon dioxide
  - phase equilibrium
  - Gibbs energy minimization
authors:
  - name: Fellipe Carvalho de Oliveira
    orcid: 0000-0002-4707-7166
    affiliation: 1
affiliations:
  - index: 1
    name: Laboratory for Advanced Oil Recovery (LRAP), Federal University of Rio de Janeiro, Brazil
    ror: 03490as77
date: 21 December 2026
bibliography: paper.bib
---

# Summary

When carbon dioxide dissolves in water, it participates in chemical reactions that change the acidity and composition of the solution. Dissolved salts influence these reactions and the distribution of carbon dioxide between water-rich and gas-rich phases. Predicting these effects requires a thermodynamic description of molecular and ionic interactions together with numerical methods that account for the exchange of material between phases and the formation of chemical species.

This software, developed at the Laboratory for Advanced Oil Recovery (LRAP), provides a C++ implementation of the perturbed-chain statistical associating fluid theory (PC-SAFT) equation of state [@gross2001] and its electrolyte extensions [@held2014]. It calculates fluid properties, phase compositions, chemical speciation and pH under prescribed thermodynamic conditions. The repository includes numerical routines for phase equilibrium, constrained Gibbs energy minimization, parameter estimation and standard-state properties, together with parameter databases and executable examples. Its principal application is the investigation of fluid-phase and reaction equilibria in aqueous systems containing carbon dioxide and electrolytes.

# Statement of need

In electrolyte solutions, the partitioning of volatile components between phases and the distribution of aqueous species are interdependent. For instance, changes in the dissolved carbon dioxide concentration affect the carbonate reactions, while ionic interactions affect the activities that govern those reactions. Calculations must satisfy conservation of the chemical elements, electroneutrality of the aqueous phase, and the thermodynamic conditions for phase and chemical equilibrium. An additional difficulty arises from species present in very small amounts: the total Gibbs energy can be insensitive to changes in their quantities even when the corresponding chemical equilibrium residuals remain substantial.

The software addresses a need among researchers in chemical engineering, applied thermodynamics and reservoir fluid modelling for a source-level implementation of these calculations using a molecular equation of state. It provides derivatives of thermodynamic properties with respect to state variables and model parameters, alongside equilibrium calculations. This arrangement supports studies of model assumptions, ionic contributions and parameter sensitivities within a common numerical framework. The examples and archived comparison data also provide material for reproducing individual calculations and investigating numerical discrepancies.

# State of the field

Several established packages address related problems. PHREEQC provides aqueous geochemical speciation, mineral and gas equilibria, reaction and transport calculations using models that include ion association, Pitzer and specific ion interaction theory [@parkhurst2013]. Reaktoro provides a framework for chemical equilibrium modelling, including the Extended UNIQUAC activity model for aqueous electrolyte solutions and mineral and gas solubilities [@leal2024]. Extended UNIQUAC has a long history of application to gas–aqueous electrolyte systems [@thomsen1999]. Clapeyron.jl provides a broader collection of fluid thermodynamic models with an extensible Julia implementation [@walker2022], including ePC-SAFT and other electrolyte models [@clapeyronElectrolytes].

The present implementation arose from a specific postdoctoral research project requiring control over PC-SAFT property evaluations, their analytical derivatives, and the coupling of phase and reaction calculations. The C++ implementation provides static libraries that can be embedded in other C++ research codes, with analytical derivatives of the thermodynamic properties available to the equilibrium and parameter-fitting routines. Within the postdoctoral project, independent development allowed the author to integrate PC-SAFT property evaluations with constrained Gibbs energy minimization and reaction-based speciation for the specific aqueous carbon dioxide systems under study, while retaining control over the numerical formulations and derivative expressions. General-purpose geochemical and fluid-property packages serve a substantially broader range of applications. No comparative performance benchmark against these packages is available.

# Software design

The source tree separates the PC-SAFT property and derivative routines from the equilibrium, standard-property, saturation, constant-composition expansion and statistical utilities. CMake builds the scientific components as libraries, linked by standalone examples. The core uses C++20, with existing C and Fortran numerical routines retained through wrappers. This design supports compiled property evaluations and precise control of the analytical calculations, at the cost of maintaining derivative expressions as the models evolve. Several routines reuse scratch storage, which also limits assumptions about concurrent calls.

The equation of state includes hard-chain, dispersion and association contributions, together with selectable ionic terms. In the aqueous carbon dioxide examples the ionic models include Debye–Hückel with or without the Born contribution. Density roots are evaluated at the specified pressure and temperature before calculating phase properties. Analytical derivatives of pressure, fugacity and other thermodynamic quantities support Newton iterations and parameter sensitivities. Finite differences are used in diagnostic comparisons of derivatives. The parameter-estimation utilities interface with ODRPACK 2.01 through a C++/Fortran bridge supporting user-supplied analytical Jacobians [@boggs1992]. Orthogonal distance regression accommodates uncertainty in the explanatory as well as response variables.

Chemical equilibrium can be approached through reaction equations or Gibbs energy minimization. The latter formulation uses mole amounts with constraints on material conservation and charge. Selected examples use the sequential least-squares quadratic programming (SLSQP) algorithm of Kraft [@kraft1988], supplied by the bundled NLopt library. The nonreactive salted cases also use DIRECT for bounded global optimization. In these cases, after SLSQP, the candidate phase split is checked using independently evaluated fugacities and, when necessary, refined by damped Newton iterations in the liquid amounts of water and carbon dioxide, keeping the ionic amounts fixed.

For the closed reactive water–carbon dioxide and water–carbon dioxide–sodium bicarbonate cases, a subsequent analytical Newton refinement uses five independent logarithmic mole coordinates. The remaining amounts are reconstructed through conservation relations. The logarithmic representation permits positive trace species to be refined over a wide concentration range. The acceptance criteria combine chemical reaction residuals, equality of volatile-component fugacities, density-root checks, conservation and Gibbs energy checks. These criteria address the sensitivity limitations of relying solely on optimizer termination. Global phase stability analysis by the tangent-plane distance criterion remains outside the implemented workflow, so the calculations require an assumed phase configuration.

The standard-property routines use reference formation energies, enthalpies and heat-capacity coefficients to evaluate standard Gibbs energies. The repository also includes a reconstruction of apparent standard chemical potentials from reaction equilibrium constants. Standard-state data are obtained by users from Table 3 of Leal et al. [@leal2024], based on Extended UNIQUAC parameters. The preprint carries a CC BY-NC-ND 4.0 license, and the adapted YAML is excluded from distribution. The usage documentation explains conversion of reference energies to joules per mole, omission of pressure-correction coefficients, and species naming, with a placeholder schema in `databases/pcsaft/standardProps.example.yaml`. Users supply `databases/pcsaft/standardProps.yaml` locally or set `LTFD_STANDARD_PROPS` to the external file path. Project-owned code is distributed under BSD-3-Clause, while third-party components and data retain their respective terms.

# Research impact statement

The software was used in the author's postdoctoral project with Shell to investigate aqueous electrolyte and carbon dioxide equilibria. The only documented research use to date is the author's postdoctoral report. No published article has used the software. Development initially took place in private, with Shell subsequently authorizing public release of the repository. The initial import and reorganization history covers 2–6 December 2026, followed by further validation, corrections and documentation commits. This history reflects the preparation of the research code for distribution.

The repository preserves executable comparison cases and their validation evidence. Eight electrolyte flash series reproduce the 211 conditions from the supporting information of Pabsch et al. [@pabsch2020]. Across the broader set of 249 flash conditions, the documented checks establish a maximum absolute interphase log-fugacity difference of at most $10^{-10}$, closure tolerances of $10^{-12}$ and relative density-root pressure errors within $10^{-9}$. Reactive examples use conditions from the supporting information of Ascani et al. [@ascani2022]. Same-model comparisons of the two independent reactive solution formulations after refinement give maximum absolute pH differences of approximately $10^{-8}$ for the 37 salt-free conditions and $9.12\times10^{-10}$ for the 29 bicarbonate conditions. These comparisons measure numerical agreement between formulations.

A recorded local Release-build CTest run passed all 52 tests, including five engineering tests, five consolidated regression tests and 42 investigations. The evidence includes historical numerical comparisons, physical residual checks and derivative diagnostics. Seven structural cases use frozen outputs for non-regression testing, and independent scientific validation of those cases remains pending. Some original Gibbs regression metrics also required regeneration after refinement, with earlier values retained for traceability. The immediate intended use is reproduction and continued assessment of the postdoctoral calculations by researchers working with the project, particularly investigation of the thermodynamic models and equilibrium numerical methods.

# AI usage disclosure

Generative AI tools were used: Claude Code with Anthropic Claude Opus 5.5, OpenAI Codex with GPT-6.2-sol, and GitHub Copilot with Anthropic Claude Sonnet 5.5. They were used during repository reorganization, test corrections, preparation of the API reference, user guide and contributing guidelines, and drafting of this paper. AI also assisted with scientific and numerical corrections documented in the finalization report (`docs/relatorio-final.md`), subsequent phase 10 validation records and Git history. These corrections included analytical Newton refinement after SLSQP for reactive and nonreactive Gibbs energy minimization, correction of the omitted sodium-ion contribution to the reactive Gibbs objective and gradient, and regeneration of reactive pH references after same-model cross-validation of Gibbs minimization against the independent Newton solver. Earlier reference values were retained for traceability. The original scientific implementation, including the thermodynamic models and equilibrium algorithms, was developed by the author during the postdoctoral project. All AI-assisted corrections and outputs were approved and verified by the author through compilation, recorded test runs (including a full 52/52 CTest pass and a subsequent targeted 41/41 pass after the bicarbonate correction), numerical cross-validation against reference calculations and manual review. The author retains responsibility for the scientific content, code and manuscript.

# Acknowledgements

The author acknowledges the Laboratory for Advanced Oil Recovery at the Federal University of Rio de Janeiro and Shell for the project context and authorization to release the repository. The author thanks Paulo Lage for the quadrature routines included in the repository. This work was funded by the R&D projects registered as ANP 20.352-1, "Caracterização de Fluidos Complexos em Condições de Reservatório de Campos Brasileiros" (UFRJ/Shell Brasil/ANP); ANP 23209-0, "Caracterização de Fluidos Complexos em Condições de Reservatórios: Avaliação do Comportamento de Fases de Fluidos de Reservatórios sob a Presença de CO2"; ANP 23020-1, "Water Alternating Gas Experimental"; and ANP 22816-3, "Laboratório de Recuperação Avançada de Petróleo INFRA", sponsored by Shell Brasil under the ANP R&D levy as "Compromisso de Investimentos com Pesquisa e Desenvolvimento". The author received a postdoctoral fellowship from Fundação COPPETEC.

# References
