#pragma once
#include "equilibrium.hpp"

// =================== Tipos e API pública ===================

// Fases
enum class Phase { g, l, s, aq, sp };
const char* to_string(Phase p);
Phase phase_from_string(const String& s);

// Espécies, reações e conjunto
using ElementMap = std::unordered_map<String, int>;

struct SpeciesAmount {
    String name;
    Phase  phase = Phase::aq;
    int    charge = 0;
    double nu = 0.0;
    ElementMap elements;
};

struct Reaction {
    int id = -1;
    String equation;
    Vec<SpeciesAmount> reactants;
    Vec<SpeciesAmount> products;
};

struct ReactionSetMetadata {
    String title, notes;
    // conteúdo bruto das "units" (não expomos o tipo JSON aqui)
    String units_raw; // opcional: string com o JSON das units (ou vazia)
};

struct ReactionSet {
    ReactionSetMetadata metadata;
    Vec<Reaction> reactions;
};

// Utilidades de rótulo
String format_charge(int z);
String species_key(const SpeciesAmount& s); 

// Leitura do banco (com validação de balanço de carga/átomos)
ReactionSet load_reaction_database(const std::string& database_path, 
    std::ostream& os = std::cout, bool verbose = false);

// Listagem de espécies
Vec<String> unique_species(const ReactionSet& rs);
Vec<String> unique_species_with_charge_phase(const ReactionSet& rs);

// Matriz estequiométrica ν
struct StoichSystem {
    Vec<String> species;                                // nomes das colunas
    Vec<Vec<double>> nu;                                // M x N (produtos +, reagentes -)
    std::unordered_map<String, std::size_t> col_index;  // species -> coluna
};

StoichSystem build_stoichiometric_matrix(const ReactionSet& rs,
                                         const Vec<String>& species_columns,
                                         bool verbose = false,
                                         std::ostream& os = std::cout);

StoichSystem build_stoichiometric_matrix(const ReactionSet& rs,
                                         bool verbose = false,
                                         std::ostream& os = std::cout);


// Resolve A x = C (pseudoinversa por SVD via autovalores de AtA)
DVec solve_linear_svd(const DMat& A, const DVec& C,
                      bool verbose = false, std::ostream& os = std::cout);

// Pipeline completo: μ̂° a partir de lnK e T, com validação opcional
DVec compute_apparent_mu_from_lnK(const ReactionSet& rs,
                                  const DVec& lnK,
                                  double T,
                                  bool verbose = false,
                                  std::ostream& os = std::cout);

/* Início funções de verificação se os componentes informados para minimização estão no banco de dados .json */
// Representa um pedido do usuário (como ele escreveu) + normalizado
struct RequestedSpecies {
  String original;   // como veio da lista do usuário
  String name;       // base química (ex.: "CO3", "H", "H2O", "OH", "CO2", "HCO3")
  int    charge;     // carga se conhecida (ex.: -2, -1, +1, 0). Use INT_MIN se não informado
  Phase  phase;      // fase se conhecida; default aq se não vier nada
  bool   has_charge; // se usuário explicitou carga
  bool   has_phase;  // se usuário explicitou fase
};

// Catálogo de nomes disponíveis no DB, em vários níveis de “rigor” de matching
struct SpeciesCatalog {
  std::unordered_set<String> full_keys;                 // forma "nocaret"
  std::unordered_map<String, String> tuple_to_full;     // "name|z|phase(int)" -> full nocaret
  std::unordered_map<String, std::vector<String>> by_name;        // "CO3" -> [full...]
  std::unordered_map<String, std::vector<String>> by_name_charge; // "CO3|(-2)" -> [full...]
  std::unordered_map<String, std::vector<String>> by_name_phase;  // "CO3|(aq)" -> [full...]
};

 RequestedSpecies parse_species_token(const String& token_in);
 String make_tuple_key(const String& name, int charge, Phase ph);
 String make_key_name(const String& name);
 String make_key_name_charge(const String& name, int z);
 String make_key_name_phase(const String& name, Phase ph);
 SpeciesCatalog build_species_catalog(const ReactionSet& rs);
 bool check_components_in_db(const ReactionSet& rs,
    const Vec<String>& required_species,
    std::ostream& os = std::cout);

 String format_species_nocaret(const String& name, int charge, Phase ph);    

/* Fim funções de verificação se os componentes informados para minimização estão no banco de dados .json */

/* Início das funções do solver reativo usando LMA */

struct ReactiveFlashResult {
  bool ok = false;                 // passou verificação + montou nu?
  String message;                  // status curto
  ReactionSet reaction_set;        // BD carregado (útil para logs/depuração)
  StoichSystem stoich;             // nu, species (colunas), e col_index
  // n_liq_eq está na MESMA ordem de 'stoich.species'
  Vec<double> n_liq_eq;            // moles na fase líquida em equilíbrio
  // n_vap_eq segue a mesma ordem do vetor 'n_vap0' fornecido ao solver
  Vec<double> n_vap_eq;            // moles na fase vapor em equilíbrio 
  double pH;

};

using ComputeLnKFn = void (*)(int nReactions, double T, double P, DVec& lnK);

// Calcula ln(gamma) e atividades a_i = x_i * gamma_i no ORDENAMENTO **do ν (sys)**
struct ActResult {
  Vec<double> ln_gamma_sys; // mesmo tamanho de sys.species
  Vec<double> a_sys;        // atividades baseadas em fração molar (x_i * γ_i)
  Vec<Vec<double>> dln_a_dn_sys;
};

auto is_electroneutral(const Vec<double>& n_liq_solver_order,
                       const StoichSystem& stoich_sys,
                       const ReactionSet& reaction_set,
                       const std::vector<String>& species_order_solver,
                       double& total_charge,
                       double tol = 1e-12) -> bool;



/* Fim das funções do solver reativo usando LMA */
