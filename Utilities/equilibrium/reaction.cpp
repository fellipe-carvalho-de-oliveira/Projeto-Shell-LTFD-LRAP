#include "reaction.hpp"

// ============================ MINI JSON (interno) ============================
namespace minijson {
struct value {
    enum class kind { null_t, boolean, number, string, array, object };
    kind type = kind::null_t;
    bool b = false;
    double num = 0.0;
    String str;
    Vec<value> arr;
    std::map<String, value> obj;

    bool is_null()   const { return type == kind::null_t; }
    bool is_bool()   const { return type == kind::boolean; }
    bool is_number() const { return type == kind::number; }
    bool is_string() const { return type == kind::string; }
    bool is_array()  const { return type == kind::array; }
    bool is_object() const { return type == kind::object; }

    const String& as_string() const {
        if (!is_string()) throw std::runtime_error("JSON: esperado string");
        return str;
    }
    double as_number() const {
        if (!is_number()) throw std::runtime_error("JSON: esperado numero");
        return num;
    }
    const Vec<value>& as_array() const {
        if (!is_array()) throw std::runtime_error("JSON: esperado array");
        return arr;
    }
    const std::map<String,value>& as_object() const {
        if (!is_object()) throw std::runtime_error("JSON: esperado object");
        return obj;
    }
    bool contains(const String& k) const {
        if (!is_object()) return false;
        return obj.find(k) != obj.end();
    }
    const value& at(const String& k) const {
        auto it = obj.find(k);
        if (it == obj.end()) throw std::runtime_error("JSON: chave ausente: " + k);
        return it->second;
    }
};

struct parser {
    const String& s; size_t i = 0;
    explicit parser(const String& src) : s(src) {}
    void skip_ws() { while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i; }
    char peek() const { return i < s.size() ? s[i] : '\0'; }
    char get() { return i < s.size() ? s[i++] : '\0'; }
    void expect(char c) { skip_ws(); if (get() != c) throw std::runtime_error(String("JSON: esperado '") + c + "'"); }

    value parse() {
        skip_ws(); auto v = parse_value(); skip_ws();
        if (i != s.size()) throw std::runtime_error("JSON: lixo apos fim do documento");
        return v;
    }
    value parse_value() {
        skip_ws(); char c = peek();
        if (c == '{') return parse_object();
        if (c == '[') return parse_array();
        if (c == '"') return parse_string();
        if (c == '-' || std::isdigit(static_cast<unsigned char>(c))) return parse_number();
        if (s.compare(i, 4, "true") == 0)  { i += 4; value v; v.type = value::kind::boolean; v.b = true;  return v; }
        if (s.compare(i, 5, "false") == 0) { i += 5; value v; v.type = value::kind::boolean; v.b = false; return v; }
        if (s.compare(i, 4, "null") == 0)  { i += 4; value v; v.type = value::kind::null_t; return v; }
        throw std::runtime_error("JSON: token invalido");
    }
    value parse_string() {
        if (get() != '"') throw std::runtime_error("JSON: esperado '\"'");
        String out;
        while (i < s.size()) {
            char c = get();
            if (c == '"') { value v; v.type = value::kind::string; v.str = std::move(out); return v; }
            if (c == '\\') {
                char e = get();
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    default: throw std::runtime_error("JSON: escape invalido");
                }
            } else { out.push_back(c); }
        }
        throw std::runtime_error("JSON: string nao terminada");
    }
    value parse_number() {
        size_t start = i;
        if (peek() == '-') ++i;
        if (!std::isdigit(static_cast<unsigned char>(peek())))
            throw std::runtime_error("JSON: numero invalido");
        if (peek() == '0') { ++i; }
        else { while (std::isdigit(static_cast<unsigned char>(peek()))) ++i; }
        if (peek() == '.') { ++i; while (std::isdigit(static_cast<unsigned char>(peek()))) ++i; }
        if (peek() == 'e' || peek() == 'E') { ++i; if (peek()=='+'||peek()== '-') ++i; while (std::isdigit(static_cast<unsigned char>(peek()))) ++i; }
        double val = std::stod(s.substr(start, i - start));
        value v; v.type = value::kind::number; v.num = val; return v;
    }
    value parse_array() {
        expect('[');
        value v; v.type = value::kind::array;
        skip_ws();
        if (peek() == ']') { get(); return v; }
        while (true) {
            v.arr.push_back(parse_value());
            skip_ws(); char c = get();
            if (c == ']') break;
            if (c != ',') throw std::runtime_error("JSON: esperado ',' ou ']'");
        }
        return v;
    }
    value parse_object() {
        expect('{');
        value v; v.type = value::kind::object;
        skip_ws();
        if (peek() == '}') { get(); return v; }
        while (true) {
            skip_ws();
            if (peek() != '"') throw std::runtime_error("JSON: esperado nome de chave");
            auto k = parse_string().as_string();
            skip_ws(); expect(':');
            auto val = parse_value();
            v.obj.emplace(std::move(k), std::move(val));
            skip_ws(); char c = get();
            if (c == '}') break;
            if (c != ',') throw std::runtime_error("JSON: esperado ',' ou '}'");
        }
        return v;
    }
};
 value parse(const String& text) { return parser(text).parse(); }
} // namespace minijson

// ============================ Implementação pública ============================

// Fases
const char* to_string(Phase p) {
    switch (p) { case Phase::g: return "g"; case Phase::l: return "l";
                 case Phase::s: return "s"; case Phase::aq: return "aq"; case Phase::sp: return "sp"; }
    return "aq";
}
Phase phase_from_string(const String& s) {
    if (s == "g") return Phase::g; if (s == "l") return Phase::l; if (s == "s") return Phase::s;
    if (s == "aq") return Phase::aq; if (s == "sp") return Phase::sp;
    throw std::runtime_error("Fase invalida: " + s);
}

// Carga e chave
String format_charge(int z) {
    if (z == 0) return String{};
    if (z == 1) return String{"+"};
    if (z == -1) return String{"-"};
    auto a = z > 0 ? z : -z;
    return String{std::to_string(a) + (z > 0 ? "+" : "-")};
}

String species_key(const SpeciesAmount& s) {
    return format_species_nocaret(s.name, s.charge, s.phase);
}

auto is_electroneutral(const Vec<double>& n_liq_solver_order,
                       const StoichSystem& stoich_sys,
                       const ReactionSet& reaction_set,
                       const std::vector<String>& species_order_solver,
                       double& total_charge,
                       double tol) -> bool
{
  if (species_order_solver.size() != n_liq_solver_order.size()) {
    throw std::invalid_argument("Comprimento inconsistente entre vetor de moles e lista de espécies.");
  }

  auto canonical_name = [](const String& s) -> String {
    const auto pos = s.find('(');
    return (pos == String::npos) ? s : s.substr(0, pos);
  };

  std::unordered_map<String, std::size_t> solver_index_by_species;
  solver_index_by_species.reserve(species_order_solver.size());
  for (std::size_t i = 0; i < species_order_solver.size(); ++i) {
    solver_index_by_species.emplace(canonical_name(species_order_solver[i]), i);
  }

  Vec<double> n_liq(stoich_sys.species.size(), 0.0);
  for (std::size_t j = 0; j < stoich_sys.species.size(); ++j)
  {
    const auto base_name = canonical_name(stoich_sys.species[j]);
    auto it = solver_index_by_species.find(base_name);
    if (it == solver_index_by_species.end()) {
      throw std::runtime_error("Espécie não encontrada para alinhamento de carga: " + std::string(base_name));
    }
    n_liq[j] = n_liq_solver_order[it->second];
  }

  if (n_liq.size() != stoich_sys.species.size()) {
    throw std::invalid_argument("Tamanho de vetor de moles incompatível com a matriz estequiométrica.");
  }

  std::unordered_map<String, int> charge_by_species;
  charge_by_species.reserve(species_order_solver.size());
  auto register_charge = [&](const SpeciesAmount& sp) {
    const auto key = canonical_name(species_key(sp));
    auto it = charge_by_species.find(key);
    if (it != charge_by_species.end() && it->second != sp.charge) {
      throw std::runtime_error("Cargas inconsistentes para a espécie: " + std::string(key));
    }
    charge_by_species[key] = sp.charge;
  };

  for (const auto& rxn : reaction_set.reactions) {
    for (const auto& sp : rxn.reactants) register_charge(sp);
    for (const auto& sp : rxn.products) register_charge(sp);
  }

  total_charge = 0.0;
  for (std::size_t j = 0; j < stoich_sys.species.size(); ++j) {
    const auto key = canonical_name(stoich_sys.species[j]);
    auto it = charge_by_species.find(key);
    if (it == charge_by_species.end()) {
      throw std::runtime_error("Carga desconhecida para a espécie: " + std::string(key));
    }
    total_charge += n_liq[j] * static_cast<double>(it->second);
  }

  return std::abs(total_charge) <= tol;
}

// ---------- Balanços (interno) ----------
namespace detail {
 double charge_total(const Vec<SpeciesAmount>& v) {
    double s = 0.0; for (const auto& x : v) s += x.nu * static_cast<double>(x.charge); return s;
}
using ElemAccum = std::map<String, double>;
 ElemAccum element_totals(const Vec<SpeciesAmount>& v) {
    ElemAccum acc;
    for (const auto& sp : v)
        for (const auto& kv : sp.elements)
            acc[kv.first] += sp.nu * static_cast<double>(kv.second);
    return acc;
}
 String format_elem_diff(const ElemAccum& L, const ElemAccum& R, double tol) {
    std::ostringstream oss; oss << std::setprecision(12);
    std::map<String, bool> keys;
    for (auto& kv : L) keys[kv.first] = true;
    for (auto& kv : R) keys[kv.first] = true;
    bool any=false;
    for (auto& k : keys) {
        double l = L.count(k.first)? L.at(k.first):0.0;
        double r = R.count(k.first)? R.at(k.first):0.0;
        double d = l - r;
        if (std::abs(d) > tol) {
            if (!any) oss << "Element mismatch (LHS - RHS):\n";
            any = true;
            oss << "  " << k.first << ": " << l << " vs " << r << "  (diff = " << d << ")\n";
        }
    }
    return oss.str();
}
 void check_balance(const Reaction& r, double tol = 1e-10) {
    double qL = charge_total(r.reactants), qR = charge_total(r.products);
    if (std::abs(qL - qR) > tol) {
        std::ostringstream oss;
        oss << "Carga nao conservada na reacao id=" << r.id << " (" << qL << " vs " << qR << ")\n"
            << "Eq: " << r.equation;
        throw std::runtime_error(oss.str());
    }
    auto eL = element_totals(r.reactants);
    auto eR = element_totals(r.products);
    auto diff = format_elem_diff(eL, eR, tol);
    if (!diff.empty()) {
        std::ostringstream oss;
        oss << "Elementos nao conservados na reacao id=" << r.id << "\n" << diff
            << "Eq: " << r.equation;
        throw std::runtime_error(oss.str());
    }
}
} // namespace detail

// ---------- Parsing JSON -> modelos (interno) ----------
SpeciesAmount parse_species_amount(const minijson::value& js) {
    SpeciesAmount sa;
    sa.name   = js.at("species").as_string();
    sa.phase  = phase_from_string(js.at("phase").as_string());
    sa.charge = static_cast<int>(js.at("charge").as_number());
    sa.nu     = js.at("nu").as_number();
    if (js.contains("elements")) {
        const auto& elements = js.at("elements").as_object();
        sa.elements.reserve(elements.size());
        for (const auto& kv : elements) {
            sa.elements[kv.first] = static_cast<int>(kv.second.as_number());
        }
    }
    return sa;
}
Reaction parse_reaction(const minijson::value& jr) {
    Reaction r;
    r.id       = static_cast<int>(jr.at("id").as_number());
    r.equation = jr.at("equation").as_string();

    const auto& jreact = jr.at("reactants").as_array();
    const auto& jprod  = jr.at("products").as_array();
    r.reactants.reserve(jreact.size());
    r.products.reserve(jprod.size());
    for (const auto& jsa : jreact) r.reactants.push_back(parse_species_amount(jsa));
    for (const auto& jsa : jprod ) r.products.push_back(parse_species_amount(jsa));

    detail::check_balance(r, 1e-10);
    return r;
}
ReactionSet load_reaction_set(const String& json_path) {
    std::ifstream f(json_path);
    if (!f) throw std::runtime_error("Nao foi possivel abrir arquivo JSON: " + json_path);
    std::ostringstream ss; ss << f.rdbuf();
    auto root = minijson::parse(ss.str());

    ReactionSet rs;
    const auto& meta = root.at("metadata");
    rs.metadata.title = meta.contains("title") ? meta.at("title").as_string() : "";
    rs.metadata.notes = meta.contains("notes") ? meta.at("notes").as_string() : "";

    if (meta.contains("units")) {
        // só para depuração, guardamos como string simples
        std::ostringstream oss;
        oss << "{";
        bool first = true;
        for (const auto& kv : meta.at("units").as_object()) {
            if (!first) oss << ", ";
            first = false;
            oss << "\"" << kv.first << "\":";
            if (kv.second.is_string()) oss << "\"" << kv.second.as_string() << "\"";
            else if (kv.second.is_number()) oss << kv.second.as_number();
            else oss << "\"...\"";
        }
        oss << "}";
        rs.metadata.units_raw = oss.str();
    }

    const auto& arr = root.at("reactions").as_array();
    rs.reactions.reserve(arr.size());
    for (const auto& jr : arr) rs.reactions.push_back(parse_reaction(jr));
    return rs;
}

// ---------- API pública extra ----------
Vec<String> unique_species(const ReactionSet& rs) {
    Vec<String> out;
    std::unordered_set<String> seen;
    const std::size_t species_count_hint = rs.reactions.size() * 2;
    out.reserve(species_count_hint);
    seen.reserve(species_count_hint);
    auto mark = [&](const SpeciesAmount& s) {
        String key = s.name + "(" + format_charge(s.charge) + ") (" + to_string(s.phase) + ")";
        if (seen.insert(key).second) out.push_back(std::move(key));
    };
    for (const auto& r : rs.reactions) {
        for (const auto& s : r.reactants) mark(s);
        for (const auto& s : r.products)  mark(s);
    }
    return out;
}

ReactionSet load_reaction_database(const std::string& database_path, std::ostream& os, bool verbose) {
    ReactionSet rs = load_reaction_set(database_path);
    if (verbose) {
        os << "Leitura do banco de dados de reacoes quimicas\n";
        os << "Nome do banco de dados: " << rs.metadata.title << "\n";
        os << "Reacoes lidas: " << rs.reactions.size() << "\n";
        if (!rs.reactions.empty()) {
            for (const auto& r : rs.reactions) os << "id=" << r.id << " :: " << r.equation << "\n";
        } else {
            os << "[Aviso] Banco sem reacoes.\n";
        }
        auto uniq = unique_species(rs);
        os << "Especies unicas: " << uniq.size() << "\n";
        for (const auto& k : uniq) os << "  " << k << "\n";
    }
    return rs;
}

Vec<String> unique_species_with_charge_phase(const ReactionSet& rs) {
    Vec<String> out;
    std::unordered_set<String> seen;
    const std::size_t species_count_hint = rs.reactions.size() * 2;
    out.reserve(species_count_hint);
    seen.reserve(species_count_hint);
    auto mark = [&](const SpeciesAmount& s) {
        String key = species_key(s);
        if (seen.insert(key).second) out.push_back(std::move(key));
    };
    for (const auto& r : rs.reactions) {
        for (const auto& s : r.reactants) mark(s);
        for (const auto& s : r.products)  mark(s);
    }
    return out;
}

StoichSystem build_stoichiometric_matrix(const ReactionSet& rs,
                                         const Vec<String>& species_columns,
                                         bool verbose,
                                         std::ostream& os)
{
    const std::size_t M = rs.reactions.size();
    const std::size_t N = species_columns.size();

    std::unordered_map<String, std::size_t> col_index;
    col_index.reserve(N);
    for (std::size_t j = 0; j < N; ++j) col_index.emplace(species_columns[j], j);

    Vec<Vec<double>> nu(M, Vec<double>(N, 0.0));

    for (std::size_t m = 0; m < M; ++m) {
        const auto& rxn = rs.reactions[m];
        for (const auto& s : rxn.reactants) {
            String key = species_key(s);
            auto it = col_index.find(key);
            if (it == col_index.end())
                throw std::runtime_error("Especie nao encontrada nas colunas: " + std::string(key));
            nu[m][it->second] -= s.nu;
        }
        for (const auto& s : rxn.products) {
            String key = species_key(s);
            auto it = col_index.find(key);
            if (it == col_index.end())
                throw std::runtime_error("Especie nao encontrada nas colunas: " + std::string(key));
            nu[m][it->second] += s.nu;
        }
    }

    if (verbose) {
        os << "\n[nu] Matriz estequiometrica (" << M << " x " << N << ")\n";
        os << "Colunas (species):\n";
        for (std::size_t j = 0; j < N; ++j) os << "  [" << j << "] " << species_columns[j] << "\n";

        auto w = 8;
        auto prec = 3;
        os << "\nLinhas (reacoes):\n";
        for (std::size_t m = 0; m < M; ++m) {
            const auto& rxn = rs.reactions[m];
            os << "m=" << m << "  id=" << rxn.id << "  " << rxn.equation << "\n  ";
            for (std::size_t j = 0; j < N; ++j) {
                os << std::setw(w) << std::fixed << std::setprecision(prec) << nu[m][j];
            }
            os << "\n";
        }
        os << std::endl;
    }

    return StoichSystem{species_columns, std::move(nu), std::move(col_index)};
}

StoichSystem build_stoichiometric_matrix(const ReactionSet& rs,
                                         bool verbose,
                                         std::ostream& os)
{
    auto cols = unique_species_with_charge_phase(rs);
    return build_stoichiometric_matrix(rs, cols, verbose, os);
}

// ============================ Álgebra linear/SVD ============================
DMat mat_transpose(const DMat& A) {
    const size_t m = A.size(), n = (m?A[0].size():0);
    DMat AT(n, DVec(m, 0.0));
    for (size_t i=0;i<m;++i) for (size_t j=0;j<n;++j) AT[j][i] = A[i][j];
    return AT;
}
DMat mat_mul(const DMat& A, const DMat& B) {
    const size_t m = A.size(), k = (m?A[0].size():0), n = (B.empty()?0:B[0].size());
    DMat C(m, DVec(n, 0.0));
    for (size_t i=0;i<m;++i)
        for (size_t p=0;p<k;++p) {
            const double a = A[i][p];
            if (a==0.0) continue;
            for (size_t j=0;j<n;++j) C[i][j] += a * B[p][j];
        }
    return C;
}
DVec mat_vec_mul(const DMat& A, const DVec& x) {
    const size_t m = A.size(), n = (m?A[0].size():0);
    if (x.size()!=n) throw std::runtime_error("mat_vec_mul: dimension mismatch");
    DVec y(m, 0.0);
    for (size_t i=0;i<m;++i) {
        double s = 0.0;
        for (size_t j=0;j<n;++j) s += A[i][j]*x[j];
        y[i] = s;
    }
    return y;
}
double vec_norm2(const DVec& x) {
    double s=0.0; for (double v: x) s += v*v; return std::sqrt(s);
}

// Jacobi eigen para AtA
void jacobi_eigen_symmetric(DMat A, DVec& evals, DMat& V,
                                   size_t max_sweeps=100, double tol=1e-12)
{
    const size_t n = A.size();
    if (n==0 || A[0].size()!=n) throw std::runtime_error("jacobi: matrix must be square");
    V.assign(n, DVec(n, 0.0));
    for (size_t i=0;i<n;++i) V[i][i]=1.0;

    for (size_t sweep=0;sweep<max_sweeps;++sweep) {
        double off = 0.0;
        for (size_t p=0;p<n;++p)
            for (size_t q=p+1;q<n;++q)
                off += std::abs(A[p][q]);
        if (off < tol) break;

        for (size_t p=0;p<n;++p) for (size_t q=p+1;q<n;++q) {
            double app = A[p][p], aqq = A[q][q], apq = A[p][q];
            if (std::abs(apq) <= tol*(std::abs(app)+std::abs(aqq))) continue;
            double phi = 0.5*std::atan2(2.0*apq, (aqq - app));
            double c = std::cos(phi), s = std::sin(phi);
            for (size_t k=0;k<n;++k) {
                double Apk = A[p][k], Aqk = A[q][k];
                A[p][k] = c*Apk - s*Aqk;
                A[q][k] = s*Apk + c*Aqk;
            }
            for (size_t k=0;k<n;++k) {
                double Akp = A[k][p], Akq = A[k][q];
                A[k][p] = c*Akp - s*Akq;
                A[k][q] = s*Akp + c*Akq;
            }
            for (size_t k=0;k<n;++k) {
                double Vkp = V[k][p], Vkq = V[k][q];
                V[k][p] = c*Vkp - s*Vkq;
                V[k][q] = s*Vkp + c*Vkq;
            }
        }
    }
    evals.assign(n, 0.0);
    for (size_t i=0;i<n;++i) evals[i] = A[i][i];
    for (auto& l : evals) if (l < 0.0) l = 0.0; // piso numérico
}

// Impressão (interno)
void print_matrix(const DMat& A, const char* name, std::ostream& os=std::cout,
                         int w=10, int prec=4) {
    os << name << " =\n";
    for (size_t i=0;i<A.size();++i) {
        for (size_t j=0;j<(A.empty()?0:A[0].size());++j)
            os << std::setw(w) << std::fixed << std::setprecision(prec) << A[i][j];
        os << "\n";
    }
}
void print_vector(const DVec& v, const char* name, std::ostream& os=std::cout,
                         int w=10, int prec=4) {
    os << name << " = [";
    for (size_t i=0;i<v.size();++i) {
        if (i) os << " ";
        os << std::setw(w) << std::fixed << std::setprecision(prec) << v[i];
    }
    os << "]\n";
}

// SVD-based solver
DVec solve_linear_svd(const DMat& A, const DVec& C, bool verbose, std::ostream& os)
{
    const size_t m = A.size();
    const size_t n = (m?A[0].size():0);
    if (m==0 || C.size()!=m) throw std::runtime_error("solve_linear_svd: dimension mismatch");

    DMat AT = mat_transpose(A);
    DMat AtA = mat_mul(AT, A);
    DVec evals; DMat V;
    jacobi_eigen_symmetric(AtA, evals, V, 200, 1e-14);

    DVec s(n, 0.0);
    const double neg_tol = 1e-12;
    for (size_t i=0;i<n;++i) {
        double eig = evals[i];
        if (!std::isfinite(eig)) {
            eig = 0.0;
        } else if (eig < 0.0) {
            if (verbose && eig < -neg_tol) {
                os << "[solve_linear_svd] Aviso: autovalor negativo encontrado em AtA: "
                   << std::scientific << eig << "\n";
            }
            eig = 0.0;
        }
        s[i] = std::sqrt(eig);
    }
    
    Vec<size_t> idx(n);
    for (size_t i=0;i<n;++i) idx[i]=i;
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b){ return s[a] > s[b]; });

    DVec s_sorted(n,0.0);
    DMat V_sorted(n, DVec(n,0.0));
    for (size_t j=0;j<n;++j) {
        s_sorted[j] = s[idx[j]];
        for (size_t i=0;i<n;++i) V_sorted[i][j] = V[i][idx[j]];
    }
    s.swap(s_sorted); V.swap(V_sorted);

    DVec t = mat_vec_mul(AT, C); // n
    DVec y(n, 0.0);
    for (size_t j=0;j<n;++j) {
        double dot = 0.0;
        for (size_t i=0;i<n;++i) dot += V[i][j] * t[i];
        y[j] = dot;
    }

    // Rank cutoff on the eigenvalues of A^T A, relative to the largest one. Eigenvalues of the
    // null space come out as ~1e-16 noise, i.e. singular values ~1e-8 after the square root, so
    // an absolute cutoff on s (previously 1e-15) kept them as active modes and amplified noise.
    // The relative cutoff 1e-14 matches the Jacobi convergence tolerance used above.
    const double eig_max = s.empty() ? 0.0 : s[0]*s[0];
    const double eig_cut = 1e-14*eig_max;
    size_t rank = 0;
    for (size_t j=0;j<n;++j) {
        if (s[j]*s[j] > eig_cut) { y[j] /= (s[j]*s[j]); ++rank; }
        else                     y[j]  = 0.0;
    }

    DVec x(n, 0.0);
    for (size_t i=0;i<n;++i) {
        double acc = 0.0;
        for (size_t j=0;j<n;++j) acc += V[i][j] * y[j];
        x[i] = acc;
    }

    if (verbose) {
        os << "\n[SVD] solve A x = C  (m="<<m<<", n="<<n<<")\n";
        os << "Singular values (desc):";
        for (double si : s) os << " " << std::setprecision(6) << std::scientific << si;
        os << "\n";
        // Report the numerical rank actually used by the pseudoinverse (modes above the cutoff).
        os << "Numerical rank: " << rank << " of " << std::min(m, n) << " (max possible)\n";
        DVec Ax = mat_vec_mul(A, x);
        DVec r(m,0.0); for (size_t i=0;i<m;++i) r[i] = Ax[i] - C[i];
        os << "||Ax - C||2 = " << std::setprecision(6) << std::scientific << vec_norm2(r) << "\n";

        // exemplos (com A, B, C)
        auto run_example = [&](const DMat& Aex, const DVec& x_true, const char* label){
            DVec Cex = mat_vec_mul(Aex, x_true);
            DVec x_est = solve_linear_svd(Aex, Cex, false); // silencioso
            os << "\n[EXAMPLE " << label << "]\n";
            print_matrix(Aex, "A", os);
            print_vector(x_est, "B (x_est)", os);
            print_vector(Cex,  "C", os);
            DVec r = mat_vec_mul(Aex, x_est);
            for (size_t i=0;i<r.size();++i) r[i] -= Cex[i];
            DVec e(x_true.size(),0.0);
            for (size_t i=0;i<e.size();++i) e[i] = x_est[i] - x_true[i];
            os << "x_true: "; for (double v: x_true) os << std::fixed << std::setprecision(4) << " " << v; os << "\n";
            os << "||x_est - x_true||2 = " << std::setprecision(6) << std::scientific << vec_norm2(e) << "\n";
            os << "||A x_est - C||2    = " << std::setprecision(6) << std::scientific << vec_norm2(r) << "\n";
        };
        DMat A3 = {{ 3,  2, -1},
                   { 2, -2,  4},
                   {-1,  0.5,-1}};
        DVec x3 = {1, -2, 0};
        run_example(A3, x3, "3x3");

        DMat A4 = {{ 2, -1,  0,  3},
                   { 1,  0,  2, -2},
                   { 0,  3, -1,  1},
                   { 4,  1,  1,  0}};
        DVec x4 = {1, 2, -1, 0.5};
        run_example(A4, x4, "4x4");

        DMat A5 = {{ 1,  2,  3,  4,  5},
                   { 2,  3,  4,  5,  6},
                   { 3,  4,  4.1,5,  6},
                   { 1,  0,  1,  0,  1},
                   { 0,  1,  0,  1,  1}};
        DVec x5 = {0.2, -1.0, 0.5, 2.0, -0.3};
        run_example(A5, x5, "5x5");
        os << std::endl;
    }

    return x;
}

// =================== Pipeline: μ̂° a partir de lnK ===================
DVec compute_apparent_mu_from_lnK(const ReactionSet& rs,
                                  const DVec& lnK,
                                  double T,
                                  bool verbose,
                                  std::ostream& os)
{
    // 1) nu
    auto sys = build_stoichiometric_matrix(rs, verbose);
    const std::size_t M = sys.nu.size();
    const std::size_t N = M ? sys.nu[0].size() : 0;
    if (lnK.size() != M) {
        throw std::runtime_error("Tamanho de lnK (" + std::to_string(lnK.size()) +
                                 ") difere do numero de reacoes (" + std::to_string(M) + ").");
    }

    // 2) C = -R*T*lnK
    DVec C(M, 0.0);
    for (std::size_t i = 0; i < M; ++i) C[i] = -R * T * lnK[i];

    // 3) resolver
    DVec mu_hat = solve_linear_svd(sys.nu, C, verbose);

    // 4) validar (opcional)
    if (verbose) {
        DVec nu_mu = mat_vec_mul(sys.nu, mu_hat);
        DVec lnK_rec(M, 0.0);
        for (std::size_t i = 0; i < M; ++i) lnK_rec[i] = -nu_mu[i] / (R * T);

        double max_abs = 0.0, rms = 0.0;
        for (std::size_t i = 0; i < M; ++i) {
            double d = lnK_rec[i] - lnK[i];
            max_abs = std::max(max_abs, std::abs(d));
            rms += d * d;
        }
        rms = std::sqrt(rms / (M ? M : 1));

        os << "\n[VALIDACAO] lnK fornecido vs. lnK reconstruido\n";
        os << "M = " << M << " reacoes, N = " << N << " especies\n";
        os << "max |d| = " << std::scientific << std::setprecision(6) << max_abs
           << "   rms = " << rms << "\n";

        os << std::fixed << std::setprecision(6);
        os << "idx   id   lnK_in         lnK_rec        diff\n";
        for (std::size_t i = 0; i < M; ++i) {
            int id = (i < rs.reactions.size() ? rs.reactions[i].id : int(i));
            double diff = lnK_rec[i] - lnK[i];
            os << std::setw(3) << i << "  "
               << std::setw(3) << id << "  "
               << std::setw(12) << lnK[i] << "  "
               << std::setw(12) << lnK_rec[i] << "  "
               << std::setw(12) << diff << "\n";
        }

        os << "\n[mu_hat] potenciais quimicos padrao aparentes (J/mol):\n";
        os << std::scientific << std::setprecision(6);
        for (std::size_t j = 0; j < N; ++j) {
            os << "  " << sys.species[j] << " : " << mu_hat[j] << "\n";
        }
        os << std::endl;
    }

    return mu_hat;
}


/* Início funções de verificação se os componentes informados para minimização estão no banco de dados .json */

// Interpreta tokens como: "H2O", "H2O(l)", "CO2(aq)", "H+", "OH-", "HCO3-", "CO3-2", "Fe+3".
// Regras:
//   - fase opcional no final: (g|l|s|aq|sp)
//   - carga SEM circunflexo: sufixo com sinal seguido do número opcional
//       * "H+"     -> +1
//       * "OH-"    -> -1
//       * "CO3-2"  -> -2
//       * "Fe+3"   -> +3
//   - se nada é dito, charge = INT_MIN; fase default = aq (marcamos has_phase=false)
RequestedSpecies parse_species_token(const String& token_in) {
  String t = token_in;
  // trim simples
  auto ltrim = [](String& s){ s.erase(s.begin(), std::find_if(s.begin(), s.end(), [](unsigned char c){return !std::isspace(c);})); };
  auto rtrim = [](String& s){ s.erase(std::find_if(s.rbegin(), s.rend(), [](unsigned char c){return !std::isspace(c);}).base(), s.end()); };
  ltrim(t); rtrim(t);

  RequestedSpecies r{};
  r.original   = token_in;
  r.charge     = std::numeric_limits<int>::min();
  r.phase      = Phase::aq;
  r.has_charge = false;
  r.has_phase  = false;

  // 1) Fase no final "(...)" ?
  std::smatch m;
  static const std::regex re_phase(R"(^(.*)\((g|l|s|aq|sp)\)\s*$)");
  if (std::regex_match(t, m, re_phase)) {
    t = m[1].str();
    r.phase = phase_from_string(m[2].str());
    r.has_phase = true;
    ltrim(t); rtrim(t);
  }

  // 2) Capturar carga SEM circunflexo, no final: nome + ('+'|'-') + [digitos opcionais]
  //    Exemplos válidos: "H+", "OH-", "CO3-2", "Fe+3"
  //    Obs.: NÃO aceitamos "CO3^2-" nem "Fe3+" aqui, por design.
  static const std::regex re_sign_last(R"(^(.+?)([+-])([0-9]*)\s*$)");
  if (std::regex_match(t, m, re_sign_last)) {
    r.name = m[1].str(); ltrim(r.name); rtrim(r.name);
    int zmag = 1;
    if (!m[3].str().empty()) zmag = std::stoi(m[3].str());
    int z = (m[2].str() == "+") ? (+zmag) : (-zmag);
    r.charge = z;
    r.has_charge = true;
    return r;
  }

  // 3) Caso geral: nenhuma carga explícita
  r.name = t;
  return r;
}

// Serializa tupla simples
String make_tuple_key(const String& name, int charge, Phase ph) {
  return name + "|" + std::to_string(charge) + "|" + std::to_string(static_cast<int>(ph));
}
String make_key_name(const String& name) { return name; }
String make_key_name_charge(const String& name, int z) {
  return name + "|(" + std::to_string(z) + ")";
}
String make_key_name_phase(const String& name, Phase ph) {
  return name + "|(" + to_string(ph) + ")";
}

// Verifica lista de componentes exigidos. Aceita entradas com/sem carga/fase.
// Estratégia de matching (em ordem):
//   1) match exato com species_key (se usuário já passou “completo”)
//   2) (name,charge,phase)
//   3) (name,charge)  [relaxa fase]
//   4) (name,phase)   [relaxa carga]
//   5) (name)         [relaxa ambos]
// Retorna true se todos encontrados; imprime relatório em `os`.
bool check_components_in_db(const ReactionSet& rs,
                                   const Vec<String>& required_species,
                                   std::ostream& os)
{
  const auto cat  = build_species_catalog(rs);
  bool all_ok = true;

  os << "\n==== Verificando componentes exigidos no banco ====\n";

  for (const auto& tok : required_species) {
    const auto rq = parse_species_token(tok);

    // 1) match exato contra a forma "nocaret" do catálogo
    if (cat.full_keys.count(rq.original)) {
      os << "OK   : " << rq.original << "  (match exato)\n";
      continue;
    }

    // 2) (name,charge,phase)
    if (rq.has_charge && rq.has_phase) {
      const auto tup = make_tuple_key(rq.name, rq.charge, rq.phase);
      auto it = cat.tuple_to_full.find(tup);
      if (it != cat.tuple_to_full.end()) {
        os << "OK   : " << tok << "  -> " << it->second << "  (name+charge+phase)\n";
        continue;
      }
    }

    // 3) (name,charge) — relaxa fase
    if (rq.has_charge) {
      const auto key = make_key_name_charge(rq.name, rq.charge);
      auto it = cat.by_name_charge.find(key);
      if (it != cat.by_name_charge.end() && !it->second.empty()) {
        os << "OK   : " << tok << "  -> " << it->second.front() << "  (name+charge)\n";
        continue;
      }
    }

    // 4) (name,phase) — relaxa carga
    if (rq.has_phase) {
      const auto key = make_key_name_phase(rq.name, rq.phase);
      auto it = cat.by_name_phase.find(key);
      if (it != cat.by_name_phase.end() && !it->second.empty()) {
        os << "OK   : " << tok << "  -> " << it->second.front() << "  (name+phase)\n";
        continue;
      }
    }

    // 5) (name) — relaxa ambos
    {
      const auto key = make_key_name(rq.name);
      auto it = cat.by_name.find(key);
      if (it != cat.by_name.end() && !it->second.empty()) {
        os << "OK   : " << tok << "  -> " << it->second.front() << "  (name)\n";
        continue;
      }
    }

    // Falhou — listar sugestões "nocaret"
    all_ok = false;
    os << "FALHA: " << tok << "  nao foi encontrado no banco.\n";
    const auto byname = cat.by_name.find(rq.name);
    if (byname != cat.by_name.end() && !byname->second.empty()) {
      os << "       Sugestoes com mesmo nome base \"" << rq.name << "\":\n";
      for (const auto& sk : byname->second) os << "         - " << sk << "\n";
    } else {
      os << "       Sugestoes (todas as especies):\n";
      int cnt = 0;
      for (const auto& fk : cat.full_keys) {
        if (fk.find(rq.name) != String::npos) { os << "         - " << fk << "\n"; if (++cnt>=6) break; }
      }
    }
  }

  os << "===================================================\n";
  return all_ok;
}

// Formata "sem circunflexo": "CO3-2(aq)", "H+(aq)", "HCO3-(aq)", "H2O(l)".
String format_species_nocaret(const String& name, int charge, Phase ph) {
    String out = name;
    out.reserve(name.size() + 8);
    if (charge != 0) {
        if (charge > 0) {
            if (charge == 1) out += "+";
            else             out += "+" + std::to_string(charge);
        } else {
            if (charge == -1) out += "-";
            else              out += "-" + std::to_string(-charge);
        }
    }
    out += "(";
    out += to_string(ph);
    out += ")";
    return out;
}

// Constrói o catálogo a partir do ReactionSet
SpeciesCatalog build_species_catalog(const ReactionSet& rs) {
  SpeciesCatalog cat;
  const std::size_t species_count_hint = rs.reactions.size() * 2;
  cat.full_keys.reserve(species_count_hint);
  cat.tuple_to_full.reserve(species_count_hint);
  cat.by_name.reserve(species_count_hint);
  cat.by_name_charge.reserve(species_count_hint);
  cat.by_name_phase.reserve(species_count_hint);
  auto push = [&](const SpeciesAmount& s){
    const auto fk = format_species_nocaret(s.name, s.charge, s.phase); // << sem circunflexo
    if (!cat.full_keys.insert(fk).second) {
      return;
    }
    const String tup = make_tuple_key(s.name, s.charge, s.phase);
    cat.tuple_to_full[tup] = fk;
    cat.by_name[make_key_name(s.name)].push_back(fk);
    cat.by_name_charge[make_key_name_charge(s.name, s.charge)].push_back(fk);
    cat.by_name_phase[make_key_name_phase(s.name, s.phase)].push_back(fk);
  };

  for (const auto& rxn: rs.reactions) {
    for (const auto& s: rxn.reactants) push(s);
    for (const auto& s: rxn.products)  push(s);
  }
  return cat;
}

/* Fim funções de verificação se os componentes informados para minimização estão no banco de dados .json */
