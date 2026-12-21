#include "reading.hpp"
#include <cstdlib>


auto split_string (const String &s) -> Vec<String>
{
  Vec<String> result;
  Vec<char> line (s.begin(),s.end());
  int n = -1;
  for (unsigned i = 0; i < line.size(); i++)
  {
    if (std::isgraph(line[i]))
    {
      if (i==0) 
      {
        result.push_back(String{line[i]}); 
        n++;
      }
      else if ((i!=0) && ((line[i-1]==' ') || (line[i-1]=='\t')))
      {
        result.push_back(String{line[i]});
        n++;
      }
      else
      {
        result[n].append(String{line[i]});
      } 
    } 
  }
  return result;
}

auto get_param(std::ifstream &file) -> double
{
  String line;
  getline (file,line);
  auto parameters = split_string(line);
  return std::stod(parameters[1]);
}

auto read_pcsaft_database(int nspecies, Vec<String> species, String file,
  Map<String,PcsaftEOSModel> types,Vec<String> &pcsaft_type, param &parameters) -> void
{
  // The number of parameters of pcsaft; zero keeps an unknown model type from skipping lines.
  int n_param = 0;

  auto& m = parameters.m;
  auto& sigma = parameters.sigma;
  auto& epsilon = parameters.epsilon;
  auto& eassoc = parameters.eassoc;
  auto& kappa = parameters.kappa;
  auto& k_ij = parameters.kij;
  auto& n_donor_sites = parameters.n_donor_sites;
  auto& n_accep_sites = parameters.n_accep_sites;
  auto& charge = parameters.charge;
  auto& dielec_const = parameters.dielec_const;
  
  std::ifstream input_file (file);
  if (!input_file.is_open()) {
    std::cout << "Error opening Pcsaft database file: `" << file << "`." << std::endl; 
    exit(0);
  }

  auto i = 0;
  // Whether the current database entry was consumed; defined for every switch branch.
  bool test = false;
  String line;
  for (auto i=0;i<2;i++) input_file.ignore(100,'\n'); // skipping 2 first lines of Pcsaft database file    
  while(getline (input_file,line))
  { 
    // getting species name
    auto substring = split_string(line);
    
    // getting species pcsaft type
    getline (input_file,line);
    pcsaft_type[i] = split_string(line)[1];

    switch (types[pcsaft_type[i]])
    {
    case (PCSAFT):
      n_param = 3;
      test = false;
      for (auto j = 0; j < nspecies; j++)
      {
        if (substring[2]==species[j])
        { 
          m[j] = get_param(input_file); 
          sigma[j] = get_param(input_file);
          epsilon[j] = get_param(input_file);
          i++; 
          test = true;
          break;
        } 
      }
      break;
    case (A_PCSAFT):
      n_param = 7;
      test = false;
      for (auto j = 0; j < nspecies; j++)
      {
        if (substring[2]==species[j])
        { 
          m[j] = get_param(input_file); 
          sigma[j] = get_param(input_file);
          epsilon[j] = get_param(input_file);
          kappa[j] = get_param(input_file);
          eassoc[j] = get_param(input_file);
          n_donor_sites[j] = get_param(input_file);
          n_accep_sites[j] = get_param(input_file);
          //std::cout << m(j) << " " << sigma(j) << " " << epsilon(j) << " " 
          //  << eassoc(j) << " " << n_acceptor_sites[j] << " " << std::endl;
          i++; 
          test = true;
          break;
        } 
      }      
      break;
    case (E_PCSAFT):
      n_param = 9;
      test = false;
      for (auto j = 0; j < nspecies; j++)
      {
        if (substring[2]==species[j])
        { 
          m[j] = get_param(input_file); 
          sigma[j] = get_param(input_file);
          epsilon[j] = get_param(input_file);
          kappa[j] = get_param(input_file);
          eassoc[j] = get_param(input_file);
          n_donor_sites[j] = get_param(input_file);
          n_accep_sites[j] = get_param(input_file);
          charge[j] = get_param(input_file);
          dielec_const[j] = get_param(input_file);
          //std::cout << m(j) << " " << sigma(j) << " " << epsilon(j) << " " 
          //  << eassoc(j) << " " << n_acceptor_sites[j] << " "
          // << charge[j] << " " << dielec_const[j] << " " << std::endl;
          i++; 
          test = true;
          break;
        } 
      }      
      break;           
    default:
      //not working
      // Unknown model type: no parameter count is known, so no lines are skipped.
      n_param = 0;
      test = false;
      std::cout << "Not available pcsaft model named " << pcsaft_type[i] << std::endl;
      break;
    }
    if (i==nspecies) break;
    if (!test) {for (int k=0;k<n_param;k++) input_file.ignore(100,'\n');}
  }
  input_file.close();

  // Testing if all input species are present in the database
  for (auto j = 0; j < nspecies; j++) 
  {
    if (m[j] == 0. || sigma[j] == 0. ||epsilon[j] == 0.)
      std::cout << "\nSpecies index " << j << " is not present in the database" << std::endl;
  }
}


auto getSigmaComponentsPair(int ncomp, int ncompChangindSigma, Vec<String> &species_names,
  Vec<String> &changingSigma, Vec<Pair<String,int>> &SigmaComponents) -> void
{
  auto contSigmaChangingComp = 0;
  for (auto i = 0; i < ncomp; i++) 
  { 
    for (auto j = 0; j < ncompChangindSigma; j++)  
      {
        if (species_names[i] == changingSigma[j])
          {
            SigmaComponents[contSigmaChangingComp].first = species_names[i]; 
            SigmaComponents[contSigmaChangingComp].second = i;              
            contSigmaChangingComp++;
            break;
          }
      }  
  }
}

auto read_standard_properties(const String& file_path,
                              const Vec<String>& component_names,
                              Vec<StandardProperties>& properties) -> void {
    // Resolve the user-supplied database at startup and stop if it is unavailable.
    const char* override_path = std::getenv("LTFD_STANDARD_PROPS");
    const String resolved_path = override_path && *override_path ? override_path : file_path;
    std::ifstream file(resolved_path);
    if (!file.is_open()) {
        std::cerr << "Error opening standard properties file: " << resolved_path
                  << "\nObtain Table 3 of Leal et al. (2024), doi:10.26434/chemrxiv-2024-b2hhb."
                  << "\nSee docs/USAGE.md and databases/pcsaft/standardProps.example.yaml. "
                  << "Set LTFD_STANDARD_PROPS or supply the default file.\n";
        std::exit(EXIT_FAILURE);
    }

    std::unordered_set<String> wanted(component_names.begin(), component_names.end());

    String line;
    StandardProperties current_prop;
    bool reading_compound = false;
    bool compound_wanted = false;

    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }

        while (!line.empty() && (line[0] == ' ' || line[0] == '\t')) {
            line = line.substr(1);
        }

        if (line[0] == '-') {
            if (reading_compound && compound_wanted) {
                properties.push_back(current_prop);
            }
            current_prop = StandardProperties();
            reading_compound = true;
            compound_wanted = false;

            line = line.substr(1);
            while (!line.empty() && (line[0] == ' ' || line[0] == '\t')) {
                line = line.substr(1);
            }

            size_t colon_pos = line.find(':');
            if (colon_pos != String::npos) {
                String key = line.substr(0, colon_pos);
                String value = line.substr(colon_pos + 1);

                while (!key.empty() && (key[0] == ' ' || key[0] == '\t')) key = key.substr(1);
                while (!key.empty() && (key.back() == ' ' || key.back() == '\t')) key.pop_back();
                while (!value.empty() && (value[0] == ' ' || value[0] == '\t')) value = value.substr(1);
                while (!value.empty() && (value.back() == ' ' || value.back() == '\t')) value.pop_back();
                while (!value.empty() && (value.back() == '\r')) value.pop_back();

                if (key == "species") {
                    current_prop.species = value;
                    if (wanted.count(value)) {
                        compound_wanted = true;
                    }
                }
            }
            continue;
        }

        if (!reading_compound) continue;

        size_t colon_pos = line.find(':');
        if (colon_pos != String::npos) {
            String key = line.substr(0, colon_pos);
            String value = line.substr(colon_pos + 1);

            while (!key.empty() && (key[0] == ' ' || key[0] == '\t')) key = key.substr(1);
            while (!key.empty() && (key.back() == ' ' || key.back() == '\t')) key.pop_back();
            while (!value.empty() && (value[0] == ' ' || value[0] == '\t')) value = value.substr(1);
            while (!value.empty() && (value.back() == ' ' || value.back() == '\t')) value.pop_back();
            while (!value.empty() && (value.back() == '\r')) value.pop_back();

            if (key == "species") {
                current_prop.species = value;
            } else {
                size_t paren_pos = key.find('(');
                if (paren_pos != String::npos) {
                    key = key.substr(0, paren_pos);
                }
                while (!key.empty() && (key.back() == ' ' || key.back() == '\t')) key.pop_back();

                try {
                    double num_value = std::stod(value);
                    if (key == "a") current_prop.a = num_value;
                    else if (key == "b") current_prop.b = num_value;
                    else if (key == "c") current_prop.c = num_value;
                    else if (key == "G_r") current_prop.G_r = num_value;
                    else if (key == "H_r") current_prop.H_r = num_value;
                    else if (key == "Cp_r") current_prop.Cp_r = num_value;
                } catch (const std::exception& e) {
                    std::cout << "Warning: Could not convert value '" << value << "' to number for key '" << key << "'\n";
                }
            }
        }
    }

    if (reading_compound && compound_wanted) {
        properties.push_back(current_prop);
    }

    for (auto& comp : properties) {
        size_t open_paren = comp.species.find('(');
        size_t close_paren = comp.species.find(')');
        if (open_paren != String::npos && close_paren != String::npos) {
            comp.phase = comp.species.substr(open_paren + 1, close_paren - open_paren - 1);
        }
    }

    for (const auto& name : component_names) {
        bool found = false;
        for (const auto& comp : properties) {
            if (comp.species == name) { found = true; break; }
        }
        if (!found) {
            std::cout << "Component '" << name << "' not found in standard properties database." << std::endl;
        }
    }

    // Ensure returned properties follow the same order as component_names
    Vec<StandardProperties> ordered_properties;
    ordered_properties.reserve(component_names.size());
    for (const auto& name : component_names) {
        auto it = std::find_if(properties.begin(), properties.end(),
                               [&name](const StandardProperties& sp) {
                                   return sp.species == name;
                               });
        if (it != properties.end()) {
            ordered_properties.push_back(*it);
        } else {
            StandardProperties missing{};
            missing.species = name;
            ordered_properties.push_back(missing);
        }
    }
    properties.swap(ordered_properties);
}
