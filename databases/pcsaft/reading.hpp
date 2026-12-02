#pragma once

#include "../../PCSAFT/includes.hpp"
#include "../../PCSAFT/definitions.hpp"


auto split_string (const String &s) -> Vec<String>;

auto get_param(std::ifstream &file) -> double;

auto read_pcsaft_database(int nspecies, Vec<String> species, String file,
  Map<String,PcsaftEOSModel> types,Vec<String> &pcsaft_type, param &parameters) -> void;

auto getSigmaComponentsPair(int ncomp, int ncompChangindSigma, Vec<String> &species_names,
  Vec<String> &changingSigma, Vec<Pair<String,int>> &SigmaComponents) -> void;

auto read_standard_properties(const String& file_path,
                              const Vec<String>& component_names,
                              Vec<StandardProperties>& properties) -> void;
