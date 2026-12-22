#pragma once

#include <GraphMol/FileParsers/MolWriters.h>
#include <mudock/format/mol2.hpp>
#include <mudock/format/rdkit_conversion.hpp>
#include <mudock/format/supported_format.hpp>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace mudock {
  template<supported_format format, class molecule_type>
    requires is_molecule<molecule_type>
  void writer(const molecule_type& molecule, std::ostream& output, std::string_view scoring_function = {});

  template<>
  inline void writer<supported_format::MOL2, static_molecule>(const static_molecule& molecule,
                                                              std::ostream& output,
                                                              const std::string_view scoring_function) {
    mol2::print(molecule, output, scoring_function);
  }
  template<>
  inline void writer<supported_format::MOL2, dynamic_molecule>(const dynamic_molecule& molecule,
                                                               std::ostream& output,
                                                               const std::string_view scoring_function) {
    mol2::print(molecule, output, scoring_function);
  }

  template<class molecule_type>
    requires is_molecule<molecule_type>
  inline void writer_sdf(const molecule_type& molecule,
                         std::ostream& output,
                         const std::string_view scoring_function = {}) {
    auto rdkit_molecule = to_rdkit_molecule(molecule);
    if (!scoring_function.empty())
      rdkit_molecule.setProp("SCORING_FUNCTION", std::string(scoring_function));
    const auto& score = molecule.properties.get(property_type::SCORE);
    const auto& source = molecule.properties.get(property_type::SOURCE_PATH);

    RDKit::STR_VECT properties;
    if (score != "N/A")
      properties.emplace_back("SCORE");
    if (!scoring_function.empty())
      properties.emplace_back("SCORING_FUNCTION");
    if (source != "N/A")
      properties.emplace_back("SOURCE_PATH");
    output << RDKit::SDWriter::getText(rdkit_molecule, -1, true, false, -1, &properties);
  }

  template<>
  inline void writer<supported_format::SDF, static_molecule>(const static_molecule& molecule,
                                                             std::ostream& output,
                                                             const std::string_view scoring_function) {
    writer_sdf(molecule, output, scoring_function);
  }
  template<>
  inline void writer<supported_format::SDF, dynamic_molecule>(const dynamic_molecule& molecule,
                                                              std::ostream& output,
                                                              const std::string_view scoring_function) {
    writer_sdf(molecule, output, scoring_function);
  }
} // namespace mudock
