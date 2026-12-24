#pragma once

#include <iomanip>
#include <mudock/chem/bond_types.hpp>
#include <mudock/molecule.hpp>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace mudock {
  struct mol2_tokens {
    static constexpr auto MOLECULE_TOKEN = "@<TRIPOS>MOLECULE";
  };

  namespace detail {
    inline const char* print_mol2_bond_type(const bond_type type) {
      switch (type) {
        case bond_type::SINGLE: return "1";
        case bond_type::DOUBLE: return "2";
        case bond_type::TRIPLE: return "3";
        case bond_type::AMIDE: return "am";
        case bond_type::AROMATIC: return "ar";
        default: throw std::runtime_error("Unsupported internal bond type for MOL2 output");
      }
    }

  } // namespace detail

  class mol2 {
  public:
    static constexpr auto MOLECULE_TOKEN = mol2_tokens::MOLECULE_TOKEN;

    std::string_view::size_type next_molecule_start_index(std::string_view text) const;

    template<class molecule_type>
      requires is_molecule<molecule_type>
    static void print(const molecule_type& molecule,
                      std::ostream& out_s,
                      const std::string_view scoring_function = {}) {
      // Header
      out_s << "@<TRIPOS>MOLECULE" << std::endl;
      out_s << molecule.properties.get(property_type::NAME) << std::endl;
      out_s << molecule.num_atoms() << " " << molecule.num_bonds() << " 0 0 0"
            << std::endl; // Atom count, bond count, etc.
      out_s << "SMALL" << std::endl;
      out_s << "USER_CHARGES" << std::endl;
      out_s << std::endl;

      // Atoms
      out_s << "@<TRIPOS>ATOM" << std::endl;
      for (int atom_index = 0; atom_index < molecule.num_atoms(); ++atom_index) {
        const auto element_symbol = std::string_view{get_description(molecule.elements(atom_index)).symbol};

        const std::string generated_atom_name = std::string(element_symbol) + std::to_string(atom_index + 1);

        const auto& stored_atom_name = molecule.atom_name(atom_index);

        const auto atom_name = stored_atom_name.empty() ? std::string_view{generated_atom_name}
                                                        : std::string_view{stored_atom_name};

        const auto sybyl_type = molecule.sybyl_type(atom_index);

        const auto atom_type =
            sybyl_type == sybyl_atom_type::UNKNOWN ? element_symbol : to_string(sybyl_type);

        const auto residue_id    = molecule.residue_id(atom_index);
        const auto& residue_name = molecule.residue_name(atom_index);
        out_s << std::setw(5) << atom_index + 1 << " " << std::setw(8) << atom_name << " " << std::setw(10)
              << std::fixed << std::setprecision(4) << molecule.x(atom_index) << " " << std::setw(10)
              << std::fixed << std::setprecision(4) << molecule.y(atom_index) << " " << std::setw(10)
              << std::fixed << std::setprecision(4) << molecule.z(atom_index) << " " << std::setw(8)
              << atom_type << " " << std::setw(5) << residue_id << " " << std::setw(8) << residue_name << " "
              << std::setw(10) << std::fixed << std::setprecision(4) << molecule.charge(atom_index)
              << std::endl;
      }

      // Bonds
      out_s << "@<TRIPOS>BOND" << std::endl;
      for (int bond_index = 0; bond_index < molecule.num_bonds(); ++bond_index) {
        const auto bond = molecule.bonds(bond_index);
        out_s << std::setw(5) << bond_index + 1 << " " << std::setw(5) << bond.source + 1 << " "
              << std::setw(5) << bond.dest + 1 << " " << std::setw(2)
              << detail::print_mol2_bond_type(bond.type) << std::endl;
      }
      out_s << std::endl;

      out_s << "@<TRIPOS>COMMENT" << std::endl;
      const auto& name = molecule.properties.get(property_type::NAME);
      if (name != "N/A")
        out_s << "NAME " << name << std::endl;
      if (!scoring_function.empty())
        out_s << "SCORING_FUNCTION " << scoring_function << std::endl;
      const auto& score = molecule.properties.get(property_type::SCORE);
      if (score != "N/A")
        out_s << "SCORE " << score << std::endl;
      const auto& source = molecule.properties.get(property_type::SOURCE_PATH);
      if (source != "N/A")
        out_s << "SOURCE_PATH " << source << std::endl;
      out_s << std::endl;
    }
  };

} // namespace mudock
