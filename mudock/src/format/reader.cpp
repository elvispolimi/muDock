

#include <algorithm>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <mudock/format/reader.hpp>
#include <mudock/format/rdkit_conversion.hpp>
#include <mudock/chem/autodock_types.hpp>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/GraphMol.h>
#include <GraphMol/MonomerInfo.h>
#include <stdexcept>
#include <string_view>

namespace mudock {
  namespace {
    std::string trim_copy(std::string value) {
      const auto begin = value.find_first_not_of(" \t\r\n");
      if (begin == std::string::npos) return {};
      const auto end = value.find_last_not_of(" \t\r\n");
      return value.substr(begin, end - begin + 1);
    }

    struct pdbqt_atom_record {
      int serial{};
      std::string atom_name;
      std::string residue_name;
      std::string element_symbol;
      int residue_id{1};
      fp_type x{}, y{}, z{}, charge{};
      element element_type{};
      int rigid_piece{};
    };

    std::string pdbqt_element(const autodock_ff type) {
      const auto token = get_description(type).name;
      if (token == "A" || token == "C") return "C";
      if (token == "NA" || token == "NS" || token == "N") return "N";
      if (token == "OA" || token == "OS" || token == "O") return "O";
      if (token == "SA" || token == "S") return "S";
      if (token == "HD" || token == "HS" || token == "H") return "H";
      return std::string(token);
    }

    template<class molecule_type>
      requires is_molecule<molecule_type>
    molecule_type parse_pdbqt_native(const std::string_view description, input_metadata* metadata = nullptr) {
      molecule_type mol;
      std::vector<pdbqt_atom_record> atoms;
      std::vector<std::string> input_atom_types;
      if (metadata != nullptr) input_atom_types.reserve(64);
      std::vector<std::pair<int, int>> branches;
      std::istringstream input{std::string(description)};
      std::string line;
      std::string molecule_name;
      int torsdof = -1;
      int current_rigid_piece = 0;
      int next_rigid_piece = 1;
      std::vector<int> rigid_piece_stack;
      auto field = [](const std::string& text, const std::size_t offset, const std::size_t count) {
        if (offset >= text.size()) return std::string{};
        return text.substr(offset, std::min(count, text.size() - offset));
      };
      while (std::getline(input, line)) {
        if (line.rfind("ATOM  ", 0) == 0 || line.rfind("HETATM", 0) == 0) {
          try {
            if (line.size() < 70) throw std::runtime_error("short PDBQT atom record");
            const auto type_token = trim_copy(field(line, 77, 2));
            pdbqt_atom_record atom;
            atom.serial = std::stoi(field(line, 6, 5));
            atom.atom_name = trim_copy(field(line, 12, 4));
            atom.residue_name = trim_copy(field(line, 17, 3));
            atom.residue_id = std::stoi(field(line, 22, 4));
            atom.x = static_cast<fp_type>(std::stod(field(line, 30, 8)));
            atom.y = static_cast<fp_type>(std::stod(field(line, 38, 8)));
            atom.z = static_cast<fp_type>(std::stod(field(line, 46, 8)));
            atom.charge = static_cast<fp_type>(std::stod(field(line, 70, 6)));
            atom.element_symbol = pdbqt_element(parse_autodock_type(type_token));
            atom.element_type = parse_element_symbol(atom.element_symbol);
            if (metadata != nullptr) input_atom_types.push_back(type_token);
            atom.rigid_piece = current_rigid_piece;
            atoms.push_back(std::move(atom));
          } catch (const std::exception& e) {
            throw std::runtime_error("Invalid PDBQT atom record: " + std::string(e.what()));
          }
        } else if (line.rfind("BRANCH", 0) == 0) {
          std::istringstream record(line.substr(6));
          int first{}, second{};
          if (!(record >> first >> second)) throw std::runtime_error("Invalid PDBQT BRANCH record");
          branches.emplace_back(first, second);
          rigid_piece_stack.push_back(current_rigid_piece);
          current_rigid_piece = next_rigid_piece++;
        } else if (line.rfind("ENDBRANCH", 0) == 0) {
          if (rigid_piece_stack.empty()) throw std::runtime_error("Unbalanced PDBQT ENDBRANCH record");
          current_rigid_piece = rigid_piece_stack.back();
          rigid_piece_stack.pop_back();
        } else if (line.rfind("TORSDOF", 0) == 0) {
          std::istringstream record(line.substr(7));
          if (!(record >> torsdof) || torsdof < 0) throw std::runtime_error("Invalid PDBQT TORSDOF record");
        } else if (line.rfind(pdbqt::molecule_name_token, 0) == 0 && molecule_name.empty()) {
          molecule_name = trim_copy(line.substr(pdbqt::molecule_name_token.size()));
        }
      }
      if (atoms.empty()) throw std::runtime_error("PDBQT contains no atom records");
      if (!rigid_piece_stack.empty()) throw std::runtime_error("Unbalanced PDBQT BRANCH record");

      // RDKit is used only to infer connectivity from the coordinates. All
      // PDBQT fields and atom ordering below come from the source records.
      std::ostringstream pdb_block;
      for (std::size_t i = 0; i < atoms.size(); ++i) {
        const auto& atom = atoms[i];
        char atom_name[5]{};
        std::snprintf(atom_name, sizeof(atom_name), "%-4.4s", atom.atom_name.c_str());
        pdb_block << "HETATM" << std::setw(5) << atom.serial << ' ' << atom_name << ' '
                 << std::setw(3) << std::left << atom.residue_name.substr(0, 3) << std::right << " A"
                 << std::setw(4) << atom.residue_id << "    " << std::fixed << std::setprecision(3)
                 << std::setw(8) << atom.x << std::setw(8) << atom.y << std::setw(8) << atom.z
                 << "  1.00  0.00          " << std::setw(2) << std::right << atom.element_symbol << "\n";
      }
      std::unique_ptr<RDKit::RWMol> rdkit_mol(RDKit::PDBBlockToMol(pdb_block.str(), false, false, 0, true));
      if (!rdkit_mol || rdkit_mol->getNumAtoms() != atoms.size())
        throw std::runtime_error("RDKit could not infer PDBQT atom connectivity");
      for (std::size_t i = 0; i < atoms.size(); ++i) {
        const auto& atom = atoms[i];
        const auto& rd_atom = *rdkit_mol->getAtomWithIdx(static_cast<unsigned int>(i));
        const auto& position = rdkit_mol->getConformer().getAtomPos(static_cast<unsigned int>(i));
        if (parse_element_symbol(rd_atom.getSymbol()) != atom.element_type ||
            std::abs(position.x - static_cast<double>(atom.x)) > 0.001 ||
            std::abs(position.y - static_cast<double>(atom.y)) > 0.001 ||
            std::abs(position.z - static_cast<double>(atom.z)) > 0.001)
          throw std::runtime_error("RDKit changed PDBQT atom order or coordinates");
      }

      std::unordered_map<int, int> serial_to_index;
      for (std::size_t i = 0; i < atoms.size(); ++i) {
        if (!serial_to_index.emplace(atoms[i].serial, static_cast<int>(i)).second)
          throw std::runtime_error("PDBQT contains duplicate atom serial numbers");
      }
      std::vector<std::pair<int, int>> branch_indices;
      branch_indices.reserve(branches.size());
      for (const auto& [first, second] : branches) {
        const auto a = serial_to_index.find(first), b = serial_to_index.find(second);
        if (a == serial_to_index.end() || b == serial_to_index.end())
          throw std::runtime_error("PDBQT BRANCH references an unknown atom serial");
        branch_indices.emplace_back(a->second, b->second);
      }
      std::vector<bond> bonds;
      bonds.reserve(rdkit_mol->getNumBonds());
      for (const auto* rd_bond : rdkit_mol->bonds()) {
        const auto a = static_cast<int>(rd_bond->getBeginAtomIdx());
        const auto b = static_cast<int>(rd_bond->getEndAtomIdx());
        // AutoDock4 infers rigid bonds only within a torsion-tree rigid piece.
        // A coordinate-close pair across two pieces is not a bond unless it is
        // an explicit BRANCH edge; retaining it would collapse the pieces and
        // incorrectly remove that pair from internal scoring.
        const auto is_branch = std::any_of(branch_indices.begin(), branch_indices.end(), [&](const auto& branch) {
          return (a == branch.first && b == branch.second) || (a == branch.second && b == branch.first);
        });
        if (atoms[a].rigid_piece != atoms[b].rigid_piece && !is_branch) continue;
        bonds.push_back({a, b, bond_type::SINGLE, false});
      }
      for (const auto& [branch_a, branch_b] : branch_indices) {
        const auto it = std::find_if(bonds.begin(), bonds.end(), [&](const bond& edge) {
          return (edge.source == branch_a && edge.dest == branch_b) ||
                 (edge.source == branch_b && edge.dest == branch_a);
        });
        if (it == bonds.end())
          bonds.push_back({branch_a, branch_b, bond_type::SINGLE, true});
        else
          it->can_rotate = true;
      }
      mol.resize(static_cast<int>(atoms.size()), static_cast<int>(bonds.size()));
      for (std::size_t i = 0; i < atoms.size(); ++i) {
        const auto& atom = atoms[i];
        const auto* rd_atom = rdkit_mol->getAtomWithIdx(static_cast<unsigned int>(i));
        mol.elements(static_cast<int>(i)) = atom.element_type;
        mol.is_aromatic(static_cast<int>(i)) = rd_atom->getIsAromatic();
        mol.x(static_cast<int>(i)) = atom.x;
        mol.y(static_cast<int>(i)) = atom.y;
        mol.z(static_cast<int>(i)) = atom.z;
        mol.charge(static_cast<int>(i)) = atom.charge;
        mol.atom_name(static_cast<int>(i)) = atom.atom_name;
        mol.residue_name(static_cast<int>(i)) = atom.residue_name;
        mol.residue_id(static_cast<int>(i)) = atom.residue_id;
      }
      std::copy(bonds.begin(), bonds.end(), mol.get_bonds().begin());
      if (metadata != nullptr) {
        pdbqt_input_metadata source;
        source.atom_types = std::move(input_atom_types);
        source.torsdof = torsdof >= 0 ? torsdof : static_cast<int>(branches.size());
        metadata->pdbqt = std::move(source);
      }
      if (!molecule_name.empty()) mol.properties.assign(property_type::NAME, std::move(molecule_name));
      return mol;
    }
  } // namespace

  template<>
  static_molecule parser<supported_format::PDBQT, static_molecule>(const std::string_view description) {
    return parse_pdbqt_native<static_molecule>(description);
  }
  template<>
  dynamic_molecule parser<supported_format::PDBQT, dynamic_molecule>(const std::string_view description) {
    return parse_pdbqt_native<dynamic_molecule>(description);
  }
  template<>
  static_molecule parser_with_input_metadata<supported_format::PDBQT, static_molecule>(
      const std::string_view description, input_metadata* metadata) {
    return parse_pdbqt_native<static_molecule>(description, metadata);
  }
  template<>
  dynamic_molecule parser_with_input_metadata<supported_format::PDBQT, dynamic_molecule>(
      const std::string_view description, input_metadata* metadata) {
    return parse_pdbqt_native<dynamic_molecule>(description, metadata);
  }
  template<>
  static_molecule parser<supported_format::MOL2, static_molecule>(const std::string_view description) {
    std::unique_ptr<RDKit::RWMol> parsed(RDKit::Mol2BlockToMol(std::string(description), false, false));
    if (!parsed) throw std::runtime_error("RDKit failed to parse MOL2 block");
    return from_rdkit_molecule<static_molecule>(*parsed);
  }
  template<>
  dynamic_molecule parser<supported_format::MOL2, dynamic_molecule>(const std::string_view description) {
    std::unique_ptr<RDKit::RWMol> parsed(RDKit::Mol2BlockToMol(std::string(description), false, false));
    if (!parsed) throw std::runtime_error("RDKit failed to parse MOL2 block");
    return from_rdkit_molecule<dynamic_molecule>(*parsed);
  }
  template<>
  static_molecule parser<supported_format::PDB, static_molecule>(const std::string_view description) {
    std::unique_ptr<RDKit::RWMol> parsed(RDKit::PDBBlockToMol(std::string(description), false, false, 0, true));
    if (!parsed) throw std::runtime_error("RDKit failed to parse PDB block");
    return from_rdkit_molecule<static_molecule>(*parsed);
  }
  template<>
  dynamic_molecule parser<supported_format::PDB, dynamic_molecule>(const std::string_view description) {
    std::unique_ptr<RDKit::RWMol> parsed(RDKit::PDBBlockToMol(std::string(description), false, false, 0, true));
    if (!parsed) throw std::runtime_error("RDKit failed to parse PDB block");
    return from_rdkit_molecule<dynamic_molecule>(*parsed);
  }
  template<>
  static_molecule parser<supported_format::SDF, static_molecule>(const std::string_view description) {
    std::unique_ptr<RDKit::RWMol> parsed(RDKit::MolBlockToMol(std::string(description), false, false, true));
    if (!parsed) throw std::runtime_error("RDKit failed to parse SDF record");
    return from_rdkit_molecule<static_molecule>(*parsed);
  }
  template<>
  dynamic_molecule parser<supported_format::SDF, dynamic_molecule>(const std::string_view description) {
    std::unique_ptr<RDKit::RWMol> parsed(RDKit::MolBlockToMol(std::string(description), false, false, true));
    if (!parsed) throw std::runtime_error("RDKit failed to parse SDF record");
    return from_rdkit_molecule<dynamic_molecule>(*parsed);
  }
  template<>
  static_molecule parser<supported_format::MOL, static_molecule>(const std::string_view description) {
    std::unique_ptr<RDKit::RWMol> parsed(RDKit::MolBlockToMol(std::string(description), false, false, true));
    if (!parsed) throw std::runtime_error("RDKit failed to parse MOL block");
    return from_rdkit_molecule<static_molecule>(*parsed);
  }
  template<>
  dynamic_molecule parser<supported_format::MOL, dynamic_molecule>(const std::string_view description) {
    std::unique_ptr<RDKit::RWMol> parsed(RDKit::MolBlockToMol(std::string(description), false, false, true));
    if (!parsed) throw std::runtime_error("RDKit failed to parse MOL block");
    return from_rdkit_molecule<dynamic_molecule>(*parsed);
  }
} // namespace mudock
