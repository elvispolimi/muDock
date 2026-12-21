
#include <cstdint>
#include <cmath>
#include <mudock/chem/autodock_ligand.hpp>
#include <mudock/chem/grid_const.hpp>
#include <mudock/log.hpp>
#include <mudock/molecule/containers.hpp>
#include <mudock/molecule/fragments.hpp>
#include <sstream>
#include <vector>

namespace mudock {
  // Match AutoDock4's default nonbonds setup: exclude 1-2, 1-3 and 1-4 pairs.
  void autodock_ligand::nonbonds(md_container<std::vector<uint_fast8_t>, 2>& nbmatrix,
                                 const std::span<const bond> ligand_bond,
                                 const int num_atoms) {
    std::vector<std::vector<int>> neighbors(static_cast<std::size_t>(num_atoms));
    for (const auto& edge : ligand_bond) {
      neighbors[edge.source].push_back(edge.dest);
      neighbors[edge.dest].push_back(edge.source);
    }

    for (int i = 0; i < num_atoms; ++i) {
      for (int j = 0; j < num_atoms; ++j) nbmatrix.get(i, j) = i == j ? 0 : 1;
    }

    const auto exclude_pair = [&nbmatrix](const int a, const int b) {
      nbmatrix.get(a, b) = 0;
      nbmatrix.get(b, a) = 0;
    };
    for (int atom1 = 0; atom1 < num_atoms; ++atom1) {
      for (const int atom2 : neighbors[atom1]) {
        exclude_pair(atom1, atom2); // 1-2
        for (const int atom3 : neighbors[atom2]) {
          if (atom3 == atom1) continue;
          exclude_pair(atom1, atom3); // 1-3
          for (const int atom4 : neighbors[atom3]) {
            if (atom4 == atom1 || atom4 == atom2) continue;
            exclude_pair(atom1, atom4); // 1-4
          }
        }
      }
    }
  }

  // Match AutoDock4 weedbonds.cc: omit rigid-piece and torsion-adjacent pairs.
  void autodock_ligand::weed_bonds(md_container<std::vector<uint_fast8_t>, 2>& nbmatrix,
                                   const int num_atoms,
                                   const fragments<static_containers>& ligand_fragments) {
    const auto& ligand_rigid_pieces = ligand_fragments.get_rigid_pieces();

    for (int j = 0; j < num_atoms; ++j) {
      for (int i = 0; i < num_atoms; ++i) {
        if (ligand_rigid_pieces[i] == ligand_rigid_pieces[j]) nbmatrix.get(j, i) = nbmatrix.get(i, j) = 0;
      }
    }

    for (int i = 0; i < ligand_fragments.get_num_rotatable_bonds(); ++i) {
      const auto [atom_id1, atom_id2] = ligand_fragments.get_rotatable_atoms(i);
      nbmatrix.get(atom_id2, atom_id1) = 0;
      nbmatrix.get(atom_id1, atom_id2) = 0;
    }

    for (int i = 0; i < ligand_fragments.get_num_rotatable_bonds(); ++i) {
      const auto [atom_id1, atom_id2] = ligand_fragments.get_rotatable_atoms(i);
      for (int j = 0; j < ligand_fragments.get_num_rotatable_bonds(); ++j) {
        const auto [atom_id3, atom_id4] = ligand_fragments.get_rotatable_atoms(j);
        if (ligand_rigid_pieces[atom_id1] == ligand_rigid_pieces[atom_id3]) {
          nbmatrix.get(atom_id4, atom_id2) = 0;
          nbmatrix.get(atom_id2, atom_id4) = 0;
        }
        if (ligand_rigid_pieces[atom_id1] == ligand_rigid_pieces[atom_id4]) {
          nbmatrix.get(atom_id3, atom_id2) = 0;
          nbmatrix.get(atom_id2, atom_id3) = 0;
        }
        if (ligand_rigid_pieces[atom_id2] == ligand_rigid_pieces[atom_id3]) {
          nbmatrix.get(atom_id4, atom_id1) = 0;
          nbmatrix.get(atom_id1, atom_id4) = 0;
        }
        if (ligand_rigid_pieces[atom_id2] == ligand_rigid_pieces[atom_id4]) {
          nbmatrix.get(atom_id3, atom_id1) = 0;
          nbmatrix.get(atom_id1, atom_id3) = 0;
        }
      }
      for (int k = 0; k < num_atoms; ++k) {
        if (ligand_rigid_pieces[atom_id1] == ligand_rigid_pieces[k]) {
          nbmatrix.get(k, atom_id2) = 0;
          nbmatrix.get(atom_id2, k) = 0;
        }
        if (ligand_rigid_pieces[atom_id2] == ligand_rigid_pieces[k]) {
          nbmatrix.get(k, atom_id1) = 0;
          nbmatrix.get(atom_id1, k) = 0;
        }
      }
    }

    // Collect only symmetric non-bond entries; AD4 treats asymmetry as an error.
    for (int i = 0; i < num_atoms; ++i) {
      for (int j = i + 1; j < num_atoms; ++j) {
        if ((nbmatrix.get(i, j) == 1 && nbmatrix.get(j, i) == 1)) {
          non_bond_list_a1.push_back(i);
          non_bond_list_a2.push_back(j);
        } else if ((nbmatrix.get(i, j) != 0 && nbmatrix.get(j, i) == 0) ||
                   (nbmatrix.get(i, j) == 0 && nbmatrix.get(j, i) != 0)) {
          std::ostringstream oss;
          // Build the formatted string
          oss << "BUG: ASSYMMETRY detected in Non-Bond Matrix at " << i << "," << j;
          error(oss.str());
        }
      } // j
    } // i
  }

  void autodock_ligand::build_non_bond_list() {
    const auto num_atoms = this->get_base_molecule().num_atoms();

    const auto bonds = this->get_base_molecule().get_bonds();
    auto graph = make_graph(bonds, num_atoms);
    const fragments<static_containers> ligand_fragments{graph, bonds, num_atoms};

    md_container<std::vector<uint_fast8_t>, 2> nbmatrix{num_atoms, num_atoms};
    nonbonds(nbmatrix, bonds, num_atoms);
    weed_bonds(nbmatrix, num_atoms, ligand_fragments);
  }

  void autodock_ligand::precompute_vdw_hbond_parameters() {
    const auto non_bond_size = non_bond_list_a1.size();
    cA_v.resize(non_bond_size);
    cB_v.resize(non_bond_size);
    xB_v.resize(non_bond_size);
    for (size_t index = 0; index < non_bond_size; ++index) {
      const int& a1 = non_bond_list_a1[index];
      const int& a2 = non_bond_list_a2[index];

      const auto& hbond_i    = this->get_base_molecule().num_hbond(a1);
      const auto& hbond_j    = this->get_base_molecule().num_hbond(a2);
      const auto& Rij_hb_i   = Rij_hb(a1);
      const auto& Rij_hb_j   = Rij_hb(a2);
      const auto& Rii_i      = Rii(a1);
      const auto& Rii_j      = Rii(a2);
      const auto& epsij_hb_i = epsij_hb(a1);
      const auto& epsij_hb_j = epsij_hb(a2);
      const auto& epsii_i    = epsii(a1);
      const auto& epsii_j    = epsii(a2);

      // we need to determine the correct xA and xB exponents
      const int xA = autodock_internal::xA_default; // for both LJ, 12-6 and HB, 12-10, xA is 12
      int xB       = autodock_internal::xB_default; // assume we have LJ, 12-6

      fp_type Rij{(Rii_i + Rii_j) * fp_type{0.5}}, epsij{std::sqrt(epsii_i * epsii_j)};
      if ((hbond_i == 1 || hbond_i == 2) && hbond_j > 2) {
        // i is a donor and j is an acceptor.
        // i is a hydrogen, j is a heteroatom
        Rij   = Rij_hb_j;
        epsij = epsij_hb_j;
        xB    = 10;
      } else if ((hbond_i > 2) && (hbond_j == 1 || hbond_j == 2)) {
        // i is an acceptor and j is a donor.
        // i is a heteroatom, j is a hydrogen
        Rij   = Rij_hb_i;
        epsij = epsij_hb_i;
        xB    = 10;
      }
      fp_type cA{0};
      fp_type cB{0};
      if (xA != xB) {
        const fp_type tmp = epsij / static_cast<fp_type>(xA - xB);
        cA                = tmp * std::pow(Rij, static_cast<fp_type>(xA)) * static_cast<fp_type>(xB);
        cB                = tmp * std::pow(Rij, static_cast<fp_type>(xB)) * static_cast<fp_type>(xA);
      }
      cA_v[index] = cA;
      cB_v[index] = cB;
      xB_v[index] = xB;
    }
  }
} // namespace mudock
