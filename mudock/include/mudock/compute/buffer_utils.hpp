#pragma once

#include <cstring>
#include <mudock/batch.hpp>
#include <mudock/molecule.hpp>
#include <mudock/type_alias.hpp>

namespace mudock {

  template<typename coordinates_view>
  void load_coordinates(batch<static_molecule> &batch,
                        coordinates_view coordinates,
                        const int scores_per_ligand = 1) {
    const auto batch_ligands = batch.num_ligands;
    const auto batch_atoms   = batch.batch_max_atoms;
    for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
      auto &ligand        = *batch.molecules[ligand_index];
      const int num_atoms = ligand.num_atoms();
      const auto x = ligand.x(), y = ligand.y(), z = ligand.z();
      for (int score_index = 0; score_index < scores_per_ligand; ++score_index) {
        const int score_offset = ligand_index * batch_atoms * scores_per_ligand + score_index * batch_atoms;
        std::memcpy(coordinates.x().data() + score_offset, x, num_atoms * sizeof(fp_type));
        std::memcpy(coordinates.y().data() + score_offset, y, num_atoms * sizeof(fp_type));
        std::memcpy(coordinates.z().data() + score_offset, z, num_atoms * sizeof(fp_type));
      }
    }
  }

  template<typename batch_info_view>
  void load_batch_info(batch<static_molecule> &batch, batch_info_view view) {
    const auto batch_ligands = batch.num_ligands;
    for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
      auto &ligand                      = *batch.molecules[ligand_index];
      view.num_rotamers()[ligand_index] = static_cast<int>(ligand.num_rotamers());
      view.num_atoms()[ligand_index]    = ligand.num_atoms();
    }
  }

  template<typename layout_view>
  void load_common_data(batch<static_molecule>& batch, layout_view view) {
    if constexpr (requires { view.batch_info(); })
      load_batch_info(batch, view.batch_info());
    if constexpr (requires { view.coordinates(); })
      load_coordinates(batch, view.coordinates());
  }
} // namespace mudock
