#pragma once

#include <array>
#include <cstddef>
#include <cstring>
#include <type_traits>
#include <mudock/batch.hpp>
#include <mudock/chem/autodock_grid_types.hpp>
#include <mudock/chem/autodock_ligand.hpp>
#include <mudock/chem/autodock_protein.hpp>
#include <mudock/compute/adt_score_inputs.hpp>
#include <mudock/compute/adt_score_kernel.hpp>
#include <mudock/compute/batch_multiple.hpp>
#include <mudock/data_formats/adt_score_soa.hpp>
#include <mudock/data_formats/pipeline_data.hpp>
#include <mudock/compute/ligand_placement.hpp>
#if !defined(__CUDACC__) && !defined(__HIPCC__)
  #include <mudock/compute/buffer_utils.hpp>
  #include <mudock/compute/scoring.hpp>
  #include <mudock/data_formats/soa_buffer.hpp>
#endif
#include <mudock/log.hpp>
#include <mudock/molecule.hpp>
#include <mudock/type_alias.hpp>

namespace mudock {

  template<typename queue_type, typename layout_set = void>
  batch_multiple get_adt_score_batch_multiple(const int, std::shared_ptr<queue_type>) {
    return {};
  }

#if !defined(__CUDACC__) && !defined(__HIPCC__)
  // TODO check that the object type and the kernel impl are the same
  template<typename queue_type, typename layout_set,
           typename protein_layout_set>
  struct adt_score_stage: public scoring<queue_type, layout_set> {
    static constexpr const char stage_name[] = "ADT";

    adt_score_stage(std::shared_ptr<soa_buffer<layout_set, queue_type>> _data,
              std::shared_ptr<soa_buffer<protein_layout_set, queue_type>> _protein_data,
              dynamic_molecule &protein,
              ligand_placement _placement = {})
        : scoring<queue_type, layout_set>(_data),
          protein_data(_protein_data),
          protein_center(protein.get_center()),
          placement(_placement) {
      if (!protein_data->is_valid()) {
        autodock_protein adt_prot(protein);

        const std::array<typename ProteinData<>::size_type, ProteinData<>::blocksNumber> sizes{
            3,
            1,
            static_cast<int>(adt_prot.get_size_xyz() * num_autodock_grids())};
        protein_data->bind_dimensions(sizes);
        auto protein_view = protein_data->host_view();
        auto bounds = protein_view.protein_bounds();
        auto dimensions = protein_view.protein_dimensions();
        auto maps = protein_view.protein_maps();

        std::memcpy(bounds.minimum().data(), adt_prot.get_min_p(), 3 * sizeof(fp_type));
        std::memcpy(bounds.maximum().data(), adt_prot.get_max_p(), 3 * sizeof(fp_type));
        std::memcpy(bounds.center().data(), adt_prot.get_center_p(), 3 * sizeof(fp_type));
        dimensions.size_x()[0]   = static_cast<int>(adt_prot.get_size_x());
        dimensions.size_xy()[0]  = static_cast<int>(adt_prot.get_size_xy());
        dimensions.size_xyz()[0] = static_cast<int>(adt_prot.get_size_xyz());
        std::memcpy(maps.maps().data(),
                    adt_prot.get_maps_pointer(),
                    adt_prot.get_map_flat_size() * num_autodock_grids() * sizeof(fp_type));

        protein_data->copy_host2device();
        // Workers use this device-shared pointer from their own queues.
        protein_data->get_queue()->synchronize();
      }
    }

    void prepare(batch<static_molecule> &batch) {
      batch_ligands                = batch.num_ligands;
      batch_atoms                  = batch.batch_max_atoms;
      const int tot_atoms_in_batch = batch_ligands * batch_atoms;

      for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index)
        // Correct protein center putting the real data structure
        apply_ligand_placement(*batch.molecules[ligand_index], placement, protein_center);

      const int scores_per_ligand =
          std::max(1, static_cast<int>((*this->data).configuration.population_number));
      if constexpr (layout_set::standalone_scoring_pipeline)
        this->data->bind_batch(batch);

      load_num_rotamers(batch, this->data);
      load_num_atoms(batch, this->data);
      load_scoring_coordinates<queue_type>(batch, this->data, scores_per_ligand);

      auto adt_view = this->data->host_view().scoring_data();
      auto atom_view = adt_view.atom_data();
      auto num_nonbond_view = adt_view.num_nonbond_data();
      auto nonbond_view = adt_view.nonbond_data();
      num_nonbond_view.num_nonbond()[0] = 0;

      auto protein_host_view = protein_data->host_view();
      const int map_flat_size = protein_host_view.protein_dimensions().size_xyz()[0];
      for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
        auto &ligand = *batch.molecules[ligand_index];

        autodock_ligand adt_ligand{ligand};

        adt_ligand.update_offsets(map_flat_size);
        const int stride_atoms = ligand_index * batch_atoms;
        // Atoms and bonds
        const int num_atoms = ligand.num_atoms();

        const auto non_bond_size = adt_ligand.non_bond_size();
        std::memcpy(nonbond_view.a1().data() + num_nonbond_view.num_nonbond()[ligand_index],
                    adt_ligand.non_bond_A(),
                    non_bond_size * sizeof(int));
        std::memcpy(nonbond_view.a2().data() + num_nonbond_view.num_nonbond()[ligand_index],
                    adt_ligand.non_bond_B(),
                    non_bond_size * sizeof(int));
        std::memcpy(nonbond_view.cA().data() + num_nonbond_view.num_nonbond()[ligand_index],
                    adt_ligand.non_bond_cA(),
                    non_bond_size * sizeof(fp_type));
        std::memcpy(nonbond_view.cB().data() + num_nonbond_view.num_nonbond()[ligand_index],
                    adt_ligand.non_bond_cB(),
                    non_bond_size * sizeof(fp_type));
        std::memcpy(nonbond_view.xB().data() + num_nonbond_view.num_nonbond()[ligand_index],
                    adt_ligand.non_bond_xB(),
                    non_bond_size * sizeof(int));
        num_nonbond_view.num_nonbond()[ligand_index + 1] =
          static_cast<int>(num_nonbond_view.num_nonbond()[ligand_index] + non_bond_size);

        // Autodock typing
        std::memcpy(atom_view.vols().data() + stride_atoms, adt_ligand.vol(), num_atoms * sizeof(fp_type));
        std::memcpy(atom_view.solpars().data() + stride_atoms, adt_ligand.solpar(), num_atoms * sizeof(fp_type));
        std::memcpy(atom_view.charges().data() + stride_atoms, ligand.charge(), num_atoms * sizeof(fp_type));

        std::memcpy(atom_view.map_offsets().data() + stride_atoms,
                    adt_ligand.atom_map_offsets(),
                    num_atoms * sizeof(int));
      }
      if constexpr (layout_set::standalone_scoring_pipeline)
        this->data->copy_host2device();

      const auto expected_data_elements =
          static_cast<std::size_t>(scores_per_ligand) * static_cast<std::size_t>(tot_atoms_in_batch);
      (void) expected_data_elements;
      assert(this->data->host_view().scoring_coordinates().metadata().size() ==
                 expected_data_elements &&
             "Number of scores per ligand does not match the allocated coordinates space");
    }

    [[nodiscard]] auto get_device_shared_queue() const { return protein_data->get_queue(); }

    adt_score_inputs inputs() const {
      auto device_view = this->data->device_view();
      auto adt_view = device_view.scoring_data();
      auto atom_view = adt_view.atom_data();
      auto nonbond_view = adt_view.nonbond_data();
      auto nonbond_offsets = adt_view.num_nonbond_data();
      auto protein_device_view = protein_data->device_view();
      auto protein_host_view = protein_data->host_view();
      auto bounds = protein_device_view.protein_bounds();
      auto dimensions = protein_host_view.protein_dimensions();
      const bool device_maps = protein_data->get_queue()->obj_required();
      const auto* maps = device_maps
                             ? protein_device_view.protein_maps().maps().data()
                             : protein_host_view.protein_maps().maps().data();
      return {atom_view.vols().data(),
              atom_view.solpars().data(),
              atom_view.charges().data(),
              atom_view.map_offsets().data(),
              nonbond_offsets.num_nonbond().data(),
              nonbond_view.a1().data(),
              nonbond_view.a2().data(),
              nonbond_view.cA().data(),
              nonbond_view.cB().data(),
              nonbond_view.xB().data(),
              maps,
              bounds.minimum().data(),
              bounds.maximum().data(),
              bounds.center().data(),
              dimensions.size_x()[0],
              dimensions.size_xy()[0],
              dimensions.size_xyz()[0]};
    }

    void operator()() {
      assert(
          ((this->data->host_view().scores().metadata().size() % batch_ligands) == 0) &&
          "Number of scores is not a multiple of ligands in the batch");
      const auto scoring = inputs();
      auto batch_view = this->data->device_view().batch_info();
      auto coordinates = this->data->device_view().scoring_coordinates();
      auto scores = this->data->device_view().scores();
      const int scores_per_ligand =
          std::max(1, static_cast<int>(this->data->configuration.population_number));
      adt_score_kernel<queue_type> kernel(scores_per_ligand,
                                          batch_ligands,
                                          batch_atoms,
                                          batch_view.num_atoms().data(),
                                          batch_view.num_rotamers().data(),
                                          scoring.nonbond_offsets,
                                          coordinates.x().data(),
                                          coordinates.y().data(),
                                          coordinates.z().data(),
                                          scoring.atom_volumes,
                                          scoring.atom_solvation_parameters,
                                          scoring.atom_charges,
                                          scoring.atom_map_offsets,
                                          scoring.nonbond_atom1,
                                          scoring.nonbond_atom2,
                                          scoring.nonbond_coeff_a,
                                          scoring.nonbond_coeff_b,
                                          scoring.nonbond_exponent_b,
                                          scoring.protein_maps,
                                          scoring.protein_minimum,
                                          scoring.protein_maximum,
                                          scoring.protein_center,
                                          scoring.map_size_x,
                                          scoring.map_size_xy,
                                          scoring.map_size_xyz,
                                          scores.scores().data(),
                                          this->data->get_queue());
      kernel();
    }

    static std::size_t get_shared_ligand_mem(const int max_atoms, const knobs conf) {
      const int scores_per_ligand = std::max(1, static_cast<int>(conf.population_number));
      return sizeof(int) * 2 + sizeof(fp_type) * scores_per_ligand +
             sizeof(fp_type) * 3 * max_atoms * scores_per_ligand;
    }

    static std::size_t get_private_ligand_mem(const int max_atoms, const knobs) {
      const std::size_t non_bonds_atoms = static_cast<std::size_t>(max_atoms) *
                                          static_cast<std::size_t>(max_atoms);
      std::size_t mem{0};
      mem += sizeof(fp_type) * 3 * max_atoms;                         // vols, solpars, charges
      mem += sizeof(int) * max_atoms;                                 // map_offsets
      mem += sizeof(int);                                           // num_nonbond (plus one fixed batch sentinel)
      mem += sizeof(int) * 2 * non_bonds_atoms;                       // nonbond_a1, nonbond_a2
      mem += sizeof(fp_type) * 2 * non_bonds_atoms;                   // nonbond_cA, nonbond_cB
      mem += sizeof(int) * non_bonds_atoms;                           // nonbond_xB
      return mem;
    }

    static std::size_t get_ligand_mem(const int max_atoms, const knobs conf) {
      return get_shared_ligand_mem(max_atoms, conf) + get_private_ligand_mem(max_atoms, conf);
    }

  private:
    int batch_ligands;
    int batch_atoms;

    std::shared_ptr<soa_buffer<protein_layout_set, queue_type>> protein_data;
    point<fp_type, 3> protein_center;
    ligand_placement placement;

    void teardown_impl(batch<static_molecule> &batch) override {
      assert(batch.num_ligands == batch_ligands && "Scoring algorithm received different batch for teardown");

      const int scores_per_ligand = static_cast<int>(
          this->data->host_view().scores().metadata().size() / batch_ligands);
      // TODO is it copying everything?? We need only scores
      this->data->copy_device2host_scores();
      (*this->data).get_queue()->synchronize();
      auto score_view = this->data->host_view().scores();
      for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
        auto &ligand          = *batch.molecules[ligand_index];
        const int score_index = ligand_index * scores_per_ligand;
        ligand.properties.assign(property_type::SCORE, std::to_string(score_view.scores()[score_index]));
      }
    };
  };
#endif

#if !defined(__CUDACC__) && !defined(__HIPCC__)
  struct adt_score {
    template<std::size_t ALIGNMENT, bool ALIGNMENT_ENFORCEMENT>
    using data_layout = AdtScoreData<ALIGNMENT, ALIGNMENT_ENFORCEMENT>;

    template<typename queue_type, typename layout_set>
    using stage = adt_score_stage<queue_type, layout_set, ProteinData<>>;

    using data_layout_type = AdtScoreData<>;

    template<typename Batch>
    static auto batch_sizes(const Batch& batch, const knobs&) {
      std::array<typename data_layout_type::size_type, data_layout_type::blocksNumber> sizes{};
      const int ligands = batch.num_ligands;
      const int atoms = batch.batch_max_atoms;
      sizes[0] = ligands * atoms;
      sizes[1] = ligands + 1;
      sizes[2] = ligands * atoms * atoms;
      return sizes;
    }
  };
#endif
} // namespace mudock
