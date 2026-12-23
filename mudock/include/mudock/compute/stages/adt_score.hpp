#pragma once

#include <array>
#include <cstddef>
#include <cstring>
#include <map>
#include <memory>
#include <mutex>
#include <utility>
#include <mudock/batch.hpp>
#include <mudock/chem/autodock_grid.hpp>
#include <mudock/format/autogrid.hpp>
#include <mudock/chem/autodock_grid_types.hpp>
#include <mudock/chem/autodock_ligand.hpp>
#include <mudock/chem/autodock_payload.hpp>
#include <mudock/compute/adt_score_payload.hpp>
#include <mudock/compute/ligand_payload_registry.hpp>
#include <mudock/compute/ligand_placement.hpp>
#include <mudock/compute/stages/kernels/adt_score_kernel.hpp>
#include <mudock/data_formats/adt_score_soa.hpp>
#include <mudock/data_formats/protein_soa.hpp>
#include <vector>
#if !defined(__CUDACC__) && !defined(__HIPCC__)
  #include <mudock/compute/buffer_utils.hpp>
  #include <mudock/compute/scoring.hpp>
  #include <mudock/data_formats/soa_buffer.hpp>
#endif
#include <mudock/log.hpp>
#include <mudock/molecule.hpp>
#include <mudock/type_alias.hpp>
#include <stdexcept>
#include <string>

namespace mudock {

#if !defined(__CUDACC__) && !defined(__HIPCC__)
  inline std::shared_ptr<autodock_grid> load_adt_grid(
      const std::shared_ptr<const dynamic_molecule>& protein) {
    if (!protein) throw std::invalid_argument("ADT scoring requires a protein context");
    const auto& dpf = protein->properties.get(property_type::DPF_PATH);
    if (dpf == "N/A")
      throw std::invalid_argument("ADT scoring requires the protein DPF_PATH property");
    return std::make_shared<autodock_grid>(load_autogrid_maps(dpf));
  }

  template<typename queue_type>
  struct adt_score_grid_data {
    using buffer_type = soa_buffer<ProteinData<>, queue_type>;

    adt_score_grid_data(std::shared_ptr<queue_type> queue, const knobs& configuration)
        : buffer(std::make_shared<buffer_type>(std::move(queue), configuration)) {}

    static std::shared_ptr<adt_score_grid_data>
        get_shared(std::shared_ptr<queue_type> queue, const knobs& configuration, const autodock_grid& grid) {
      static std::mutex cache_mutex;
      static std::map<std::pair<int, device_type>, std::shared_ptr<adt_score_grid_data>> cache;
      std::shared_ptr<adt_score_grid_data> resource;
      {
        std::lock_guard lock(cache_mutex);
        const auto key   = std::pair{queue->get_id(), queue->get_dev_type()};
        const auto found = cache.find(key);
        if (found != cache.end()) {
          resource = found->second;
        } else {
          resource = std::make_shared<adt_score_grid_data>(queue, configuration);
          cache.emplace(key, resource);
        }
      }

      std::call_once(resource->initialization, [&] { resource->load_grid(grid); });
      return resource;
    }

    std::shared_ptr<buffer_type> buffer;
    std::once_flag initialization;

  private:
    void load_grid(const autodock_grid& grid) {
      const std::array<typename ProteinData<>::size_type, ProteinData<>::blocksNumber> sizes{
          3,
          1,
          static_cast<int>(grid.get_size_xyz() * num_autodock_grids())};
      buffer->bind_dimensions(sizes);
      auto protein_view = buffer->host_view();
      auto bounds       = protein_view.protein_bounds();
      auto dimensions   = protein_view.protein_dimensions();
      auto maps         = protein_view.protein_maps();

      std::memcpy(bounds.minimum().data(), grid.get_min_p(), 3 * sizeof(fp_type));
      std::memcpy(bounds.maximum().data(), grid.get_max_p(), 3 * sizeof(fp_type));
      std::memcpy(bounds.center().data(), grid.get_center_p(), 3 * sizeof(fp_type));
      dimensions.size_x()   = static_cast<int>(grid.get_size_x());
      dimensions.size_xy()  = static_cast<int>(grid.get_size_xy());
      dimensions.size_xyz() = static_cast<int>(grid.get_size_xyz());
      std::memcpy(maps.maps().data(),
                  grid.get_maps_pointer(),
                  grid.get_map_flat_size() * num_autodock_grids() * sizeof(fp_type));

      buffer->copy_host2device();
      // Other workers use this device-shared pointer from their own queues.
      buffer->get_queue()->synchronize();
    }
  };

  // TODO check that the object type and the kernel impl are the same
  // LoadCommonData=true makes this stage own binding, input loading, and H2D copy.
  template<typename buffer_type, bool LoadCommonData = true>
  struct adt_score_stage: public scoring<buffer_type, LoadCommonData> {
    using queue_type = typename buffer_type::queue_t;
    using grid_storage_type = mudock::autodock_grid;
    static constexpr const char stage_name[] = "ADT";

    adt_score_stage(std::shared_ptr<buffer_type> _data,
                    std::shared_ptr<const dynamic_molecule> protein,
                    ligand_placement _placement = {})
        : scoring<buffer_type, LoadCommonData>(_data),
          autodock_grid(load_adt_grid(protein)),
          grid_data(adt_score_grid_data<queue_type>::get_shared(
              _data->get_queue(),
              _data->configuration,
              *autodock_grid)),
          placement_center(autodock_grid->get_center()),
          placement(_placement) {}

    [[nodiscard]] point3D get_grid_center() const { return placement_center; }

    void prepare(batch<static_molecule> &batch) {
      batch_ligands                = batch.num_ligands;
      batch_atoms                  = batch.batch_max_atoms;
      const int tot_atoms_in_batch = batch_ligands * batch_atoms;

      for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index)
        apply_ligand_placement(*batch.molecules[ligand_index], placement, placement_center);

      const int scores_per_ligand =
          std::max(1, static_cast<int>((*this->data).configuration.population_number));
      if constexpr (LoadCommonData)
        this->data->bind_batch(batch);

      auto host_view = this->data->host_view();
      if constexpr (LoadCommonData)
        mudock::load_common_data(batch, host_view);
      load_coordinates(batch, host_view.pose_coordinates(), scores_per_ligand);

      auto adt_view                     = host_view.scoring_data();
      auto atom_view                    = adt_view.atom_data();
      auto num_nonbond_view             = adt_view.num_nonbond_data();
      auto nonbond_view                 = adt_view.nonbond_data();
      num_nonbond_view.num_nonbond()[0] = 0;

      auto grid_host_view     = grid_data->buffer->host_view();
      const int map_flat_size = grid_host_view.protein_dimensions().size_xyz();
      torsion_corrections.resize(static_cast<std::size_t>(batch_ligands));
      for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
        auto& ligand = *batch.molecules[ligand_index];

        autodock_ligand adt_ligand{ligand, ligand.get_payload<autodock_payload>()};
        torsion_corrections[static_cast<std::size_t>(ligand_index)] =
            static_cast<fp_type>(adt_ligand.torsdof() - ligand.num_rotamers()) *
            autodock_parameters::coeff_tors;

        for (int atom_index = 0; atom_index < ligand.num_atoms(); ++atom_index) {
          const auto type = static_cast<autodock_grid_type>(adt_ligand.atom_map_index()[atom_index]);
          if (!autodock_grid->has_map(type))
            throw std::invalid_argument("AutoGrid input has no map for ligand atom type " +
                                        std::string(get_description(type).name));
        }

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
        std::memcpy(atom_view.solpars().data() + stride_atoms,
                    adt_ligand.solpar(),
                    num_atoms * sizeof(fp_type));
        std::memcpy(atom_view.charges().data() + stride_atoms, ligand.charge(), num_atoms * sizeof(fp_type));

        std::memcpy(atom_view.map_offsets().data() + stride_atoms,
                    adt_ligand.atom_map_offsets(),
                    num_atoms * sizeof(int));
      }
      if constexpr (LoadCommonData)
        this->data->copy_host2device();

      const auto expected_data_elements =
          static_cast<std::size_t>(scores_per_ligand) * static_cast<std::size_t>(tot_atoms_in_batch);
      (void) expected_data_elements;
      assert(std::cmp_equal(this->data->host_view().pose_coordinates().metadata().size(),
                            expected_data_elements) &&
             "Number of scores per ligand does not match the allocated coordinates space");
    }

    [[nodiscard]] auto get_device_shared_queue() const { return grid_data->buffer->get_queue(); }

    void operator()() {
      assert(((this->data->host_view().scores().metadata().size() % batch_ligands) == 0) &&
             "Number of scores is not a multiple of ligands in the batch");
      auto device_view      = this->data->device_view();
      auto batch_view       = device_view.batch_info();
      auto coordinates      = device_view.pose_coordinates();
      auto scores           = device_view.scores();
      auto adt_view         = device_view.scoring_data();
      auto atom_view        = adt_view.atom_data();
      auto nonbond_view     = adt_view.nonbond_data();
      auto nonbond_offsets  = adt_view.num_nonbond_data();
      auto grid_device_view = grid_data->buffer->device_view();
      auto grid_host_view   = grid_data->buffer->host_view();
      auto bounds           = grid_device_view.protein_bounds();
      auto dimensions       = grid_host_view.protein_dimensions();
      const auto* maps      = grid_data->buffer->get_queue()->obj_required()
                                  ? grid_device_view.protein_maps().maps().data()
                                  : grid_host_view.protein_maps().maps().data();
      const int scores_per_ligand =
          std::max(1, static_cast<int>(this->data->configuration.population_number));
      adt_score_kernel<queue_type> kernel(scores_per_ligand,
                                          batch_ligands,
                                          batch_atoms,
                                          batch_view.num_atoms().data(),
                                          batch_view.num_rotamers().data(),
                                          nonbond_offsets.num_nonbond().data(),
                                          coordinates.x().data(),
                                          coordinates.y().data(),
                                          coordinates.z().data(),
                                          atom_view.vols().data(),
                                          atom_view.solpars().data(),
                                          atom_view.charges().data(),
                                          atom_view.map_offsets().data(),
                                          nonbond_view.a1().data(),
                                          nonbond_view.a2().data(),
                                          nonbond_view.cA().data(),
                                          nonbond_view.cB().data(),
                                          nonbond_view.xB().data(),
                                          maps,
                                          bounds.minimum().data(),
                                          bounds.maximum().data(),
                                          bounds.center().data(),
                                          dimensions.size_x(),
                                          dimensions.size_xy(),
                                          dimensions.size_xyz(),
                                          autodock_grid->get_inv_resolution(),
                                          autodock_grid->get_smoothing(),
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
      const std::size_t non_bonds_atoms =
          static_cast<std::size_t>(max_atoms) * static_cast<std::size_t>(max_atoms);
      std::size_t mem{0};
      mem += sizeof(fp_type) * 3 * max_atoms;       // vols, solpars, charges
      mem += sizeof(int) * max_atoms;               // map_offsets
      mem += sizeof(int);                           // num_nonbond (plus one fixed batch sentinel)
      mem += sizeof(int) * 2 * non_bonds_atoms;     // nonbond_a1, nonbond_a2
      mem += sizeof(fp_type) * 2 * non_bonds_atoms; // nonbond_cA, nonbond_cB
      mem += sizeof(int) * non_bonds_atoms;         // nonbond_xB
      return mem;
    }

    static std::size_t get_ligand_mem(const int max_atoms, const knobs conf) {
      return get_shared_ligand_mem(max_atoms, conf) + get_private_ligand_mem(max_atoms, conf);
    }

  private:
    int batch_ligands;
    int batch_atoms;

    std::shared_ptr<grid_storage_type> autodock_grid;
    std::shared_ptr<adt_score_grid_data<queue_type>> grid_data;
    point3D placement_center;
    ligand_placement placement;
    std::vector<fp_type> torsion_corrections;

    void teardown_impl(batch<static_molecule>& batch) override {
      assert(batch.num_ligands == batch_ligands && "Scoring algorithm received different batch for teardown");

      const int scores_per_ligand =
          static_cast<int>(this->data->host_view().scores().metadata().size() / batch_ligands);
      this->data->copy_device2host_block([](auto& data) -> decltype(auto) { return data.scores(); });
      (*this->data).get_queue()->synchronize();
      auto score_view = this->data->host_view().scores();
      for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
        auto& ligand          = *batch.molecules[ligand_index];
        const int score_index = ligand_index * scores_per_ligand;
        // AD4's TORSDOF correction was prepared through autodock_ligand.
        const auto torsion_correction = torsion_corrections[static_cast<std::size_t>(ligand_index)];
        for (int score_offset = 0; score_offset < scores_per_ligand; ++score_offset)
          score_view.scores()[score_index + score_offset] += torsion_correction;
        ligand.properties.assign(property_type::SCORE, std::to_string(score_view.scores()[score_index]));
      }
    };
  };
#endif

#if !defined(__CUDACC__) && !defined(__HIPCC__)
  struct adt_score {
    static void register_ligand_payloads(ligand_payload_registry& registry) {
      register_autodock_payload(registry);
    }

    template<typename buffer_type, bool LoadCommonData = true>
    using stage = adt_score_stage<buffer_type, LoadCommonData>;

    using data_layout = AdtScoreData<>;

    template<typename Batch>
    static auto batch_sizes(const Batch& batch, const knobs&) {
      const int ligands = batch.num_ligands;
      const int atoms   = batch.batch_max_atoms;
      return std::array<typename data_layout::size_type, data_layout::blocksNumber>{ligands * atoms,
                                                                                    ligands + 1,
                                                                                    ligands * atoms * atoms};
    }
  };
#endif
} // namespace mudock
