#pragma once

#include "mudock/compute/ligand_placement.hpp"

#include "mudock/type_alias.hpp"

#include <concepts>
#include <memory>
#include <mudock/chem/geom_ligand.hpp>
#include <mudock/compute/batch_multiple.hpp>
#include <mudock/compute/queue.hpp>
#include <mudock/log.hpp>
#if !defined(__CUDACC__) && !defined(__HIPCC__)
  #include <mudock/compute/buffer_utils.hpp>
  #include <mudock/data_formats/soa_buffer.hpp>
  #include <mudock/data_formats/geometric_soa.hpp>
  #include <mudock/compute/transform.hpp>
#endif
#include <mudock/cpp_implementation/centroid.hpp>
#include <mudock/cpp_implementation/chromosome.hpp>
#include <mudock/cpp_implementation/mutate_cpp.hpp>
#include <mudock/grid/point3D.hpp>
#include <mudock/molecule.hpp>

namespace mudock {
  template<typename queue_type>
  batch_multiple get_geom_transform_batch_multiple(const int, std::shared_ptr<queue_type>) {
    return {};
  }

  template<typename queue_type>
    requires std::derived_from<queue_type, queue>
  struct geom_kernel {
    static constexpr char geom_region_name[] = "geometric_trasformation";
    geom_kernel(const int batch_ligands_,
                const int batch_atoms_,
                const int chromsomes_per_ligand_,
                const chromosome* __restrict__ chromosomes_b_,
                const int* __restrict__ num_atoms_b_,
                const int* __restrict__ num_rotamers_b_,
                const fp_type* __restrict__ x_coords_b_,
                const fp_type* __restrict__ y_coords_b_,
                const fp_type* __restrict__ z_coords_b_,
                fp_type* __restrict__ x_data_b_,
                fp_type* __restrict__ y_data_b_,
                fp_type* __restrict__ z_data_b_,
                const int* __restrict__ ligand_fragments_b_,
                const int* __restrict__ ligand_fragments_start_b_,
                const int* __restrict__ frag_indices_start_b_,
                const int* __restrict__ frag_start_indices_b_,
                const int* __restrict__ frag_stop_indices_b_,
                std::shared_ptr<queue_type> q_)
        : batch_ligands(batch_ligands_),
          batch_atoms(batch_atoms_),
          chromsomes_per_ligand(chromsomes_per_ligand_),
          chromosomes_b(chromosomes_b_),
          num_atoms_b(num_atoms_b_),
          num_rotamers_b(num_rotamers_b_),
          x_coords_b(x_coords_b_),
          y_coords_b(y_coords_b_),
          z_coords_b(z_coords_b_),
          x_data_b(x_data_b_),
          y_data_b(y_data_b_),
          z_data_b(z_data_b_),
          ligand_fragments_b(ligand_fragments_b_),
          ligand_fragments_start_b(ligand_fragments_start_b_),
          frag_indices_start_b(frag_indices_start_b_),
          frag_start_indices_b(frag_start_indices_b_),
          frag_stop_indices_b(frag_stop_indices_b_),
          q(q_) {}

    void operator()();

    geom_kernel(const geom_kernel&)            = default;
    geom_kernel(geom_kernel&&)                 = default;
    geom_kernel& operator=(const geom_kernel&) = delete;
    geom_kernel& operator=(geom_kernel&&)      = delete;

    ~geom_kernel() = default;

  private:
    const int batch_ligands;
    const int batch_atoms;
    const int chromsomes_per_ligand;
    const chromosome* __restrict__ chromosomes_b;
    const int* __restrict__ num_atoms_b;
    const int* __restrict__ num_rotamers_b;
    const fp_type* __restrict__ x_coords_b;
    const fp_type* __restrict__ y_coords_b;
    const fp_type* __restrict__ z_coords_b;
    fp_type* __restrict__ x_data_b;
    fp_type* __restrict__ y_data_b;
    fp_type* __restrict__ z_data_b;
    const int* __restrict__ ligand_fragments_b;
    const int* __restrict__ ligand_fragments_start_b;
    const int* __restrict__ frag_indices_start_b;
    const int* __restrict__ frag_start_indices_b;
    const int* __restrict__ frag_stop_indices_b;
    std::shared_ptr<queue_type> q;
  };

#if !defined(__CUDACC__) && !defined(__HIPCC__)
  template<typename queue_t, typename layout_set>
    requires std::derived_from<queue_t, queue>
  struct geometric_stage: public transform<queue_t, layout_set> {
    geometric_stage(std::shared_ptr<soa_buffer<layout_set, queue_t>> _data, dynamic_molecule& protein,
              ligand_placement _placement = {})
        : transform<queue_t, layout_set>(_data),
          protein_center(protein.get_center()),
          placement(_placement) {};

    void prepare(batch<static_molecule>& batch) {
      batch_ligands                           = batch.num_ligands;
      batch_atoms                             = batch.batch_max_atoms;
      const int batch_rotamers                = batch_atoms - 3;
      const auto chromsomes_per_ligand =
          std::max(1, static_cast<int>((*this->data).configuration.population_number));
      const auto expected_chromosomes =
          static_cast<std::size_t>(batch_ligands) * static_cast<std::size_t>(chromsomes_per_ligand);
      (void) expected_chromosomes;
      assert(this->data->host_view().genetic().metadata().size() ==
                 expected_chromosomes &&
             "Chromosomes buffer not allocated before geom transform construction");

      auto geometry_host_view = this->data->host_view().geometry();
      geometry_host_view.fragments_start().values()[0] = 0;
      geometry_host_view.fragments_indices_start().values()[0] = 0;

      // TODO check what happens if coordinates are already available
      for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
        auto& ligand = *batch.molecules[ligand_index];
        geom_ligand geom_lig{ligand};
        // Atoms and bonds
        const int num_atoms = ligand.num_atoms();
        // Place the molecule according to the selected initial placement policy.
        apply_ligand_placement(ligand, placement, protein_center);

        const auto num_rotamers = ligand.num_rotamers();
        assert(batch_rotamers > num_rotamers);

        std::memcpy(geometry_host_view.fragments().values().data() +
            geometry_host_view.fragments_start().values()[ligand_index],
                    geom_lig.fragments_masks(),
                    num_atoms * num_rotamers * sizeof(int));
        geometry_host_view.fragments_start().values()[ligand_index + 1] =
          static_cast<int>(geometry_host_view.fragments_start().values()[ligand_index] +
                   (num_atoms * num_rotamers));
        std::memcpy(geometry_host_view.fragments_start_atoms().values().data() +
                geometry_host_view.fragments_indices_start().values()[ligand_index],
                    geom_lig.fragmets_starts(),
                    num_rotamers * sizeof(int));
        std::memcpy(geometry_host_view.fragments_stop_atoms().values().data() +
            geometry_host_view.fragments_indices_start().values()[ligand_index],
                    geom_lig.fragments_stops(),
                    num_rotamers * sizeof(int));
        geometry_host_view.fragments_indices_start().values()[ligand_index + 1] =
            static_cast<int>(geometry_host_view.fragments_indices_start().values()[ligand_index] + num_rotamers);
      }
      load_num_rotamers<queue_t>(batch, this->data);
      load_num_atoms<queue_t>(batch, this->data);
      load_coords<queue_t>(batch, this->data);

    }

    void set_chromosomes_buffer(const chromosome* chromosomes) { chromosomes_ = chromosomes; }

    void operator()() {
      assert(
          (this->data->host_view().genetic().metadata().size() % batch_ligands ==
           0) &&
          "Number of chromosomes per ligand is not a multiple of the number of ligands expected to be docked");

      auto batch_view = this->data->device_view().batch_info();
      auto genetic_view = this->data->device_view().genetic();
      auto data_view = this->data->device_view().scoring_coordinates();
      auto coordinates = this->data->device_view().coordinates();
      auto geometry = this->data->device_view().geometry();
      const int chromosomes_per_ligand =
          std::max(1, static_cast<int>(this->data->configuration.population_number));
      geom_kernel<queue_t> kernel(batch_ligands,
                                  batch_atoms,
                                  chromosomes_per_ligand,
                                  chromosomes_ ? chromosomes_ : genetic_view.chromosomes().data(),
                                  batch_view.num_atoms().data(),
                                  batch_view.num_rotamers().data(),
                                  coordinates.x().data(),
                                  coordinates.y().data(),
                                  coordinates.z().data(),
                                  data_view.x().data(),
                                  data_view.y().data(),
                                  data_view.z().data(),
                                  geometry.fragments().values().data(),
                                  geometry.fragments_start().values().data(),
                                  geometry.fragments_indices_start().values().data(),
                                  geometry.fragments_start_atoms().values().data(),
                                  geometry.fragments_stop_atoms().values().data(),
                                  this->data->get_queue());
      kernel();
    };

    static std::size_t get_shared_ligand_mem(const int max_atoms, const knobs conf) {
      const int chromosomes_per_ligand = std::max(1, static_cast<int>(conf.population_number));
      return sizeof(int) + sizeof(int) + 3 * sizeof(fp_type) * max_atoms +
             3 * sizeof(fp_type) * max_atoms * chromosomes_per_ligand;
    }

    static std::size_t get_private_ligand_mem(const int max_atoms, const knobs) {
      const std::size_t batch_rotamers              = static_cast<std::size_t>(max_atoms - 3);
      const std::size_t tot_rotamers_atoms_in_batch = static_cast<std::size_t>(max_atoms) * batch_rotamers;
      std::size_t mem{0};
      mem += sizeof(int) * tot_rotamers_atoms_in_batch; // ligand fragments
      mem += sizeof(int);                               // ligand_fragments_start
      mem += sizeof(int) * batch_rotamers;              // frag_start_atom_indices
      mem += sizeof(int) * batch_rotamers;              // frag_stop_atom_indices
      mem += sizeof(int);                               // frag_indices_start
      return mem;
    }

    static std::size_t get_ligand_mem(const int max_atoms, const knobs conf) {
      return get_shared_ligand_mem(max_atoms, conf) + get_private_ligand_mem(max_atoms, conf);
    }

  private:
    int batch_ligands;
    int batch_atoms;
    point<fp_type, 3> protein_center;
    ligand_placement placement;
    const chromosome* chromosomes_ = nullptr;

    void teardown_impl(batch<static_molecule>& batch) {
      const auto chromsomes_per_ligand =
          std::max(1, static_cast<int>((*this->data).configuration.population_number));
      this->data->copy_device2host();
      (*this->data).get_queue()->synchronize();
      auto  data_view = this->data->host_view().scoring_coordinates();
      for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
        auto& ligand           = *batch.molecules[ligand_index];
        const int num_atoms    = ligand.num_atoms();
        const int stride_atoms = ligand_index * batch_atoms * chromsomes_per_ligand;
        std::memcpy(ligand.x(),  data_view.x().data() + stride_atoms, num_atoms * sizeof(fp_type));
        std::memcpy(ligand.y(),  data_view.y().data() + stride_atoms, num_atoms * sizeof(fp_type));
        std::memcpy(ligand.z(),  data_view.z().data() + stride_atoms, num_atoms * sizeof(fp_type));
      }
    };
  };
#endif

#if !defined(__CUDACC__) && !defined(__HIPCC__)
  struct geometric {
    template<std::size_t ALIGNMENT, bool ALIGNMENT_ENFORCEMENT>
    using data_layout = GeometryData<ALIGNMENT, ALIGNMENT_ENFORCEMENT>;

    template<typename queue_type, typename layout_set>
    using stage = geometric_stage<queue_type, layout_set>;

    using data_layout_type = GeometryData<>;

    template<typename Batch>
    static auto batch_sizes(const Batch& batch, const knobs&) {
      std::array<typename data_layout_type::size_type, data_layout_type::blocksNumber> sizes{};
      const int ligands = batch.num_ligands;
      const int atoms = batch.batch_max_atoms;
      const int rotamers = atoms - 3;
      const int total_rotamers = ligands * rotamers;
      sizes[0] = ligands * atoms * rotamers;
      sizes[1] = ligands + 1;
      sizes[2] = total_rotamers;
      sizes[3] = total_rotamers;
      sizes[4] = ligands + 1;
      return sizes;
    }
  };
#endif
} // namespace mudock
