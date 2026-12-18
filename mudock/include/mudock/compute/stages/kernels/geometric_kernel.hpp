#pragma once

#include <concepts>
#include <memory>
#include <mudock/compute/queue.hpp>
#include <mudock/cpp_implementation/chromosome.hpp>
#include <mudock/type_alias.hpp>

namespace mudock {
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
    ~geom_kernel()                             = default;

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
} // namespace mudock
