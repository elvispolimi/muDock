#include <cassert>
#include <mudock/compute/reorder_buffer.hpp>
#include <mudock/sycl_implementation/geom_transform_sycl.hpp>
#include <mudock/sycl_implementation/queue_sycl_kernels.hpp>
#include <mudock/sycl_implementation/mutate.hpp>
#include <mudock/molecule.hpp>
#include <mudock/sycl_implementation/sycl_utils.hpp>
#include <mudock/log.hpp>
#include <mudock/utils.hpp>
#include <stdexcept>

#ifndef MUDOCK_SYCL_WG_SIZE
  #define MUDOCK_SYCL_WG_SIZE 32
#endif

namespace mudock {

  template<>
  void geom_kernel<queue_sycl>::operator()() {
    //TODO check grid/dimensions
    constexpr_switch_bucket<0, reorder_buffer<static_molecule>::get_num_atom_clusters(), 1>(
        [&](const auto atom_index) {
          const auto max_atoms = reorder_buffer<static_molecule>::atoms_clusters[atom_index];
          q->invoke_kernel<apply_sycl<max_atoms>>(batch_ligands,
                                                  MUDOCK_SYCL_WG_SIZE,
                                                  chromsomes_per_ligand,
                                                  batch_atoms,
                                                  x_coords_b,
                                                  y_coords_b,
                                                  z_coords_b,
                                                  x_data_b,
                                                  y_data_b,
                                                  z_data_b,
                                                  chromosomes_b,
                                                  ligand_fragments_b,
                                                  ligand_fragments_start_b,
                                                  frag_start_indices_b,
                                                  frag_stop_indices_b,
                                                  frag_indices_start_b,
                                                  num_rotamers_b,
                                                  num_atoms_b);
        },
        batch_atoms,
        reorder_buffer<static_molecule>::atoms_clusters.data());
  }

} // namespace mudock
