#include <array>
#include <cassert>
#include <memory>
#include <mudock/chem/autodock_grid_types.hpp>
#include <mudock/chem/autodock_parameters.hpp>
#include <mudock/chem/grid_const.hpp>
#include <mudock/chem/mehler_solmajer.hpp>
#include <mudock/compute/stages/kernels/adt_score_kernel.hpp>
#include <mudock/compute/devices_memory.hpp>
#include <mudock/compute/reorder_buffer.hpp>
#include <mudock/cuda_implementation/adt_score_cuda.cuh>
#include <mudock/cuda_implementation/cuda_utils.cuh>
#include <mudock/molecule.hpp>
#include <mudock/type_alias.hpp>
#include <mudock/utils.hpp>
#include <stdexcept>
#include <stdio.h>

#define BUCKET_MULTIPLIER 3
#define FLATTENED_3D(x, y, z, index_x, index_xy) (index_xy * (z) + (y) * index_x + (x))

namespace mudock {
  __device__ static constexpr fp_type EINTCLAMP_CUDA{autodock_internal::EINTCLAMP};
  __device__ static constexpr fp_type A{mehler_solmajer::A};
  __device__ static constexpr fp_type B{mehler_solmajer::B};
  __device__ static constexpr fp_type rk{mehler_solmajer::rk};
  __device__ static constexpr fp_type lambda_B{mehler_solmajer::lambda_B};

  __device__ static constexpr fp_type RMIN_ELEC_SQUARE_CUDA = autodock_score::RMIN_ELEC_SQUARE;
  __device__ static constexpr fp_type sigma_square_cuda     = autodock_score::sigma_square;

  __device__ __constant__ fp_type map_min_const[3];
  __device__ __constant__ fp_type map_max_const[3];
  __device__ __constant__ fp_type map_center_const[3];

  constexpr int k_max_devices = 16;

  device_memory_array<k_max_devices, fp_type> cuda_constant_memory;

  void init_device(const int dev,
                   const fp_type* map_min,
                   const fp_type* map_max,
                   const fp_type* map_center) {
    // Thread-safe, exactly-once initialization of the constant metadata.
    cuda_constant_memory.init(
        dev,
        std::function<std::unique_ptr<fp_type>()>([&]() {
          MUDOCK_CHECK(cudaSetDevice(dev));
          // MUDOCK_CHECK(cudaStreamCreate(&stream));
          MUDOCK_CHECK(
              cudaMemcpyToSymbol(map_min_const, map_min, 3 * sizeof(fp_type), 0, cudaMemcpyDeviceToDevice));
          MUDOCK_CHECK(
              cudaMemcpyToSymbol(map_max_const, map_max, 3 * sizeof(fp_type), 0, cudaMemcpyDeviceToDevice));
          MUDOCK_CHECK(cudaMemcpyToSymbol(map_center_const,
                                          map_center,
                                          3 * sizeof(fp_type),
                                          0,
                                          cudaMemcpyDeviceToDevice));
          MUDOCK_CHECK(cudaDeviceSynchronize());
          // TODO implement RAI to release constant memory
          return std::make_unique<fp_type>(0);
        }));
  }

  __device__ __forceinline__ fp_type trilinear_interpolation_cuda(const fp_type* __restrict__ map,
                                                                  const fp_type* __restrict__ coeffs,
                                                                  const int& map_index_x,
                                                                  const int& map_index_xy) {
    fp_type value{0};
    value = coeffs[0] * map[0] + value;
    value = coeffs[1] * map[map_index_xy] + value;
    value = coeffs[2] * map[map_index_x] + value;
    value = coeffs[3] * map[map_index_x + map_index_xy] + value;
    value = coeffs[4] * map[1] + value;
    value = coeffs[5] * map[1 + map_index_xy] + value;
    value = coeffs[6] * map[1 + map_index_x] + value;
    value = coeffs[7] * map[1 + map_index_x + map_index_xy] + value;

    return value;
  }

  __device__ __forceinline__ fp_type smoothed_vdw_hbond_cuda(const fp_type cA,
                                                             const fp_type cB,
                                                             const int xB,
                                                             const fp_type distance,
                                                             const fp_type smoothing) {
    // AD4 samples the radial potential every 1/A_DIV Å in a window of width
    // r_smooth centered on the pair distance, then uses the lowest sample.
    // This reduces sensitivity to tiny coordinate changes and must match
    // AutoDock4's sampled-table behavior.
    const fp_type half_smoothing = smoothing / fp_type{2};
    fp_type lower = distance - half_smoothing;
    if (lower < fp_type{0}) lower = fp_type{0};
    const fp_type upper = distance + half_smoothing;
    const int first = static_cast<int>(lower * autodock_internal::A_DIV);
    int last = static_cast<int>(upper * autodock_internal::A_DIV);
    if (last >= autodock_internal::NEINT) last = autodock_internal::NEINT - 1;

    fp_type energy = EINTCLAMP_CUDA;
    for (int i = first; i <= last; ++i) {
      if (i == 0) continue;
      const fp_type r = static_cast<fp_type>(i) / autodock_internal::A_DIV;
      const fp_type rA = powf(r, static_cast<fp_type>(autodock_internal::xA_default));
      const fp_type rB = powf(r, static_cast<fp_type>(xB));
      const fp_type candidate = cA / rA - cB / rB;
      if (candidate < energy) energy = candidate;
    }
    return energy;
  }

  template<int MAX_ATOMS>
  __global__ void calc_energy(const int atom_stride,
                              const int scores_per_ligand,
                              const fp_type* __restrict__  data_x,
                              const fp_type* __restrict__  data_y,
                              const fp_type* __restrict__  data_z,
                              const fp_type* __restrict__ vol,
                              const fp_type* __restrict__ solpar,
                              const fp_type* __restrict__ charge,
                              const int* num_atoms_b,
                              const int* num_rotamers_b,
                              const int* num_nonbonds_b,
                              const int* __restrict__ nonbond_a1,
                              const int* __restrict__ nonbond_a2,
                              const fp_type* __restrict__ nonbond_cA,
                              const fp_type* __restrict__ nonbond_cB,
                              const int* __restrict__ nonbond_xB,
                              const int map_index_x,
                              const int map_index_xy,
                              const int map_index_xyz,
                              const fp_type inv_spacing,
                              const fp_type smoothing,
                              const fp_type* __restrict__ grid_maps,
                              const int* __restrict__ atom_tex_indexes,
                              fp_type* __restrict__ scores) {
    const fp_type* electro_map = grid_maps + map_index_xyz * static_cast<int>(autodock_grid_type::ELEC);
    const fp_type* desolv_map  = grid_maps + map_index_xyz * static_cast<int>(autodock_grid_type::DESOLV);
    const int map_size_y       = map_index_xy / map_index_x;
    const int map_size_z       = map_index_xyz / map_index_xy;
    const int last_cell_x      = map_index_x - 2;
    const int last_cell_y      = map_size_y - 2;
    const int last_cell_z      = map_size_z - 2;

    const int ligand_id       = blockIdx.x;
    const int local_thread_id = threadIdx.x;
    assert(blockDim.x == BLOCK_SIZE && warpSize == BLOCK_SIZE &&
           "Warpsize and the number of thread per block does not coincide");

    const int num_atoms    = num_atoms_b[ligand_id];
    const int num_nonbonds = num_nonbonds_b[ligand_id + 1] - num_nonbonds_b[ligand_id];
    const int num_rotamers = num_rotamers_b[ligand_id];
    const int stride       = ligand_id * atom_stride;

    const fp_type* l_data_x =  data_x + stride * scores_per_ligand;
    const fp_type* l_data_y =  data_y + stride * scores_per_ligand;
    const fp_type* l_data_z =  data_z + stride * scores_per_ligand;
    const fp_type* l_vol       = vol + stride;
    const fp_type* l_solpar    = solpar + stride;
    const fp_type* l_charge    = charge + stride;
    // Point to the next population buffer
    const auto* l_atom_tex_indexes = atom_tex_indexes + stride;
    const int* l_nonbond_a1        = nonbond_a1 + num_nonbonds_b[ligand_id];
    const int* l_nonbond_a2        = nonbond_a2 + num_nonbonds_b[ligand_id];
    const fp_type* l_nonbond_cA    = nonbond_cA + num_nonbonds_b[ligand_id];
    const fp_type* l_nonbond_cB    = nonbond_cB + num_nonbonds_b[ligand_id];
    const int* l_nonbond_xB        = nonbond_xB + num_nonbonds_b[ligand_id];

    fp_type* scores_l = scores + ligand_id * scores_per_ligand;

    for (int scores_index = 0; scores_index < scores_per_ligand; ++scores_index) {
      // Copy original coordinates
      const fp_type* ligand_x = l_data_x + scores_index * atom_stride;
      const fp_type* ligand_y = l_data_y + scores_index * atom_stride;
      const fp_type* ligand_z = l_data_z + scores_index * atom_stride;

      // Calculate energy
      fp_type elect_total_trilinear = 0, emap_total_trilinear = 0, dmap_total_trilinear = 0;
      MUDOCK_PRAGMA_TEMPLATE_UNROLL(MAX_ATOMS, BLOCK_SIZE)
      for (int atom_index = threadIdx.x; atom_index < MAX_ATOMS; atom_index += BLOCK_SIZE) {
        if (atom_index < num_atoms) {
          fp_type coord_tex[3]{ligand_x[atom_index], ligand_y[atom_index], ligand_z[atom_index]};

          if (!isfinite(coord_tex[0]) || !isfinite(coord_tex[1]) || !isfinite(coord_tex[2])) {
            elect_total_trilinear += EINTCLAMP_CUDA;
            emap_total_trilinear += EINTCLAMP_CUDA;
          } else if (coord_tex[0] < map_min_const[0] || coord_tex[0] > map_max_const[0] ||
              coord_tex[1] < map_min_const[1] || coord_tex[1] > map_max_const[1] ||
              coord_tex[2] < map_min_const[2] || coord_tex[2] > map_max_const[2]) {
            // Is outside
            const auto diff_x          = coord_tex[0] - map_center_const[0];
            const auto diff_y          = coord_tex[1] - map_center_const[1];
            const auto diff_z          = coord_tex[2] - map_center_const[2];
            const fp_type distance_two = diff_x * diff_x + diff_y * diff_y + diff_z * diff_z;

            const fp_type epenalty = distance_two * autodock_score::ENERGYPENALTY;
            elect_total_trilinear += epenalty;
            emap_total_trilinear += epenalty;
          } else {
            // Is inside
            // Center atom coordinates on the grid center
            coord_tex[0]       = (coord_tex[0] - map_min_const[0]) * inv_spacing,
            coord_tex[1]       = (coord_tex[1] - map_min_const[1]) * inv_spacing;
            coord_tex[2]       = (coord_tex[2] - map_min_const[2]) * inv_spacing;
            const auto& charge = l_charge[atom_index];
            const int u0      = max(0, min(static_cast<int>(coord_tex[0]), last_cell_x));
            const fp_type p0u = coord_tex[0] - static_cast<fp_type>(u0);
            const fp_type p1u = fp_type{1} - p0u;

            const int v0      = max(0, min(static_cast<int>(coord_tex[1]), last_cell_y));
            const fp_type p0v = coord_tex[1] - static_cast<fp_type>(v0);
            const fp_type p1v = fp_type{1} - p0v;

            const int w0      = max(0, min(static_cast<int>(coord_tex[2]), last_cell_z));
            const fp_type p0w = coord_tex[2] - static_cast<fp_type>(w0);
            const fp_type p1w = fp_type{1} - p0w;

            const fp_type pu[2] = {p1u, p0u};
            const fp_type pv[2] = {p1v, p0v};
            const fp_type pw[2] = {p1w, p0w};

            // Compute coefficients
            const fp_type coeffs[8] = {pu[0] * pv[0] * pw[0],
                                       pu[0] * pv[0] * pw[1],
                                       pu[0] * pv[1] * pw[0],
                                       pu[0] * pv[1] * pw[1],
                                       pu[1] * pv[0] * pw[0],
                                       pu[1] * pv[0] * pw[1],
                                       pu[1] * pv[1] * pw[0],
                                       pu[1] * pv[1] * pw[1]};
            const int base_index    = FLATTENED_3D(u0, v0, w0, map_index_x, map_index_xy);
            const fp_type* atom_map = grid_maps + l_atom_tex_indexes[atom_index];

            elect_total_trilinear +=
                trilinear_interpolation_cuda(electro_map + base_index, coeffs, map_index_x, map_index_xy) *
                charge;
            dmap_total_trilinear +=
                trilinear_interpolation_cuda(desolv_map + base_index, coeffs, map_index_x, map_index_xy) *
                fabsf(charge);
            emap_total_trilinear +=
                trilinear_interpolation_cuda(atom_map + base_index, coeffs, map_index_x, map_index_xy);
          }
        }
      }

      fp_type elect_total_eintcal{0}, emap_total_eintcal{0}, dmap_total_eintcal{0};
      if (num_rotamers > 0)
        for (int nonbond_list = threadIdx.x; nonbond_list < num_nonbonds; nonbond_list += blockDim.x) {
          const int& a1    = l_nonbond_a1[nonbond_list];
          const int& a2    = l_nonbond_a2[nonbond_list];
          const auto& a1_c = l_charge[a1];
          const auto& a2_c = l_charge[a2];

          const auto diff_x          = ligand_x[a1] - ligand_x[a2];
          const auto diff_y          = ligand_y[a1] - ligand_y[a2];
          const auto diff_z          = ligand_z[a1] - ligand_z[a2];
          const fp_type distance_two = diff_x * diff_x + diff_y * diff_y + diff_z * diff_z;
          const fp_type distance_two_clamp =
              distance_two > RMIN_ELEC_SQUARE_CUDA ? distance_two : RMIN_ELEC_SQUARE_CUDA;
          const fp_type distance = sqrtf(distance_two_clamp);

          //  Calculate  Electrostatic  Energy
          const fp_type epsilon      = A + B / (fp_type{1} + rk * expf(lambda_B * distance));
          const fp_type r_dielectric = fp_type{1} / (distance * epsilon);
          const fp_type e_elec = a1_c * a2_c * autodock_score::ELECSCALE * autodock_parameters::coeff_estat * r_dielectric;
          elect_total_eintcal += e_elec;

          // Calcuate desolv
          const fp_type nb_desolv = (l_vol[a2] * (l_solpar[a1] + autodock_score::qsolpar * fabsf(a1_c)) +
                                     l_vol[a1] * (l_solpar[a2] + autodock_score::qsolpar * fabsf(a2_c)));

          const fp_type e_desolv = autodock_parameters::coeff_desolv *
                                   expf(fp_type{-0.5} / (sigma_square_cuda) *distance_two_clamp) * nb_desolv;
          dmap_total_eintcal += e_desolv;

          fp_type e_vdW_Hb{0};
          if (distance_two_clamp < autodock_internal::NBC2) {
            const int xA = autodock_internal::xA_default;
            const int xB = l_nonbond_xB[nonbond_list];

            if (xA != xB) {
              const fp_type cA = l_nonbond_cA[nonbond_list];
              const fp_type cB = l_nonbond_cB[nonbond_list];
              e_vdW_Hb = smoothed_vdw_hbond_cuda(cA, cB, xB, distance, smoothing);
            }
          }
          emap_total_eintcal += e_vdW_Hb;
        }

      fp_type total_energy = emap_total_eintcal + elect_total_eintcal + dmap_total_eintcal +
                             emap_total_trilinear + elect_total_trilinear + dmap_total_trilinear;

      MUDOCK_PRAGMA_UNROLL(MUDOCK_UNROLL_FACTOR)
      for (int offset = BLOCK_SIZE / 2; offset > 0; offset /= 2) {
        total_energy += __shfl_down_sync(0xffffffff, total_energy, offset);
      }

      if (local_thread_id == 0) {
        const fp_type tors_free_energy = num_rotamers * autodock_parameters::coeff_tors;
        scores_l[scores_index]         = total_energy + tors_free_energy;
      }
    }
  }

  template<>
  void adt_score_kernel<queue_cuda>::operator()() {
    const int dev_id = q->get_id();
    init_device(dev_id, minimum, maximum, center);

    void* args[] = {(void*) &batch_atoms,
                    (void*) &scores_per_ligand,
                    (void*) &x_data_b,
                    (void*) &y_data_b,
                    (void*) &z_data_b,
                    (void*) &vols_b,
                    (void*) &solpars_b,
                    (void*) &charges_b,
                    (void*) &num_atoms_b,
                    (void*) &num_rotamers_b,
                    (void*) &num_nonbonds_b,
                    (void*) &nonbond_a1_b,
                    (void*) &nonbond_a2_b,
                    (void*) &nonbond_cA_b,
                    (void*) &nonbond_cB_b,
                    (void*) &nonbond_xB_b,
                    (void*) &map_index_x,
                    (void*) &map_index_xy,
                    (void*) &map_index_xyz,
                    (void*) &inv_spacing,
                    (void*) &smoothing,
                    (void*) &grid_maps,
                    (void*) &map_offsets_b,
                    (void*) &scores_b};
    constexpr_switch_bucket<0, reorder_buffer<static_molecule>::get_num_atom_clusters(), 1>(
        [&](const auto atom_index) {
          const auto max_atoms = reorder_buffer<static_molecule>::atoms_clusters[atom_index];
          q->launch_kernel((void*) calc_energy<max_atoms>, args, batch_ligands, BLOCK_SIZE);
        },
        batch_atoms,
        reorder_buffer<static_molecule>::atoms_clusters.data());

  }; // namespace mudock


} // namespace mudock
