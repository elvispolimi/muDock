#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>
#include <mudock/chem/mehler_solmajer.hpp>
#include <mudock/gh_implementation/adt_score_gh.hpp>
#include <mudock/gh_implementation/queue_gh.hpp>
#include <cmath>

namespace mudock {
  namespace {
    template<typename VM, typename V, typename VI, typename T>
    V trilinear_interpolation_vectorized(const T* __restrict__ map,
                                         const VI& base_index,
                                         const VM inside,
                                         const V& p1u,
                                         const V& p1v,
                                         const V& p1w,
                                         const V& p0u,
                                         const V& p0v,
                                         const V& p0w,
                                         const VI& map_index_plus_one_vec,
                                         const VI& map_index_x_vec,
                                         const VI& map_index_x_plus_one_vec,
                                         const VI& map_index_xy_vec,
                                         const VI& map_index_xy_plus_one_vec,
                                         const VI& map_index_x_xy_vec,
                                         const VI& map_index_x_xy_plus_one_vec) {
    const HWY_FULL(T) d;

    // Precompute flattened indices
    auto value = Zero(d);

    const auto p1v_p1w = Mul(p1v, p1w);
    const auto p1v_p0w = Mul(p1v, p0w);
    const auto p0v_p1w = Mul(p0v, p1w);
    const auto p0v_p0w = Mul(p0v, p0w);

    // Gather and accumulate the values based on offsets
    value = MulAdd(Mul(p1u, p1v_p1w), MaskedGatherIndex(inside, d, map, base_index), value);
    value = MulAdd(Mul(p0u, p1v_p1w),
                   MaskedGatherIndex(inside, d, map, Add(base_index, map_index_plus_one_vec)),
                   value);
    value = MulAdd(Mul(p1u, p1v_p0w),
                   MaskedGatherIndex(inside, d, map, Add(base_index, map_index_xy_vec)),
                   value);
    value = MulAdd(Mul(p0u, p1v_p0w),
                   MaskedGatherIndex(inside, d, map, Add(base_index, map_index_xy_plus_one_vec)),
                   value);
    value =
        MulAdd(Mul(p1u, p0v_p1w), MaskedGatherIndex(inside, d, map, Add(base_index, map_index_x_vec)), value);
    value = MulAdd(Mul(p0u, p0v_p1w),
                   MaskedGatherIndex(inside, d, map, Add(base_index, map_index_x_plus_one_vec)),
                   value);
    value = MulAdd(Mul(p1u, p0v_p0w),
                   MaskedGatherIndex(inside, d, map, Add(base_index, map_index_x_xy_vec)),
                   value);
    value = MulAdd(Mul(p0u, p0v_p0w),
                   MaskedGatherIndex(inside, d, map, Add(base_index, map_index_x_xy_plus_one_vec)),
                   value);

    return value;
    }

    void calc_energy(const int batch_atoms,
                     const int batch_ligands,
                     const int scores_per_ligand,
                     const fp_type* __restrict__ x_data_b,
                     const fp_type* __restrict__ y_data_b,
                     const fp_type* __restrict__ z_data_b,
                     const fp_type* __restrict__ vols_b,
                     const fp_type* __restrict__ solpars_b,
                     const fp_type* __restrict__ charges_b,
                     const int* __restrict__ num_atoms_b,
                     const int* __restrict__ num_rotamers_b,
                     const int* __restrict__ num_nonbonds_b,
                     const int* __restrict__ nonbond_a1_b,
                     const int* __restrict__ nonbond_a2_b,
                     const fp_type* __restrict__ nonbond_cA_b,
                     const fp_type* __restrict__ nonbond_cB_b,
                     const int* __restrict__ nonbond_xB_b,
                     const fp_type* __restrict__ grid_maps,
                     const fp_type* __restrict__ minimum,
                     const fp_type* __restrict__ maximum,
                     const fp_type* __restrict__ center,
                     const int* __restrict__ map_offsets_b,
                     const int map_index_x,
                     const int map_index_xy,
                     const int map_index_xyz,
                     const fp_type inv_spacing,
                     const fp_type smoothing,
                     fp_type* __restrict__ scores_b) {
    for (int ligand_index{0}; ligand_index < batch_ligands; ++ligand_index) {
      const int atom_stride  = ligand_index * batch_atoms;
      const int num_atoms    = num_atoms_b[ligand_index];
      const int num_nonbonds = num_nonbonds_b[ligand_index + 1] - num_nonbonds_b[ligand_index];
      const int num_rotamers = num_rotamers_b[ligand_index];

      const fp_type* __restrict__  data_x = x_data_b + ligand_index * atom_stride * scores_per_ligand;
      const fp_type* __restrict__  data_y = y_data_b + ligand_index * atom_stride * scores_per_ligand;
      const fp_type* __restrict__  data_z = z_data_b + ligand_index * atom_stride * scores_per_ligand;
      const fp_type* __restrict__ vol_l     = vols_b + ligand_index * atom_stride;
      const fp_type* __restrict__ solpar_l  = solpars_b + ligand_index * atom_stride;
      const fp_type* __restrict__ charge_l  = charges_b + ligand_index * atom_stride;
      const int* __restrict__ map_offsets_l = map_offsets_b + ligand_index * atom_stride;
      const int* __restrict__ nonbond_a1_l  = nonbond_a1_b + num_nonbonds_b[ligand_index];
      const int* __restrict__ nonbond_a2_l  = nonbond_a2_b + num_nonbonds_b[ligand_index];
      const fp_type* nonbond_cA_l           = nonbond_cA_b + num_nonbonds_b[ligand_index];
      const fp_type* nonbond_cB_l           = nonbond_cB_b + num_nonbonds_b[ligand_index];
      const int* nonbond_xB_l               = nonbond_xB_b + num_nonbonds_b[ligand_index];

      fp_type* __restrict__ scores_l = scores_b + ligand_index * scores_per_ligand;
      for (int scores_index = 0; scores_index < scores_per_ligand; ++scores_index) {
        const fp_type* __restrict__  data_x_l =  data_x + scores_index * batch_atoms;
        const fp_type* __restrict__  data_y_l =  data_y + scores_index * batch_atoms;
        const fp_type* __restrict__  data_z_l =  data_z + scores_index * batch_atoms;

        const HWY_FULL(fp_type) d;
        const HWY_FULL(int) di;
        const auto num_atom_loops     = static_cast<size_t>((num_atoms + Lanes(d) - 1) / Lanes(d));
        const auto num_non_bond_loops = static_cast<size_t>((num_nonbonds + Lanes(di) - 1) / Lanes(di));
        const fp_type* electro_map = grid_maps + map_index_xyz * static_cast<int>(autodock_grid_type::ELEC);
        const fp_type* desolv_map  = grid_maps + map_index_xyz * static_cast<int>(autodock_grid_type::DESOLV);

        static_assert(Lanes(d) == Lanes(di));

        fp_type elect_total_trilinear = 0;
        fp_type emap_total_trilinear  = 0;
        fp_type dmap_total_trilinear  = 0;

        // Set up constants for SIMD operations
        const auto min_x = Set(d, minimum[0]);
        const auto max_x = Set(d, maximum[0]);
        const auto min_y = Set(d, minimum[1]);
        const auto max_y = Set(d, maximum[1]);
        const auto min_z = Set(d, minimum[2]);
        const auto max_z = Set(d, maximum[2]);

        const auto center_x = Set(d, center[0]);
        const auto center_y = Set(d, center[1]);
        const auto center_z = Set(d, center[2]);

        const auto inv_spacing_vec             = Set(d, inv_spacing);
        const auto one                         = Set(d, fp_type{1.0});
        const auto penalty_vec                 = Set(d, autodock_score::ENERGYPENALTY);
        const auto default_offset              = Set(di, 0);
        const auto map_index_plus_one_vec      = Set(di, 1);
        const auto map_index_x_vec             = Set(di, map_index_x);
        const auto map_index_x_plus_one_vec    = Set(di, map_index_x + 1);
        const auto map_index_xy_vec            = Set(di, map_index_xy);
        const auto map_index_xy_plus_one_vec   = Set(di, map_index_xy + 1);
        const auto map_index_x_xy_vec          = Set(di, map_index_x + map_index_xy);
        const auto map_index_x_xy_plus_one_vec = Set(di, map_index_x + map_index_xy + 1);

        for (size_t index = 0; index < num_atom_loops * Lanes(di); index += Lanes(di)) {
          const auto remaining = std::min<size_t>(Lanes(d), static_cast<size_t>(num_atoms) - index);
          // Load the x, y, z coordinates in a SIMD fashion
          auto x                 = LoadN(d,  data_x_l + index, remaining);
          auto y                 = LoadN(d,  data_y_l + index, remaining);
          auto z                 = LoadN(d,  data_z_l + index, remaining);
          const auto valid_coord = FirstN(d, remaining);
          const auto atom_charge = LoadN(d, charge_l + index, remaining);

          // Bounds check for each atom in vectorized form
        const auto outside_x = Or(Le(x, min_x), Ge(x, max_x));
        const auto outside_y = Or(Le(y, min_y), Ge(y, max_y));
        const auto outside_z = Or(Le(z, min_z), Ge(z, max_z));
          const auto outside   = And(Or(outside_x, Or(outside_y, outside_z)), valid_coord);

          // For atoms outside the boundaries
          if (FindFirstTrue(d, outside) != -1) {
            const auto dx      = Sub(x, center_x);
            const auto dy      = Sub(y, center_y);
            const auto dz      = Sub(z, center_z);
            const auto dist    = MulAdd(dx, dx, MulAdd(dy, dy, Mul(dz, dz)));
            const auto penalty = Mul(dist, penalty_vec);
            elect_total_trilinear += ReduceSum(d, IfThenElseZero(outside, penalty));
            emap_total_trilinear += ReduceSum(d, IfThenElseZero(outside, penalty));
          }

          // For atoms inside
          const auto inside = And(Not(outside), valid_coord);

          if (FindFirstTrue(d, inside) != -1) {
            // Calculate trilinear interpolation coordinates for in-bounds atoms
            x = Mul(Sub(x, min_x), inv_spacing_vec);
            y = Mul(Sub(y, min_y), inv_spacing_vec);
            z = Mul(Sub(z, min_z), inv_spacing_vec);

            // Map loading
            const auto atom_map_offsets = LoadN(di, map_offsets_l + index, remaining);

            // Decompose coordinates and weights
            const auto u0 = ConvertTo(di, x);
            const auto v0 = ConvertTo(di, y);
            const auto w0 = ConvertTo(di, z);

            const auto p0u = Sub(x, ConvertTo(d, u0));
            const auto p0v = Sub(y, ConvertTo(d, v0));
            const auto p0w = Sub(z, ConvertTo(d, w0));

            const auto p1u = Sub(one, p0u);
            const auto p1v = Sub(one, p0v);
            const auto p1w = Sub(one, p0w);

            // Precompute flattened indices
            const auto base_default_index =
                Add(Add(Add(Mul(v0, map_index_x_vec), Mul(w0, map_index_xy_vec)), u0), default_offset);
            elect_total_trilinear += ReduceSum(
                d,
                IfThenElseZero(inside,
                               Mul(trilinear_interpolation_vectorized<decltype(inside),
                                                                      decltype(p1u),
                                                                      decltype(base_default_index),
                                                                      fp_type>(electro_map,
                                                                               base_default_index,
                                                                               inside,
                                                                               p1u,
                                                                               p1v,
                                                                               p1w,
                                                                               p0u,
                                                                               p0v,
                                                                               p0w,
                                                                               map_index_plus_one_vec,
                                                                               map_index_x_vec,
                                                                               map_index_x_plus_one_vec,
                                                                               map_index_xy_vec,
                                                                               map_index_xy_plus_one_vec,
                                                                               map_index_x_xy_vec,
                                                                               map_index_x_xy_plus_one_vec),
                                   atom_charge)));
            dmap_total_trilinear += ReduceSum(
                d,
                IfThenElseZero(inside,
                               Mul(trilinear_interpolation_vectorized<decltype(inside),
                                                                      decltype(p1u),
                                                                      decltype(base_default_index),
                                                                      fp_type>(desolv_map,
                                                                               base_default_index,
                                                                               inside,
                                                                               p1u,
                                                                               p1v,
                                                                               p1w,
                                                                               p0u,
                                                                               p0v,
                                                                               p0w,
                                                                               map_index_plus_one_vec,
                                                                               map_index_x_vec,
                                                                               map_index_x_plus_one_vec,
                                                                               map_index_xy_vec,
                                                                               map_index_xy_plus_one_vec,
                                                                               map_index_x_xy_vec,
                                                                               map_index_x_xy_plus_one_vec),
                                   Abs(atom_charge))));
            const auto base_atom_index =
                Add(Add(Add(Mul(v0, map_index_x_vec), Mul(w0, map_index_xy_vec)), u0), atom_map_offsets);
            emap_total_trilinear += ReduceSum(
                d,
                IfThenElseZero(inside,
                               trilinear_interpolation_vectorized<decltype(inside),
                                                                  decltype(p1u),
                                                                  decltype(base_atom_index),
                                                                  fp_type>(grid_maps,
                                                                           base_atom_index,
                                                                           inside,
                                                                           p1u,
                                                                           p1v,
                                                                           p1w,
                                                                           p0u,
                                                                           p0v,
                                                                           p0w,
                                                                           map_index_plus_one_vec,
                                                                           map_index_x_vec,
                                                                           map_index_x_plus_one_vec,
                                                                           map_index_xy_vec,
                                                                           map_index_xy_plus_one_vec,
                                                                           map_index_x_xy_vec,
                                                                           map_index_x_xy_plus_one_vec)));
          }
        }

        fp_type elect_total_eintcal{0}, emap_total_eintcal{0}, dmap_total_eintcal{0};
        if (num_rotamers > 0) {
          // TODO check how they are managed in memory these constants
          const auto ms_A_vec        = Set(d, mehler_solmajer::A);
          const auto ms_B_vec        = Set(d, mehler_solmajer::B);
          const auto ms_rk_vec       = Set(d, mehler_solmajer::rk);
          const auto ms_lambda_B_vec = Set(d, mehler_solmajer::lambda_B);
          // const auto ms_min_epsilon_vec = Set(d, std::numeric_limits<fp_type>::epsilon());
          const auto one_vec         = Set(d, fp_type{1});
          const auto elec_scale      = Set(d, autodock_score::ELECSCALE);
          const auto coeff_estat_vec = Set(d, autodock_parameters::coeff_estat);
          const auto nbc2_vec        = Set(d, autodock_internal::NBC2);
          // const auto one_fp_vec         = Set(d, 1);
          const auto half_fp_vec = Set(d, -0.5);

          const auto xA_vec                      = Set(di, 12);
          const auto eintclamp_vec               = Set(d, autodock_internal::EINTCLAMP);
          const auto rmin_elec_square_vec        = Set(d, autodock_score::RMIN_ELEC_SQUARE);
          const auto qsolpar_vec                 = Set(d, fp_type{0.01097F});
          const auto coeff_desolv_vec            = Set(d, autodock_parameters::coeff_desolv);
          const auto reciprocal_sigma_square_vec = ApproximateReciprocal(Set(d, autodock_score::sigma_square));

          for (size_t i = 0; i < num_non_bond_loops * Lanes(d); i += Lanes(d)) {
            const auto remaining     = std::min<size_t>(Lanes(d), static_cast<size_t>(num_nonbonds) - i);
            const auto valid_nonbond = FirstN(d, remaining);

            const auto a1 = LoadN(di, nonbond_a1_l + i, remaining);
            const auto a2 = LoadN(di, nonbond_a2_l + i, remaining);

            // Load vectorized data for each coordinate difference between a1 and a2
            const auto diff_x =
                Sub(GatherIndexN(d,  data_x_l, a1, remaining), GatherIndexN(d,  data_x_l, a2, remaining));
            const auto diff_y =
                Sub(GatherIndexN(d,  data_y_l, a1, remaining), GatherIndexN(d,  data_y_l, a2, remaining));
            const auto diff_z =
                Sub(GatherIndexN(d,  data_z_l, a1, remaining), GatherIndexN(d,  data_z_l, a2, remaining));

            // Calculate squared distances
            const auto distance_two = Add(Mul(diff_x, diff_x), Add(Mul(diff_y, diff_y), Mul(diff_z, diff_z)));
            // Clamp `distance_two` between `autodock_score::RMIN_ELEC_SQUARE` and `distance_two` itself
            const auto clamped_distance_two = Max(rmin_elec_square_vec, distance_two);
            // Compute the square root of the clamped distance
            const auto distance = Mul(clamped_distance_two, ApproximateReciprocalSqrt(clamped_distance_two));

            //  Calculate  Electrostatic  Energy
            // TODO missing epsilon check
            // Calculate the r_dielectric term
            const auto epsilon =
                Add(Mul(ms_B_vec,
                        ApproximateReciprocal(
                            Add(one_vec, Mul(ms_rk_vec, Exp(d, Mul(ms_lambda_B_vec, distance)))))),
                    ms_A_vec);
            // const auto ms_vec       = IfThenElse(Lt(epsilon, ms_min_epsilon_vec), one_fp_vec, epsilon);
            const auto r_dielectric = Mul(one_vec, ApproximateReciprocal(Mul(distance, epsilon)));

            // Calculate the electrostatic energy (e_elec)
            const auto charge_a1 = GatherIndexN(d, charge_l, a1, remaining);
            const auto charge_a2 = GatherIndexN(d, charge_l, a2, remaining);

            const auto e_elec =
                Mul(Mul(charge_a1, charge_a2), Mul(elec_scale, Mul(coeff_estat_vec, r_dielectric)));

            // Accumulate the electrostatic energy
            elect_total_eintcal += ReduceSum(d, IfThenElseZero(valid_nonbond, e_elec));

            // Calcuate desolv
            const auto ligand_vol_a1_v    = GatherIndexN(d, vol_l, a1, remaining);
            const auto ligand_vol_a2_v    = GatherIndexN(d, vol_l, a2, remaining);
            const auto ligand_solpar_a1_v = GatherIndexN(d, solpar_l, a1, remaining);
            const auto ligand_solpar_a2_v = GatherIndexN(d, solpar_l, a2, remaining);

            const auto nb_desolv =
                MulAdd(ligand_vol_a2_v,
                       Add(ligand_solpar_a1_v, Mul(qsolpar_vec, Abs(charge_a1))),
                       Mul(ligand_vol_a1_v, Add(ligand_solpar_a2_v, Mul(qsolpar_vec, Abs(charge_a2)))));

            const auto e_desolv =
                Mul(coeff_desolv_vec,
                    Mul(Exp(d, Mul(Mul(half_fp_vec, reciprocal_sigma_square_vec), clamped_distance_two)),
                        nb_desolv));
            dmap_total_eintcal += ReduceSum(d, IfThenElseZero(valid_nonbond, e_desolv));

            const auto low_distance = And(Lt(clamped_distance_two, nbc2_vec), valid_nonbond);
            auto e_vdW_Hb           = Zero(d);
            if (FindFirstTrue(d, low_distance) != -1) {
              const auto xB_vec = LoadN(di, nonbond_xB_l + i, remaining);

              const auto xab_cond = Ne(xA_vec, xB_vec);

              if (FindFirstTrue(di, xab_cond) != -1) {
                const auto cA = LoadN(d, nonbond_cA_l + i, remaining);
                const auto cB = LoadN(d, nonbond_cB_l + i, remaining);
                // AutoDock4 takes the minimum potential in this sampled
                // distance window, which smooths abrupt changes from tiny
                // coordinate shifts. Keep the 1/A_DIV sampling used by AD4.
                const auto half_smoothing = Set(d, smoothing / fp_type{2});
                const auto first = ConvertTo(di,
                                             Mul(Max(Zero(d), Sub(distance, half_smoothing)),
                                                 Set(d, static_cast<fp_type>(autodock_internal::A_DIV))));
                const auto last = Min(Set(di, autodock_internal::NEINT - 1),
                                      ConvertTo(di,
                                                Mul(Add(distance, half_smoothing),
                                                    Set(d, static_cast<fp_type>(autodock_internal::A_DIV)))));
                auto sampled_energy = eintclamp_vec;
                for (int sample_offset = 0;
                     sample_offset <= static_cast<int>(std::ceil(smoothing * autodock_internal::A_DIV));
                     ++sample_offset) {
                  const auto sample_index = Add(first, Set(di, sample_offset));
                  const auto valid_sample = And(Gt(sample_index, Set(di, 0)), Le(sample_index, last));
                  const auto sample_mask = And(low_distance, RebindMask(d, valid_sample));
                  const auto sample_distance = Mul(ConvertTo(d, sample_index),
                                                   Set(d, fp_type{1} / autodock_internal::A_DIV));
                  const auto log_sample_distance = Log(d, sample_distance);
                  const auto rA = Exp(d, Mul(ConvertTo(d, xA_vec), log_sample_distance));
                  const auto rB = Exp(d, Mul(ConvertTo(d, xB_vec), log_sample_distance));
                  const auto candidate = Min(eintclamp_vec,
                                             MulSub(cA,
                                                    ApproximateReciprocal(rA),
                                                    Mul(cB, ApproximateReciprocal(rB))));
                  sampled_energy = IfThenElse(sample_mask, Min(sampled_energy, candidate), sampled_energy);
                }
                e_vdW_Hb = IfThenElseZero(RebindMask(d, xab_cond), sampled_energy);
              }
            }
            emap_total_eintcal += ReduceSum(d, IfThenElseZero(low_distance, e_vdW_Hb));
          }
        }
        const fp_type tors_free_energy =
            static_cast<fp_type>(num_rotamers) * autodock_parameters::coeff_tors;

        const fp_type total_trilinear = emap_total_trilinear + elect_total_trilinear + dmap_total_trilinear;
        const fp_type total_eintcal   = emap_total_eintcal + elect_total_eintcal + dmap_total_eintcal;
        scores_l[scores_index]        = total_trilinear + total_eintcal + tors_free_energy;
      }
    }
    }
  } // namespace

  template<>
  void adt_score_kernel<queue_gh>::operator()() {
    q->invoke_kernel<adt_region_name>(calc_energy,
                                      batch_atoms,
                                      batch_ligands,
                                      scores_per_ligand,
                                      x_data_b,
                                      y_data_b,
                                      z_data_b,
                                      vols_b,
                                      solpars_b,
                                      charges_b,
                                      num_atoms_b,
                                      num_rotamers_b,
                                      num_nonbonds_b,
                                      nonbond_a1_b,
                                      nonbond_a2_b,
                                      nonbond_cA_b,
                                      nonbond_cB_b,
                                      nonbond_xB_b,
                                      grid_maps,
                                      minimum,
                                      maximum,
                                      center,
                                      map_offsets_b,
                                      map_index_x,
                                      map_index_xy,
                                      map_index_xyz,
                                      inv_spacing,
                                      smoothing,
                                      scores_b);
  }
} // namespace mudock
