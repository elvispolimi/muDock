#include <mudock/compute/stages/kernels/geometric_kernel.hpp>
#include <mudock/grid/pi.hpp>
#include <mudock/omp_implementation/queue_omp.hpp>

namespace mudock {
#pragma omp declare target
  namespace {
    void translate(fp_type* __restrict__ x,
                   fp_type* __restrict__ y,
                   fp_type* __restrict__ z,
                   const int count,
                   const fp_type dx,
                   const fp_type dy,
                   const fp_type dz) {
      for (int i = 0; i < count; ++i) {
        x[i] += dx;
        y[i] += dy;
        z[i] += dz;
      }
    }

    void rotate_fragment(fp_type* __restrict__ x,
                         fp_type* __restrict__ y,
                         fp_type* __restrict__ z,
                         const int* __restrict__ mask,
                         const int start,
                         const int stop,
                         const fp_type angle,
                         const int count) {
      const fp_type ox = x[start], oy = y[start], oz = z[start];
      const fp_type u = x[stop] - ox, v = y[stop] - oy, w = z[stop] - oz;
      const fp_type u2 = u * u, v2 = v * v, w2 = w * w;
      const fp_type length2 = u2 + v2 + w2;
      if (length2 == fp_type{0})
        return;
      const fp_type length  = std::sqrt(length2);
      const fp_type radians = angle * static_cast<fp_type>(3.14159265358979323846) / fp_type{180};
      const fp_type sine = std::sin(radians), cosine = std::cos(radians);
      const fp_type one_minus_cosine = fp_type{1} - cosine;
      const fp_type ls               = length * sine;
      const fp_type m00              = (u2 + (v2 + w2) * cosine) / length2;
      const fp_type m01              = (u * v * one_minus_cosine - w * ls) / length2;
      const fp_type m02              = (u * w * one_minus_cosine + v * ls) / length2;
      const fp_type m03 =
          ((ox * (v2 + w2) - u * (oy * v + oz * w)) * one_minus_cosine + (oy * w - oz * v) * ls) / length2;
      const fp_type m10 = (u * v * one_minus_cosine + w * ls) / length2;
      const fp_type m11 = (v2 + (u2 + w2) * cosine) / length2;
      const fp_type m12 = (v * w * one_minus_cosine - u * ls) / length2;
      const fp_type m13 =
          ((oy * (u2 + w2) - v * (ox * u + oz * w)) * one_minus_cosine + (oz * u - ox * w) * ls) / length2;
      const fp_type m20 = (u * w * one_minus_cosine - v * ls) / length2;
      const fp_type m21 = (v * w * one_minus_cosine + u * ls) / length2;
      const fp_type m22 = (w2 + (u2 + v2) * cosine) / length2;
      const fp_type m23 =
          ((oz * (u2 + v2) - w * (ox * u + oy * v)) * one_minus_cosine + (ox * v - oy * u) * ls) / length2;
      for (int i = 0; i < count; ++i) {
        if (mask[i] == 0)
          continue;
        const fp_type px = x[i], py = y[i], pz = z[i];
        x[i] = px * m00 + py * m01 + pz * m02 + m03;
        y[i] = px * m10 + py * m11 + pz * m12 + m13;
        z[i] = px * m20 + py * m21 + pz * m22 + m23;
      }
    }

    void rotate_molecule(fp_type* __restrict__ x,
                         fp_type* __restrict__ y,
                         fp_type* __restrict__ z,
                         const int count,
                         const fp_type ax,
                         const fp_type ay,
                         const fp_type az) {
      fp_type cx{0}, cy{0}, cz{0};
      for (int i = 0; i < count; ++i) {
        cx += x[i];
        cy += y[i];
        cz += z[i];
      }
      const fp_type atom_count = static_cast<fp_type>(count);
      cx /= atom_count;
      cy /= atom_count;
      cz /= atom_count;
      const fp_type degrees_to_radians = static_cast<fp_type>(3.14159265358979323846) / fp_type{180};
      const fp_type rx = ax * degrees_to_radians, ry = ay * degrees_to_radians, rz = az * degrees_to_radians;
      const fp_type sx = std::sin(rx), cxr = std::cos(rx);
      const fp_type sy = std::sin(ry), cyr = std::cos(ry);
      const fp_type sz = std::sin(rz), czr = std::cos(rz);
      const fp_type m00 = cyr * czr, m01 = sx * sy * czr - cxr * sz, m02 = cxr * sy * czr + sx * sz;
      const fp_type m10 = cyr * sz, m11 = sx * sy * sz + cxr * czr, m12 = cxr * sy * sz - sx * czr;
      const fp_type m20 = -sy, m21 = sx * cyr, m22 = cxr * cyr;
      for (int i = 0; i < count; ++i) {
        const fp_type px = x[i] - cx, py = y[i] - cy, pz = z[i] - cz;
        x[i] = px * m00 + py * m01 + pz * m02 + cx;
        y[i] = px * m10 + py * m11 + pz * m12 + cy;
        z[i] = px * m20 + py * m21 + pz * m22 + cz;
      }
    }
  } // namespace
#pragma omp end declare target

  namespace {
    void geom_transform_omp(const int device_id,
                            const int batch_ligands,
                            const int batch_atoms,
                            const int chromosomes_per_ligand,
                            const chromosome* __restrict__ chromosomes,
                            const int* __restrict__ num_atoms,
                            const int* __restrict__ num_rotamers,
                            const fp_type* __restrict__ original_x,
                            const fp_type* __restrict__ original_y,
                            const fp_type* __restrict__ original_z,
                            fp_type* __restrict__ output_x,
                            fp_type* __restrict__ output_y,
                            fp_type* __restrict__ output_z,
                            const int* __restrict__ fragments,
                            const int* __restrict__ fragment_offsets,
                            const int* __restrict__ fragment_index_offsets,
                            const int* __restrict__ fragment_starts,
                            const int* __restrict__ fragment_stops) {
      const int jobs = batch_ligands * chromosomes_per_ligand;
#pragma omp target teams distribute parallel for device(device_id) is_device_ptr(chromosomes,                \
                                                                                     num_atoms,              \
                                                                                     num_rotamers,           \
                                                                                     original_x,             \
                                                                                     original_y,             \
                                                                                     original_z,             \
                                                                                     output_x,               \
                                                                                     output_y,               \
                                                                                     output_z,               \
                                                                                     fragments,              \
                                                                                     fragment_offsets,       \
                                                                                     fragment_index_offsets, \
                                                                                     fragment_starts,        \
                                                                                     fragment_stops)
      for (int job = 0; job < jobs; ++job) {
        const int ligand           = job / chromosomes_per_ligand;
        const int chromosome_index = job - ligand * chromosomes_per_ligand;
        const int count            = num_atoms[ligand];
        const int atom_base        = ligand * batch_atoms;
        const int coordinate_base  = (ligand * chromosomes_per_ligand + chromosome_index) * batch_atoms;
        fp_type* __restrict__ x = output_x + coordinate_base;
        fp_type* __restrict__ y = output_y + coordinate_base;
        fp_type* __restrict__ z = output_z + coordinate_base;
        for (int atom = 0; atom < count; ++atom) {
          x[atom] = original_x[atom_base + atom];
          y[atom] = original_y[atom_base + atom];
          z[atom] = original_z[atom_base + atom];
        }
        const chromosome* __restrict__ genes = chromosomes + ligand * chromosomes_per_ligand + chromosome_index;
        fp_type ref_x{0}, ref_y{0}, ref_z{0};
        for (int i = 0; i < count; ++i) {
          ref_x += x[i];
          ref_y += y[i];
          ref_z += z[i];
        }
        const fp_type atom_count = static_cast<fp_type>(count);
        ref_x /= atom_count;
        ref_y /= atom_count;
        ref_z /= atom_count;
        const int fragment_offset = fragment_offsets[ligand];
        const int index_offset    = fragment_index_offsets[ligand];
        for (int rotamer = 0; rotamer < num_rotamers[ligand]; ++rotamer)
          rotate_fragment(x,
                          y,
                          z,
                          fragments + fragment_offset + rotamer * count,
                          fragment_starts[index_offset + rotamer],
                          fragment_stops[index_offset + rotamer],
                          (*genes)[6 + rotamer],
                          count);
        fp_type transformed_x{0}, transformed_y{0}, transformed_z{0};
        for (int i = 0; i < count; ++i) {
          transformed_x += x[i];
          transformed_y += y[i];
          transformed_z += z[i];
        }
        translate(x,
                  y,
                  z,
                  count,
                  ref_x - transformed_x / atom_count,
                  ref_y - transformed_y / atom_count,
                  ref_z - transformed_z / atom_count);
        rotate_molecule(x, y, z, count, (*genes)[3], (*genes)[4], (*genes)[5]);
        translate(x, y, z, count, (*genes)[0], (*genes)[1], (*genes)[2]);
      }
    }
  } // namespace

  template<>
  void geom_kernel<queue_omp>::operator()() {
    q->invoke_kernel<geom_region_name>(geom_transform_omp,
                                       q->get_id(),
                                       batch_ligands,
                                       batch_atoms,
                                       chromsomes_per_ligand,
                                       chromosomes_b,
                                       num_atoms_b,
                                       num_rotamers_b,
                                       x_coords_b,
                                       y_coords_b,
                                       z_coords_b,
                                       x_data_b,
                                       y_data_b,
                                       z_data_b,
                                       ligand_fragments_b,
                                       ligand_fragments_start_b,
                                       frag_indices_start_b,
                                       frag_start_indices_b,
                                       frag_stop_indices_b);
  }
} // namespace mudock
