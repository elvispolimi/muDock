#pragma once

#include <mudock/type_alias.hpp>

namespace mudock {
  struct adt_score_inputs {
    const fp_type* atom_volumes;
    const fp_type* atom_solvation_parameters;
    const fp_type* atom_charges;
    const int* atom_map_offsets;
    const int* nonbond_offsets;
    const int* nonbond_atom1;
    const int* nonbond_atom2;
    const fp_type* nonbond_coeff_a;
    const fp_type* nonbond_coeff_b;
    const int* nonbond_exponent_b;
    const fp_type* protein_maps;
    const fp_type* protein_minimum;
    const fp_type* protein_maximum;
    const fp_type* protein_center;
    int map_size_x;
    int map_size_xy;
    int map_size_xyz;
  };
} // namespace mudock
