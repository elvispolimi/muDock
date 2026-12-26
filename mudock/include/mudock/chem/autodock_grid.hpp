#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <mudock/chem/autodock_grid_types.hpp>
#include <mudock/chem/grid_const.hpp>
#include <mudock/grid/mdindex.hpp>
#include <mudock/grid/point3D.hpp>
#include <mudock/grid/space_grid.hpp>
#include <mudock/type_alias.hpp>
#include <stdexcept>
#include <vector>

namespace mudock {
  struct autodock_grid: space_grid_geometry<3> {
    autodock_grid(const md_index<3> dimensions,
                  const point3D min,
                  const point3D max,
                  const fp_type resolution,
                  const fp_type inv_resolution,
                  const fp_type smoothing = autodock_internal::r_smooth)
        : space_grid_geometry<3>(dimensions, min, max, resolution, inv_resolution),
          data(index.size_x(), index.size_y(), index.size_z(), num_autodock_grids()),
          _smoothing{smoothing},
          present{} {
      if (index.size_x() < 2 || index.size_y() < 2 || index.size_z() < 2)
        throw std::invalid_argument("AutoGrid dimensions must be at least 2 in every axis");
      if (!std::isfinite(_smoothing) || _smoothing < 0)
        throw std::invalid_argument("AutoGrid smoothing must be finite and non-negative");
    }

    inline auto get_atom_map(const autodock_grid_type type) {
      return space_grid_view<fp_type>{
          *this,
          data.get_slice(md_index<4>{index.size_x(), index.size_y(), index.size_z(), static_cast<int>(type)},
                         index)};
    }
    inline auto get_atom_map(const autodock_grid_type type) const {
      return space_grid_view<const fp_type>{
          *this,
          data.get_slice(md_index<4>{index.size_x(), index.size_y(), index.size_z(), static_cast<int>(type)},
                         index)};
    }

    [[nodiscard]] inline auto get_map_flat_size() const { return get_flat_size(); }
    [[nodiscard]] inline const auto* get_maps_pointer() const { return data.data(); }
    [[nodiscard]] inline auto get_smoothing() const { return _smoothing; }
    [[nodiscard]] inline auto get_size_xyz() const { return get_flat_size(); }
    [[nodiscard]] inline bool has_map(const autodock_grid_type type) const {
      return present[static_cast<std::size_t>(type)];
    }
    inline void mark_map_present(const autodock_grid_type type) {
      present[static_cast<std::size_t>(type)] = true;
    }

    md_container<std::vector<fp_type>, 4> data;

  private:
    fp_type _smoothing;
    std::array<bool, num_autodock_grids()> present{};
  };
} // namespace mudock
