#pragma once

#include <array>
#include <cmath>
#include <mudock/grid/mdindex.hpp>
#include <mudock/grid/mdspan.hpp>
#include <mudock/grid/point3D.hpp>
#include <mudock/type_alias.hpp>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace mudock {

  template<std::size_t n>
  class space_grid_geometry {
  public:
    md_index<n> index;
    fp_type _resolution;
    fp_type _inv_resolution;
    point<fp_type, n> _min, _max, _center;

    space_grid_geometry(const md_index<n> dimensions,
                        const point<fp_type, n> min,
                        const point<fp_type, n> max,
                        const fp_type resolution,
                        const fp_type inv_resolution)
        : index(dimensions),
          _resolution(resolution),
          _inv_resolution(inv_resolution),
          _min(min),
          _max(max),
          _center((max - min) * fp_type{0.5} + min) {
      if (!std::isfinite(_resolution) || !std::isfinite(_inv_resolution) || _resolution <= 0 ||
          _inv_resolution <= 0 ||
          std::abs(_resolution * _inv_resolution - fp_type{1}) > static_cast<fp_type>(0.00001) ||
          !valid_extents(std::make_index_sequence<n>{}))
        throw std::invalid_argument("Space grid spacing must be equal on all axes");
    }
    space_grid_geometry(const md_index<n> dimensions,
                        const point<fp_type, n> min,
                        const point<fp_type, n> max,
                        const point<fp_type, n> center,
                        const fp_type resolution,
                        const fp_type inv_resolution)
        : space_grid_geometry(dimensions, min, max, resolution, inv_resolution) {
      _center = center;
    }

    [[nodiscard]] auto get_center() const { return _center; }
    [[nodiscard]] auto* get_min_p() const { return _min.data(); }
    [[nodiscard]] auto* get_max_p() const { return _max.data(); }
    [[nodiscard]] auto* get_center_p() const { return _center.data(); }
    [[nodiscard]] auto get_min() const { return _min; }
    [[nodiscard]] auto get_max() const { return _max; }
    [[nodiscard]] auto get_resolution() const { return _resolution; }
    [[nodiscard]] auto get_inv_resolution() const { return _inv_resolution; }
    [[nodiscard]] auto get_size_x() const { return index.size_x(); }
    [[nodiscard]] auto get_size_xy() const
      requires(n > 2)
    {
      return index.size_xy();
    }
    [[nodiscard]] auto get_flat_size() const { return index.flat_size(); }

  private:
    template<std::size_t... I>
    [[nodiscard]] bool valid_extents(std::index_sequence<I...>) const {
      constexpr fp_type tolerance = static_cast<fp_type>(0.0011);
      return (((index.template size<I>() > 0) &&
               std::abs((_max.template component<I>() - _min.template component<I>()) -
                        _resolution * static_cast<fp_type>(index.template size<I>() - 1)) <= tolerance) &&
              ...);
    }
  };

  // This class models an n-dimensional grid that can be accessed by coordinates or integer indexes.
  template<typename C, typename T, std::size_t n>
  class space_grid_t: public space_grid_geometry<n> {
    C md_data;

    // utility function that compute the flat index of the given point
    [[nodiscard]] std::size_t get_index(const point<fp_type, n>& p) const {
      const auto relative = p - this->_min;
      const auto indexes  = [&]<std::size_t... I>(std::index_sequence<I...>) {
        return std::array<std::size_t, n>{static_cast<std::size_t>(
            std::floor(relative.template component<I>() * this->_inv_resolution))...};
      }(std::make_index_sequence<n>{});
      return std::apply([&](const auto... index) { return md_data.to1D(index...); }, indexes);
    }

  public:
    space_grid_t(const point<fp_type, n> min,
                 const point<fp_type, n> max,
                 const point<fp_type, n> center,
                 const fp_type resolution,
                 const fp_type inv_resolution,
                 const C data)
        : space_grid_geometry<n>(static_cast<const md_index<n>&>(data),
                                 min,
                                 max,
                                 center,
                                 resolution,
                                 inv_resolution),
          md_data(data) {}
    space_grid_t(const space_grid_geometry<n>& geometry, const C data)
        : space_grid_geometry<n>(geometry), md_data(data) {}
    template<class... Y>
    space_grid_t(const point<fp_type, n> min,
                 const point<fp_type, n> max,
                 const point<fp_type, n> center,
                 const fp_type resolution,
                 const fp_type inv_resolution,
                 Y&&... sizes)
        // requires(std::is_same<C, md_container<T, n>>::value && sizeof...(sizes) == n)
        : space_grid_geometry<n>(md_index<n>{sizes...}, min, max, center, resolution, inv_resolution),
          md_data(sizes...) {}

    // function to check if the point fall inside the space grid
    [[nodiscard]] inline bool is_outside(point<fp_type, n> p) {
      // return (p.x < _min.x) || (p.x > _max.x) || (p.y < _min.y) || (p.y > _max.y) || (p.z < _min.z) ||
      //        (p.z > _max.z);
      return (p < this->_min) || (p > this->_max);
    }

    template<std::size_t index>
    [[nodiscard]] std::size_t size() const {
      return md_data.template size<index>();
    }

    // function to convert the index to the coordinate of the point
    template<typename... I>
    [[nodiscard]] inline auto to_coord(I... sizes) const
      requires(sizeof...(sizes) == n)
    {
      return (point<fp_type, n>{static_cast<fp_type>(sizes)...} * this->_resolution) + this->_min;
    }

    [[nodiscard]] T x() const { return md_data.size_x(); }
    [[nodiscard]] T y() const
      requires(n > 1)
    {
      return md_data.size_y();
    }
    [[nodiscard]] T z() const
      requires(n > 2)
    {
      return md_data.size_z();
    }

    // function to access data of the space grid w/out checking if the point is actually inside
    [[nodiscard]] inline fp_type& get(point<fp_type, n> p) { return md_data.data()[get_index(p)]; }
    [[nodiscard]] inline const fp_type& get(point<fp_type, n> p) const {
      return md_data.data()[get_index(p)];
    }

    // forward functions to access data using indexes instead of coordinates
    template<class... Y>
    [[nodiscard]] inline fp_type& get(Y&&... indexes) {
      return md_data.get(indexes...);
    }
    template<class... Y>
    [[nodiscard]] inline const fp_type& get(Y&&... indexes) const {
      return md_data.get(indexes...);
    }

    [[nodiscard]] inline const md_index<n>& get_space_index() const { return md_data; }
    [[nodiscard]] inline auto data() { return md_data.data(); }
    [[nodiscard]] inline auto data() const { return md_data.data(); }
  };

  template<typename T>
  using space_grid_view = space_grid_t<md_span<T, 3>, T, 3>;
  // using space_grid_view_const = space_grid_t<md_span<const fp_type, 3>, const fp_type, 3>;
  using space_grid = space_grid_t<md_container<std::vector<fp_type>, 3>, std::vector<fp_type>, 3>;

} // namespace mudock
