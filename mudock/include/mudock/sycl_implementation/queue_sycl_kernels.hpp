#pragma once

#include <cassert>
#include <mudock/compute/ordered_submission.hpp>
#include <mudock/sycl_implementation/queue_sycl.hpp>
#include <mudock/sycl_implementation/sycl_kernel_lock.hpp>
#include <sycl/sycl.hpp>
#include <tuple>
#include <type_traits>
#include <utility>

namespace mudock {
  // SYCL needs the kernel type F at the call site, so this template stays in
  // the header even though queue operations and CUDA/HIP launches are out of line.
  template<class F, class... Args>
  inline void queue_sycl::invoke_kernel(index3D gridDim, index3D blockDim, Args&&... args) {
    static_assert(std::is_invocable_r_v<void, F, sycl::nd_item<3>, std::decay_t<Args>...>,
                  "Kernel::operator() must be callable as: void operator()(sycl::nd_item<3>, Args...)");

    assert(gridDim.size_x() > 0 && blockDim.size_x() > 0);
    assert(gridDim.size_y() > 0 && blockDim.size_y() > 0);
    assert(gridDim.size_z() > 0 && blockDim.size_z() > 0);

    const sycl::range<3> local{1, 1, static_cast<size_t>(blockDim.size_x())};
    const sycl::range<3> groups{1, 1, static_cast<size_t>(gridDim.size_x())};
    const sycl::nd_range<3> nd{groups * local, local};
    auto& queue = *static_cast<sycl::queue*>(native_queue_handle());

    launch_ordered_kernel<sycl_kernel_order_backend>(this->id, queue, [&](sycl::handler& handler) {
      F kernel{};
      const auto args_copy = std::tuple<std::decay_t<Args>...>{std::forward<Args>(args)...};
      handler.parallel_for<F>(nd, [=](sycl::nd_item<3> it) {
        std::apply([&](auto... a) { kernel(it, a...); }, args_copy);
      });
    });
  }

  template<class F, class... Args>
  inline void queue_sycl::invoke_kernel(const int gridDim, const int blockDim, Args&&... args) {
    invoke_kernel<F>(index3D{gridDim, 1, 1}, index3D{blockDim, 1, 1}, std::forward<Args>(args)...);
  }

} // namespace mudock
