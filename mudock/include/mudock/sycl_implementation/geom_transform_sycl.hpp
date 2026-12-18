#pragma once

#include <mudock/compute/stages/kernels/geometric_kernel.hpp>
#include <mudock/sycl_implementation/queue_sycl.hpp>

namespace mudock {
  template<>
  void geom_kernel<queue_sycl>::operator()();
} // namespace mudock
