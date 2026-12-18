#pragma once

#include <mudock/compute/stages/kernels/geometric_kernel.hpp>
#include <mudock/xsimd_implementation/queue_xsimd.hpp>

namespace mudock {
  template<>
  void geom_kernel<queue_xsimd>::operator()();
} // namespace mudock
