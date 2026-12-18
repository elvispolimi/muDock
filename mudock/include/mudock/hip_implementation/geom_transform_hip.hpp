#pragma once

#include <mudock/compute/stages/kernels/geometric_kernel.hpp>
#include <mudock/hip_implementation/queue_hip.hpp>

namespace mudock {
  template<>
  void geom_kernel<queue_hip>::operator()();
} // namespace mudock
