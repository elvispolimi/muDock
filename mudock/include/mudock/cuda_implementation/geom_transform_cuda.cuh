#pragma once

#include <mudock/compute/stages/kernels/geometric_kernel.hpp>
#include <mudock/cuda_implementation/queue_cuda.cuh>

namespace mudock {
  template<>
  void geom_kernel<queue_cuda>::operator()();
} // namespace mudock
