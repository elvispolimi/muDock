#pragma once

#include <mudock/compute/stages/adt_score.hpp>
#include <mudock/cuda_implementation/queue_cuda.cuh>

namespace mudock {
  template<>
  void adt_score_kernel<queue_cuda>::operator()();
} // namespace mudock
