#pragma once

#include <mudock/compute/stages/adt_score.hpp>
#include <mudock/sycl_implementation/queue_sycl.hpp>

namespace mudock {
  template<>
  void adt_score_kernel<queue_sycl>::operator()();
} // namespace mudock
