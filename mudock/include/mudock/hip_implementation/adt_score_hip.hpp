#pragma once

#include <mudock/compute/stages/adt_score.hpp>
#include <mudock/hip_implementation/queue_hip.hpp>

namespace mudock {
  template<>
  void adt_score_kernel<queue_hip>::operator()();
} // namespace mudock
