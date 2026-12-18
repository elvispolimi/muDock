#pragma once

#include <mudock/compute/stages/kernels/geometric_kernel.hpp>
#include <mudock/gh_implementation/queue_gh.hpp>

namespace mudock {
  template<>
  void geom_kernel<queue_gh>::operator()();
} // namespace mudock
