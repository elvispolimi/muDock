#pragma once

#include <mudock/compute/stages/kernels/geometric_kernel.hpp>
#include <mudock/cpp_implementation/queue_cpp.hpp>

namespace mudock {
  template<>
  void geom_kernel<queue_cpp>::operator()();
} // namespace mudock
