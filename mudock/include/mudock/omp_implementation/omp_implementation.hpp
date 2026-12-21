#pragma once

#if defined(MUDOCK_USE_OMP_OFFLOAD)
  #include <mudock/compute/stages/kernels/adt_score_kernel.hpp>
  #include <mudock/compute/stages/kernels/genetic_kernel.hpp>
  #include <mudock/compute/stages/kernels/geometric_kernel.hpp>
  #include <mudock/omp_implementation/queue_omp.hpp>

namespace mudock {
  template<>
  void adt_score_kernel<queue_omp>::operator()();
  template<>
  void geom_kernel<queue_omp>::operator()();
  template<>
  void genetic_kernel<queue_omp>::initialize();
  template<>
  void genetic_kernel<queue_omp>::operator()();
  template<>
  void genetic_kernel<queue_omp>::finalize();
} // namespace mudock
#endif
