#pragma once

#include <cuda_runtime.h>
#include <curand_kernel.h>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/cuda_implementation/queue_cuda.cuh>
#include <mudock/soa_template/soa_blocks.hpp>
#include <mudock/soa_template/soa_layout.hpp>

namespace mudock {
  GENERATE_SOA_LAYOUT(CudaRandomStates, SOA_COLUMN(curandState, states))

  GENERATE_SOA_BLOCKS(CudaRandomData, SOA_BLOCK(random, CudaRandomStates))

  struct cuda_random_object {
    cuda_random_object(std::shared_ptr<queue_cuda> q_): q(q_), state(q) {};
    cuda_random_object(const cuda_random_object &)            = delete;
    cuda_random_object(cuda_random_object &&)                 = delete;
    cuda_random_object &operator=(const cuda_random_object &) = delete;
    cuda_random_object &operator=(cuda_random_object &&)      = delete;

    void alloc(const std::size_t num_elements, const std::size_t seed);
    void alloc(const std::size_t num_elements);

    [[nodiscard]] inline auto dev_pointer() { return state.view().random().states().data(); }

  private:
    std::shared_ptr<queue_cuda> q;
    using state_layout = CudaRandomData<>;
    soa_device_buffer<state_layout, queue_cuda> state;
    std::size_t size = 0;
  };

} // namespace mudock
