#pragma once

#include <hiprand/hiprand.h>
#include <hiprand/hiprand_kernel.h>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/hip_implementation/queue_hip.hpp>
#include <mudock/soa_template/soa_blocks.hpp>
#include <mudock/soa_template/soa_layout.hpp>

namespace mudock {
  GENERATE_SOA_LAYOUT(HipRandomStates, SOA_COLUMN(hiprandState, states))

  GENERATE_SOA_BLOCKS(HipRandomData, SOA_BLOCK(random, HipRandomStates))

  struct hip_random_object {
    hip_random_object(std::shared_ptr<queue_hip> q_): q(q_), state(q) {};
    hip_random_object(const hip_random_object &)            = delete;
    hip_random_object(hip_random_object &&)                 = delete;
    hip_random_object &operator=(const hip_random_object &) = delete;
    hip_random_object &operator=(hip_random_object &&)      = delete;

    void alloc(const std::size_t num_elements, const std::size_t seed);
    void alloc(const std::size_t num_elements);

    [[nodiscard]] inline auto dev_pointer() { return state.view().random().states().data(); }

  private:
    std::shared_ptr<queue_hip> q;
    using state_layout = HipRandomData<>;
    soa_device_buffer<state_layout, queue_hip> state;
    std::size_t size = 0;
  };

} // namespace mudock
