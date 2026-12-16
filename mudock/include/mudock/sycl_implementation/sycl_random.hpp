#pragma once

#include <array>
#include <cstdint>
#include <limits>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/sycl_implementation/queue_sycl.hpp>
#include <mudock/soa_template/soa_blocks.hpp>
#include <mudock/soa_template/soa_layout.hpp>
#include <mudock/type_alias.hpp>

namespace mudock {
  // XORWOW state
  // Should be the default one from curand state in CUDA
  // Taken from Wikipedia https://en.wikipedia.org/wiki/Xorshift#xorwow
  struct XORWOWState {
    std::array<std::uint32_t, 5> state; // State array
    std::uint32_t index;                // Current index in the state array

    XORWOWState() = default;

    // Constructor to initialize the state with a seed
    void set_seed(const std::uint32_t seed) {
      index    = 5;
      state[0] = seed;
      for (std::uint32_t i = 1; i < 5; ++i) {
        state[i] = 1812433253U * (state[i - 1] ^ (state[i - 1] >> 30)) + i;
      }
    }

    // Generate the next random number
    inline fp_type next() {
      /* Algorithm "xorwow" from p. 5 of Marsaglia, "Xorshift RNGs" */
      std::uint32_t t = state[4];

      const std::uint32_t s = state[0]; /* Perform a contrived 32-bit rotate. */
      state[4]             = state[3];
      state[3]             = state[2];
      state[2]             = state[1];
      state[1]             = s;

      t ^= t >> 2;
      t ^= t << 1;
      t ^= s ^ (s << 4);
      state[0] = t;
      index += 362437;
      return static_cast<fp_type>(t + index) /
             static_cast<fp_type>(std::numeric_limits<std::uint32_t>::max());
    }
  };

  GENERATE_SOA_LAYOUT(SyclRandomStates, SOA_COLUMN(XORWOWState, states))

  GENERATE_SOA_BLOCKS(SyclRandomData, SOA_BLOCK(random, SyclRandomStates))

  struct sycl_random_object {
    sycl_random_object(std::shared_ptr<queue_sycl> q_): q(q_), state(q) {};
    sycl_random_object(const sycl_random_object &)            = delete;
    sycl_random_object(sycl_random_object &&)                 = delete;
    sycl_random_object &operator=(const sycl_random_object &) = delete;
    sycl_random_object &operator=(sycl_random_object &&)      = delete;

    void alloc(const std::size_t num_elements);
    void alloc(const std::size_t num_elements, const std::size_t seed);

    [[nodiscard]] inline auto dev_pointer() { return state.view().random().states().data(); }

  private:
    std::shared_ptr<queue_sycl> q;
    using state_layout = SyclRandomData<>;
    soa_device_buffer<state_layout, queue_sycl> state;
    std::size_t size = 0;
  };

} // namespace mudock
