#include <atomic>
#include <chrono>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <mudock/sycl_implementation/sycl_random.hpp>
#include <random>
#include <vector>

namespace mudock {
  namespace {
    std::uint64_t get_random_stream_id() {
      static std::atomic<std::uint64_t> next_stream_id{0};
      thread_local const auto stream_id = next_stream_id.fetch_add(1, std::memory_order_relaxed);
      return stream_id;
    }
  }  // namespace

  void sycl_random_object::alloc(const std::size_t num_elements, const std::size_t seed) {
    if (num_elements > static_cast<std::size_t>(std::numeric_limits<state_layout::size_type>::max()))
      throw std::length_error("RNG state count exceeds the SOA dimension limit");
    const bool init = num_elements > size;
    const soa_device_buffer<state_layout, queue_sycl>::size_array sizes{
        static_cast<state_layout::size_type>(num_elements)};
    state.reserve(state_layout::computeDataSize(sizes));
    state.bind_or_alias(nullptr, sizes);
    if (init) {
      const auto seed_value = static_cast<std::uint64_t>(seed);
      const auto stream_id = get_random_stream_id();
      std::seed_seq seed_sequence{static_cast<std::uint32_t>(seed_value),
                                  static_cast<std::uint32_t>(seed_value >> 32),
                                  static_cast<std::uint32_t>(stream_id),
                                  static_cast<std::uint32_t>(stream_id >> 32)};
      auto generator = std::mt19937{seed_sequence};
      auto dist      = std::uniform_int_distribution<std::uint32_t>();
      auto host_states = std::vector<XORWOWState>(num_elements);
      for (auto& random_state: host_states)
        random_state.set_seed(dist(generator));
      q->copy_host2device(host_states.data(), dev_pointer(), num_elements * sizeof(XORWOWState));
      q->synchronize();
    }
    size = num_elements;
  };
  void sycl_random_object::alloc(const std::size_t num_elements) {
    alloc(num_elements, std::chrono::high_resolution_clock::now().time_since_epoch().count());
  };
} // namespace mudock
