#include <atomic>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <time.h>
#include <mudock/hip_implementation/hip_random.hpp>
#include <mudock/hip_implementation/hip_utils.hpp>

namespace mudock {
  namespace {
    std::uint64_t get_random_stream_id() {
      static std::atomic<std::uint64_t> next_stream_id{0};
      thread_local const auto stream_id = next_stream_id.fetch_add(1, std::memory_order_relaxed);
      return stream_id;
    }
  }  // namespace

  __global__ void init_hiprand(hiprandState* state,
                               const unsigned long long seed,
                               const unsigned long long first_sequence,
                               const int num_elements) {
    const int id     = threadIdx.x + blockIdx.x * blockDim.x;
    const int stride = gridDim.x * blockDim.x;
    for (int index = id; index < num_elements; index += stride) {
      hiprand_init(seed, first_sequence + index, 0, &state[index]);
    }
  }

  void hip_random_object::alloc(const std::size_t num_elements, const std::size_t seed) {
    if (num_elements > static_cast<std::size_t>(std::numeric_limits<state_layout::size_type>::max()))
      throw std::length_error("RNG state count exceeds the SOA dimension limit");
    const bool init = num_elements > size;
    const soa_device_buffer<state_layout, queue_hip>::size_array sizes{
        static_cast<state_layout::size_type>(num_elements)};
    state.reserve(state_layout::computeDataSize(sizes));
    state.bind_or_alias(nullptr, sizes);
    if (init) {
      constexpr std::uint64_t sequence_stride = std::uint64_t{1} << 32;
      const auto stream_id = get_random_stream_id();
      if (stream_id > std::numeric_limits<std::uint64_t>::max() / sequence_stride)
        throw std::length_error("RNG stream identifier exceeds the supported range");
      auto* states = dev_pointer();
      const auto count = static_cast<int>(num_elements);
      const auto kernel_seed = static_cast<unsigned long long>(seed);
      const auto first_sequence = static_cast<unsigned long long>(stream_id * sequence_stride);
      void* args[] = {(void*)&states, (void*)&kernel_seed, (void*)&first_sequence, (void*)&count};
      //TODO check grid/dimensions
      q->launch_kernel((void *) init_hiprand, args, 128, BLOCK_SIZE);
      q->synchronize();
    }
    size = num_elements;
  };

  void hip_random_object::alloc(const std::size_t num_elements) {
    timespec now{};
    clock_gettime(CLOCK_REALTIME, &now);
    const auto seed = static_cast<std::size_t>(now.tv_sec) * 1000000000ULL +
                      static_cast<std::size_t>(now.tv_nsec);
    alloc(num_elements, seed);
  };
} // namespace mudock
