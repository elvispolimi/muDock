#include <cstdlib>
#include <memory>
#include <mudock/compute/ordered_submission.hpp>
#include <mudock/compute/reorder_buffer.hpp>
#include <mudock/cuda_implementation/cuda_utils.cuh>
#include <mudock/cuda_implementation/queue_cuda.cuh>
#include <mudock/log.hpp>
#include <mudock/molecule.hpp>
#include <mudock/type_alias.hpp>
#include <mudock/utils.hpp>

namespace mudock {
  namespace {
    struct cuda_kernel_order_backend {
      using event_type = cudaEvent_t;
      [[maybe_unused]] static constexpr bool retain_lock_storage = false;

      [[maybe_unused]] static event_type create_event(const int device_id) {
        MUDOCK_CHECK(cudaSetDevice(device_id));
        event_type event{};
        MUDOCK_CHECK(cudaEventCreateWithFlags(&event, cudaEventDisableTiming));
        return event;
      }

      [[maybe_unused]] static void destroy_event(const event_type event) {
        if (event) (void) cudaEventDestroy(event);
      }

      template<class Launch>
      static event_type submit(cudaStream_t stream,
                               const event_type* previous,
                               const event_type event,
                               Launch&& launch) {
        if (previous) MUDOCK_CHECK(cudaStreamWaitEvent(stream, *previous, 0));
        std::forward<Launch>(launch)();
        if (event) MUDOCK_CHECK(cudaEventRecord(event, stream));
        return event;
      }
    };
  } // namespace

  struct queue_cuda::impl {
    cudaStream_t stream;
    int device_id;
    impl(const int id) {
      device_id = id;
      MUDOCK_CHECK(cudaSetDevice(static_cast<int>(id)));
      MUDOCK_CHECK(cudaStreamCreate(&stream));
    };
    ~impl() noexcept(false) { MUDOCK_CHECK(cudaStreamDestroy(stream)); };
  };

  queue_cuda::queue_cuda(const int _id, const device_type _dev_type)
      : queue(_id, _dev_type), impl_(std::make_unique<impl>(_id)) {
    assert(dev_type == device_type::GPU && "CUDA supports only GPUs devices");
  };
  queue_cuda::~queue_cuda() = default; // unique_ptr will destroy Impl

  queue_cuda::queue_cuda(queue_cuda&&) noexcept = default;

  //TODO find a better way to specific grid and block dimensions
  //TODO what about shared mem?
  void queue_cuda::launch_kernel(void* f, void* args[], const index3D gridDim, const index3D blockDim) {
    assert(gridDim.size_x() > 0 && blockDim.size_x() > 0);
    assert(gridDim.size_y() > 0 && blockDim.size_y() > 0);
    assert(gridDim.size_z() > 0 && blockDim.size_z() > 0);

    const dim3 grid  = dim3{static_cast<unsigned int>(gridDim.size_x()),
                            static_cast<unsigned int>(gridDim.size_y()),
                            static_cast<unsigned int>(gridDim.size_z())};
    const dim3 block = dim3{static_cast<unsigned int>(blockDim.size_x()),
                            static_cast<unsigned int>(blockDim.size_y()),
                            static_cast<unsigned int>(blockDim.size_z())};

    // const std::size_t shared_mem =
    //     std::max(configuration.population_number, static_cast<std::size_t>(BLOCK_SIZE)) * sizeof(fp_type);
    launch_ordered_kernel<cuda_kernel_order_backend>(impl_->device_id, impl_->stream, [&] {
      MUDOCK_CHECK(cudaLaunchKernel(f, grid, block, args, 0, impl_->stream));
      MUDOCK_CHECK_KERNELCALL();
    });
  };
  void queue_cuda::launch_kernel(void* f, void* args[], const int gridDim, const int blockDim) {
    assert(gridDim >= 0 && blockDim >= 0);
    launch_kernel(f, args, {gridDim, 1, 1}, {blockDim, 1, 1});
  };

  void queue_cuda::alloc(void** ptr, const size_t bytes) {
    MUDOCK_CHECK(cudaMallocAsync(ptr, bytes, impl_->stream));
  };
  void queue_cuda::free(void** ptr, const size_t) {
    if (*ptr != nullptr) {
      MUDOCK_CHECK(cudaFreeAsync(*ptr, impl_->stream));
      *ptr = nullptr;
    }
  };
  void queue_cuda::host_alloc(void** ptr, const size_t bytes) {
    MUDOCK_CHECK(cudaHostAlloc(ptr, bytes, cudaHostAllocDefault));
  };
  void queue_cuda::host_free(void** ptr, const size_t) {
    if (*ptr != nullptr) {
      MUDOCK_CHECK(cudaFreeHost(*ptr));
      *ptr = nullptr;
    }
  };
  void queue_cuda::set_to_value(void* ptr, const size_t num_bytes, const char value) {
    MUDOCK_CHECK(cudaMemsetAsync(ptr, value, num_bytes, impl_->stream));
  };
  void queue_cuda::copy_host2device(const void* host, void* device, const size_t num_bytes) {
    MUDOCK_CHECK(cudaMemcpyAsync(device, host, num_bytes, cudaMemcpyHostToDevice, impl_->stream));
  };
  void queue_cuda::copy_device2host(const void* device, void* host, const size_t num_bytes) {
    MUDOCK_CHECK(cudaMemcpyAsync(host, device, num_bytes, cudaMemcpyDeviceToHost, impl_->stream));
  };
  void queue_cuda::copy_device2device(const void* device_src, void* device_dest, const size_t num_bytes) {
    MUDOCK_CHECK(
      cudaMemcpyAsync(device_dest, device_src, num_bytes, cudaMemcpyDeviceToDevice, impl_->stream));
  };
  void queue_cuda::operator()() {
    // Setup default stream/device
  };

  void queue_cuda::synchronize() { MUDOCK_CHECK(cudaStreamSynchronize(impl_->stream)); };

} // namespace mudock
