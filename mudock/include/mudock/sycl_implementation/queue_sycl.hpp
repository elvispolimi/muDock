#pragma once

#include <memory>
#include <mudock/compute/queue.hpp>
#include <mudock/grid/mdindex.hpp>

namespace mudock {
  struct queue_sycl: queue {
    queue_sycl(const int _id, const device_type dev_t);
    ~queue_sycl();

    // non-copyable, but movable (optional)
    queue_sycl(const queue_sycl&)            = delete;
    queue_sycl& operator=(const queue_sycl&) = delete;

    queue_sycl(queue_sycl&&) noexcept;
    queue_sycl& operator=(queue_sycl&&) noexcept;

    // Template definitions are provided by queue_sycl_kernels.hpp in calling TUs.
    template<class F, class... Args>
    inline void invoke_kernel(const index3D gridDim, const index3D blockDim, Args&&... args);

    template<class F, class... Args>
    inline void invoke_kernel(const int gridDim, const int blockDim, Args&&... args);

    void alloc(void**, const size_t) override;
    void free(void**, const size_t bytes = 0) override;
    void host_alloc(void**, const size_t) override;
    void host_free(void**, const size_t bytes = 0) override;
    void set_to_value(void*, const size_t, const char) override;
    void copy_host2device(const void*, void*, const size_t) override;
    void copy_device2host(const void*, void*, const size_t) override;
    void copy_device2device(const void*, void*, const size_t) override;
    bool obj_required() override { return true; }

    void operator()() override;

    void synchronize() override;

  private:
    struct impl;
    // Opaque accessor keeps SYCL runtime types out of this lightweight header.
    void* native_queue_handle();
    std::unique_ptr<impl> impl_;
  };

} // namespace mudock
