#pragma once

#include <functional>
#include <mudock/compute/ordered_submission.hpp>
#include <mudock/compute/queue.hpp>
#include <new>
#include <omp.h>
#include <stdexcept>
#include <utility>
#include <vector>

namespace mudock {
  struct queue_omp;
  struct omp_kernel_order_backend;

  struct queue_omp final: queue {
    queue_omp(const int id_, const device_type type_): queue(id_, type_) {
      if (type_ != device_type::GPU || id_ < 0 || id_ >= omp_get_num_devices())
        throw std::runtime_error("Invalid OpenMP offload device id");
    }

    // Keep the same callable interface as the CPU queues. OMP launchers are
    // ordinary functions whose bodies contain the target region; keeping the
    // launch there lets the compiler see and lower the complete region.
    template<const char* region_name, class F, class... Args>
    void invoke_kernel(F&& f, Args&&... args) {
      (void) region_name;
      launch_ordered_kernel<omp_kernel_order_backend>(id, *this, [&] {
        std::invoke(std::forward<F>(f), std::forward<Args>(args)...);
      });
    }

    template<class F, class... Args>
    void invoke_kernel(F&& f, Args&&... args) {
      launch_ordered_kernel<omp_kernel_order_backend>(id, *this, [&] {
        std::invoke(std::forward<F>(f), std::forward<Args>(args)...);
      });
    }

    void alloc(void** ptr, const size_t bytes) override {
      *ptr = omp_target_alloc(bytes, id);
      if (!*ptr && bytes != 0)
        throw std::bad_alloc{};
    }
    void free(void** ptr, const size_t = 0) override {
      if (*ptr)
        omp_target_free(*ptr, id);
      *ptr = nullptr;
    }
    void set_to_value(void* ptr, const size_t bytes, const char value) override {
      std::vector<char> host(bytes, value);
      copy_host2device(host.data(), ptr, bytes);
    }
    void copy_host2device(const void* src, void* dst, const size_t bytes) override {
      if (omp_target_memcpy(dst, src, bytes, 0, 0, id, omp_get_initial_device()) != 0)
        throw std::runtime_error("OpenMP host-to-device copy failed");
    }
    void copy_device2host(const void* src, void* dst, const size_t bytes) override {
      if (omp_target_memcpy(dst, src, bytes, 0, 0, omp_get_initial_device(), id) != 0)
        throw std::runtime_error("OpenMP device-to-host copy failed");
    }
    void copy_device2device(const void* src, void* dst, const size_t bytes) override {
      if (omp_target_memcpy(dst, src, bytes, 0, 0, id, id) != 0)
        throw std::runtime_error("OpenMP device-to-device copy failed");
    }
    void operator()() override {}
    bool obj_required() override { return true; }
    void synchronize() override {}
  };

  // OpenMP target regions are synchronous here, so no runtime event is needed.
  // The shared ordering helper still serializes host submissions when enabled.
  struct omp_kernel_order_backend {
    using event_type                          = unsigned char;
    static constexpr bool retain_lock_storage = false;

    static event_type create_event(int) { return {}; }
    static void destroy_event(event_type) {}

    template<class Launch>
    static event_type submit(queue_omp&, const event_type*, event_type, Launch&& launch) {
      std::invoke(std::forward<Launch>(launch));
      return {};
    }
  };
} // namespace mudock
