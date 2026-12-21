#pragma once

#include <functional>
#include <mudock/compute/ordered_submission.hpp>
#include <sycl/sycl.hpp>
#include <utility>

namespace mudock {
  struct sycl_kernel_order_backend {
    using event_type                                           = sycl::event;
    [[maybe_unused]] static constexpr bool retain_lock_storage = true;

    [[maybe_unused]] static event_type create_event(int) { return {}; }
    [[maybe_unused]] static void destroy_event(const event_type&) {}

    template<class Launch>
    static event_type
        submit(sycl::queue& queue, const event_type* previous, const event_type&, Launch&& launch) {
      return queue.submit([&](sycl::handler& handler) {
        if (previous)
          handler.depends_on(*previous);
        std::invoke(std::forward<Launch>(launch), handler);
      });
    }
  };
} // namespace mudock
