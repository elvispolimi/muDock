#pragma once

#include <array>
#include <concepts>
#include <functional>
#include <memory>
#include <mudock/compute/devices_memory.hpp>
#include <mutex>
#include <utility>

namespace mudock {
  inline constexpr int max_ordered_kernel_devices = 16;

  template<class Backend, class Queue, class Launch>
  concept kernel_order_backend_policy = requires(Queue& queue,
                                                 const typename Backend::event_type* previous,
                                                 typename Backend::event_type event,
                                                 Launch&& launch) {
    typename Backend::event_type;
    { Backend::retain_lock_storage } -> std::convertible_to<bool>;
    { Backend::create_event(0) } -> std::same_as<typename Backend::event_type>;
    { Backend::destroy_event(event) } -> std::same_as<void>;
    {
      Backend::submit(queue, previous, event, std::forward<Launch>(launch))
    } -> std::same_as<typename Backend::event_type>;
  };

  template<class Event>
  struct kernel_order_state {
    std::mutex mutex;
    Event last_event{};
    bool has_event{false};
  };

  template<class Backend>
  struct device_kernel_order: kernel_order_state<typename Backend::event_type> {
    explicit device_kernel_order(const int device_id) { this->last_event = Backend::create_event(device_id); }
    ~device_kernel_order() { Backend::destroy_event(this->last_event); }
  };

  template<class Backend>
  auto& kernel_order_storage() {
    using lock_type = device_kernel_order<Backend>;
    if constexpr (Backend::retain_lock_storage) {
      // Some runtimes require event state to outlive static runtime teardown.
      static auto* storage = new device_memory_array<max_ordered_kernel_devices, lock_type>();
      return *storage;
    } else {
      static device_memory_array<max_ordered_kernel_devices, lock_type> storage;
      return storage;
    }
  }

  template<class Backend>
  device_kernel_order<Backend>* get_kernel_order(const int device_id) {
    auto& storage = kernel_order_storage<Backend>();
    storage.init(device_id);
    return storage.v[device_id].get_data();
  }

  // Serialize submissions per device. The backend callback adds the dependency,
  // launches work, and returns the event representing that submission.
  template<class State, class Submit>
  void submit_ordered(State& state, Submit&& submit) {
    std::lock_guard guard(state.mutex);
    const auto* previous = state.has_event ? &state.last_event : nullptr;
    state.last_event     = std::invoke(std::forward<Submit>(submit), previous);
    state.has_event      = true;
  }

  // The backend owns event operations and the actual launch. The lock state,
  // per-device registry, and enabled/disabled path are shared here.
  template<class Backend, class Queue, class Launch>
  void launch_ordered_kernel(const int device_id, Queue& queue, Launch&& launch) {
    static_assert(kernel_order_backend_policy<Backend, Queue, Launch>,
                  "Kernel ordering backends must provide event_type, retain_lock_storage, create_event, "
                  "destroy_event, and submit(queue, previous, event, launch)");
#ifdef MUDOCK_KERNEL_LOCK
    auto* state = get_kernel_order<Backend>(device_id);
    submit_ordered(*state, [&](const typename Backend::event_type* previous) {
      return Backend::submit(queue, previous, state->last_event, std::forward<Launch>(launch));
    });
#else
    (void) device_id;
    (void) &Backend::create_event;
    (void) &Backend::destroy_event;
    (void) Backend::retain_lock_storage;
    (void) Backend::submit(queue,
                           static_cast<const typename Backend::event_type*>(nullptr),
                           typename Backend::event_type{},
                           std::forward<Launch>(launch));
#endif
  }
} // namespace mudock
