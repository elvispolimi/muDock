#pragma once

#include <array>
#include <cstddef>
#include <cstring>
#include <memory>
#include <mudock/compute/queue.hpp>
#include <mudock/devices.hpp>
#include <mudock/knobs.hpp>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace mudock {

  namespace detail {
    template<typename SoA, typename = void>
    struct soa_size_array {
      using type = typename SoA::size_type;
    };

    template<typename SoA>
    struct soa_size_array<SoA, std::void_t<decltype(SoA::blocksNumber)>> {
      using type = std::array<typename SoA::size_type, SoA::blocksNumber>;
    };
  }  // namespace detail

  // Owns the host allocation and its layout/view.
  template<typename SoA>
  class soa_host_buffer {
  public:
    using size_type = typename SoA::size_type;
    using size_array = std::array<size_type, SoA::blocksNumber>;
    using view_type = typename SoA::View;
    using size_result_type = decltype(std::declval<SoA&>().metadata().size());

    explicit soa_host_buffer(std::shared_ptr<queue> queue): queue_(std::move(queue)) {
      if (!queue_)
        throw std::invalid_argument("A SOA host buffer requires a queue");
    }
    soa_host_buffer(const soa_host_buffer&)            = delete;
    soa_host_buffer& operator=(const soa_host_buffer&) = delete;
    soa_host_buffer(soa_host_buffer&& other) noexcept
        : queue_(std::move(other.queue_)),
          storage_(std::exchange(other.storage_, nullptr)),
          capacity_(std::exchange(other.capacity_, 0)),
          soa_(std::move(other.soa_)),
          view_(std::move(other.view_)) {}
    soa_host_buffer& operator=(soa_host_buffer&& other) noexcept(false) {
      if (this != &other) {
        release();
        queue_    = std::move(other.queue_);
        storage_  = std::exchange(other.storage_, nullptr);
        capacity_ = std::exchange(other.capacity_, 0);
        soa_      = std::move(other.soa_);
        view_     = std::move(other.view_);
      }
      return *this;
    }
    ~soa_host_buffer() noexcept(false) { release(); }

    void bind(const size_array& sizes) {
      const auto bytes = SoA::computeDataSize(sizes);
      if (bytes > capacity_)
        throw std::length_error("SOA layout exceeds its reserved host capacity");
      soa_ = SoA(storage_, sizes);
      view_ = view_type{soa_};
    }

    void reserve(const std::size_t bytes) {
      if (bytes <= capacity_)
        return;

      void* new_storage = nullptr;
      queue_->host_alloc(&new_storage, bytes);
      try {
        release();
      } catch (...) {
        queue_->host_free(&new_storage, bytes);
        throw;
      }
      storage_  = static_cast<std::byte*>(new_storage);
      capacity_ = bytes;
    }

    [[nodiscard]] std::byte* data() { return storage_; }
    [[nodiscard]] const std::byte* data() const { return storage_; }
    [[nodiscard]] size_result_type size() const { return soa_.metadata().size(); }
    [[nodiscard]] SoA& soa() { return soa_; }
    [[nodiscard]] const SoA& soa() const { return soa_; }
    [[nodiscard]] view_type& view() { return view_; }
    [[nodiscard]] const view_type& view() const { return view_; }

  private:
    void release() {
      if (storage_) {
        // Pinned host memory must outlive any queued asynchronous transfer using it.
        queue_->synchronize();
        queue_->host_free(reinterpret_cast<void**>(&storage_), capacity_);
        capacity_ = 0;
      }
    }

    std::shared_ptr<queue> queue_;
    std::byte* storage_ = nullptr;
    std::size_t capacity_ = 0;
    SoA soa_;
    view_type view_;
  };

  // Owns a device allocation and its layout/view. The queue supplies backend operations.
  template<typename SoA, typename queue_type>
  class soa_device_buffer {
  public:
    using size_type = typename SoA::size_type;
    using size_array = typename detail::soa_size_array<SoA>::type;
    using view_type = typename SoA::View;
    using size_result_type = decltype(std::declval<SoA&>().metadata().size());

    explicit soa_device_buffer(std::shared_ptr<queue_type> queue)
        : queue_(queue) {
      if (!queue_)
        throw std::invalid_argument("A SOA device buffer requires a queue");
    }

    soa_device_buffer(const soa_device_buffer&) = delete;
    soa_device_buffer& operator=(const soa_device_buffer&) = delete;
    soa_device_buffer(soa_device_buffer&& other) noexcept
        : queue_(std::move(other.queue_)),
          storage_(std::exchange(other.storage_, nullptr)),
          capacity_(std::exchange(other.capacity_, 0)),
          soa_(std::move(other.soa_)),
          view_(std::move(other.view_)) {}
    soa_device_buffer& operator=(soa_device_buffer&& other) noexcept(false) {
      if (this != &other) {
        release();
        queue_ = std::move(other.queue_);
        storage_ = std::exchange(other.storage_, nullptr);
        capacity_ = std::exchange(other.capacity_, 0);
        soa_ = std::move(other.soa_);
        view_ = std::move(other.view_);
      }
      return *this;
    }
    ~soa_device_buffer() noexcept(false) { release(); }

    void reserve(const std::size_t bytes) {
      if (bytes <= capacity_)
        return;
      release();
      queue_->alloc(reinterpret_cast<void**>(&storage_), bytes);
      capacity_ = bytes;
    }

    void bind(const size_array& sizes) {
      const auto bytes = SoA::computeDataSize(sizes);
      if (bytes > capacity_)
        throw std::length_error("SOA layout exceeds its reserved device capacity");
      soa_ = SoA(storage_, sizes);
      view_ = view_type{soa_};
    }

    [[nodiscard]] std::byte* data() { return storage_; }
    [[nodiscard]] const std::byte* data() const { return storage_; }
    [[nodiscard]] size_result_type size() const { return soa_.metadata().size(); }
    [[nodiscard]] SoA& soa() { return soa_; }
    [[nodiscard]] const SoA& soa() const { return soa_; }
    [[nodiscard]] view_type& view() { return view_; }
    [[nodiscard]] const view_type& view() const { return view_; }

  private:
    void release() {
      if (storage_ && queue_)
        queue_->free(reinterpret_cast<void**>(&storage_), capacity_);
      storage_ = nullptr;
      capacity_ = 0;
    }

    std::shared_ptr<queue_type> queue_;
    std::byte* storage_ = nullptr;
    std::size_t capacity_ = 0;
    SoA soa_;
    view_type view_;
  };

  // Retains the supplied queue and owns the host/device storage for one SOA layout.
  template<typename SoA, typename queue_type>
  class soa_buffer {
  public:
    using queue_t = queue_type;
    using soa_type = SoA;
    using size_type = typename SoA::size_type;
    using size_array = std::array<size_type, SoA::blocksNumber>;
    using view_type = typename SoA::View;

    explicit soa_buffer(std::shared_ptr<queue_type> queue,
                        const knobs& conf = {},
                        const std::size_t capacity_bytes = 0)
        : configuration(conf), queue_(std::move(queue)), host_(queue_), device_(queue_) {
      if (!queue_)
        throw std::invalid_argument("A SOA buffer requires a queue");
      if (capacity_bytes > 0)
        reserve(capacity_bytes);
    }

    soa_buffer(const soa_buffer&)            = delete;
    soa_buffer& operator=(const soa_buffer&) = delete;
    soa_buffer(soa_buffer&&) = default;
    soa_buffer& operator=(soa_buffer&&) = default;

    knobs configuration;

    [[nodiscard]] auto get_queue() const { return queue_; }

    template<typename Batch>
      requires requires(const Batch& batch, const knobs& conf) { SoA::batch_sizes(batch, conf); }
    void bind_batch(const Batch& batch) {
      bind_dimensions(SoA::batch_sizes(batch, configuration));
    }

    void bind_dimensions(const size_array& sizes) {
      const auto bytes = SoA::computeDataSize(sizes);
      if (bytes > capacity_limit_) {
        if (capacity_is_fixed_)
          throw std::length_error("SOA batch exceeds the worker buffer capacity");
        host_.reserve(bytes);
        if (queue_->obj_required())
          device_.reserve(bytes);
        capacity_limit_ = bytes;
      }
      host_.bind(sizes);
      if (queue_->obj_required()) {
        device_.bind(sizes);
        device_view_ = typename soa_device_buffer<SoA, queue_type>::view_type{device_.soa()};
      } else {
        device_alias_ = SoA(host_.data(), sizes);
        device_view_ = typename soa_device_buffer<SoA, queue_type>::view_type{device_alias_};
      }
      host_view_ = typename soa_host_buffer<SoA>::view_type{host_.soa()};
    }

    void reserve(const std::size_t bytes) {
      host_.reserve(bytes);
      if (queue_->obj_required())
        device_.reserve(bytes);
      capacity_limit_ = bytes;
      capacity_is_fixed_ = true;
    }

    void copy_host2device() {
      if (queue_->obj_required())
        queue_->copy_host2device(host_.data(), device_.data(), device_.soa().metadata().byteSize());
    }

    void copy_device2host() {
      if (queue_->obj_required())
        queue_->copy_device2host(device_.data(), host_.data(), device_.soa().metadata().byteSize());
    }

    template<typename BlockGetter>
    void copy_device2host_block(BlockGetter getter) {
      if (!queue_->obj_required())
        return;
      auto host_block = getter(host_.soa());
      auto device_block = getter(device_.soa());
      queue_->copy_device2host(device_block.metadata().data(),
                               host_block.metadata().data(),
                               device_block.metadata().byteSize());
    }

    [[nodiscard]] auto host_pointer() { return host_.data(); }
    [[nodiscard]] auto host_pointer() const { return host_.data(); }
    [[nodiscard]] auto operator()() { return host_pointer(); }
    [[nodiscard]] auto num_elements() const { return host_.size(); }
    [[nodiscard]] auto dev_pointer() { return device_.data(); }
    [[nodiscard]] auto dev_pointer() const { return device_.data(); }
    [[nodiscard]] auto& host_view() { return host_view_; }
    [[nodiscard]] const auto& host_view() const { return host_view_; }
    [[nodiscard]] auto& device_view() { return device_view_; }
    [[nodiscard]] const auto& device_view() const { return device_view_; }

  private:
    std::shared_ptr<queue_type> queue_;
    soa_host_buffer<SoA> host_;
    soa_device_buffer<SoA, queue_type> device_;
    SoA device_alias_;
    typename soa_host_buffer<SoA>::view_type host_view_;
    typename soa_device_buffer<SoA, queue_type>::view_type device_view_;
    std::size_t capacity_limit_ = 0;
    bool capacity_is_fixed_ = false;
  };

}  // namespace mudock
