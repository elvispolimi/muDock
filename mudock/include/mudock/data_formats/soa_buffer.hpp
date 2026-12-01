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

    template<typename SoA>
    struct soa_layout_traits {
      using size_type = typename SoA::size_type;
      static constexpr bool is_blocks = requires { SoA::blocksNumber; };

      template<typename... SizeArgs>
      static auto compute_data_size(const SizeArgs&... sizes) {
        if constexpr (is_blocks) {
          static_assert(sizeof...(SizeArgs) == static_cast<std::size_t>(SoA::blocksNumber));
          return SoA::computeDataSize(std::array<size_type, SoA::blocksNumber>{sizes...});
        } else {
          static_assert(sizeof...(SizeArgs) == 1);
          return SoA::computeDataSize(sizes...);
        }
      }

      template<typename... SizeArgs>
      static SoA make_layout(std::byte* data, const SizeArgs&... sizes) {
        if constexpr (is_blocks) {
          static_assert(sizeof...(SizeArgs) == static_cast<std::size_t>(SoA::blocksNumber));
          return SoA(data, std::array<size_type, SoA::blocksNumber>{sizes...});
        } else {
          static_assert(sizeof...(SizeArgs) == 1);
          return SoA(data, sizes...);
        }
      }
    };

  }  // namespace detail

  // Owns the host allocation and its layout/view.
  template<typename SoA>
  class soa_host_buffer {
  public:
    using size_type = typename SoA::size_type;
    using view_type = typename SoA::View;
    using size_result_type = decltype(std::declval<SoA&>().metadata().size());

    soa_host_buffer() = default;
    soa_host_buffer(const soa_host_buffer&) = delete;
    soa_host_buffer& operator=(const soa_host_buffer&) = delete;
    soa_host_buffer(soa_host_buffer&&) = default;
    soa_host_buffer& operator=(soa_host_buffer&&) = default;

    template<typename... SizeArgs>
    void bind(const SizeArgs&... sizes) {
      const auto bytes = detail::soa_layout_traits<SoA>::compute_data_size(sizes...);
      if (bytes > capacity_)
        throw std::length_error("SOA layout exceeds its reserved host capacity");
      soa_ = detail::soa_layout_traits<SoA>::make_layout(storage_.get(), sizes...);
      view_ = view_type{soa_};
    }

    void reserve(const std::size_t bytes) {
      if (bytes <= capacity_)
        return;
      storage_ = std::make_unique_for_overwrite<std::byte[]>(bytes);
      capacity_ = bytes;
    }

    [[nodiscard]] std::byte* data() { return storage_.get(); }
    [[nodiscard]] const std::byte* data() const { return storage_.get(); }
    [[nodiscard]] size_result_type size() const { return soa_.metadata().size(); }
    [[nodiscard]] SoA& soa() { return soa_; }
    [[nodiscard]] const SoA& soa() const { return soa_; }
    [[nodiscard]] view_type& view() { return view_; }
    [[nodiscard]] const view_type& view() const { return view_; }

  private:
    std::unique_ptr<std::byte[]> storage_;
    std::size_t capacity_ = 0;
    SoA soa_;
    view_type view_;
  };

  // Owns the device allocation and its layout/view. The queue supplies the backend operations.
  template<typename SoA, typename queue_type>
  class soa_device_buffer {
  public:
    using size_type = typename SoA::size_type;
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
          data_(std::exchange(other.data_, nullptr)),
          soa_(std::move(other.soa_)),
          view_(std::move(other.view_)) {}
    soa_device_buffer& operator=(soa_device_buffer&& other) noexcept(false) {
      if (this != &other) {
        release();
        queue_ = std::move(other.queue_);
        storage_ = std::exchange(other.storage_, nullptr);
        capacity_ = std::exchange(other.capacity_, 0);
        data_ = std::exchange(other.data_, nullptr);
        soa_ = std::move(other.soa_);
        view_ = std::move(other.view_);
      }
      return *this;
    }
    ~soa_device_buffer() noexcept(false) { release(); }

    void reserve(const std::size_t bytes) {
      if (!queue_->obj_required() || bytes <= capacity_)
        return;
      release();
      queue_->alloc(reinterpret_cast<void**>(&storage_), bytes);
      capacity_ = bytes;
    }

    template<typename... SizeArgs>
    void bind_or_alias(std::byte* host_data, const SizeArgs&... sizes) {
      const auto bytes = detail::soa_layout_traits<SoA>::compute_data_size(sizes...);
      if (queue_->obj_required()) {
        if (bytes > capacity_)
          throw std::length_error("SOA layout exceeds its reserved device capacity");
        data_ = storage_;
      } else {
        // CPU queues execute directly on host memory.  The device view must
        // alias the host allocation instead of creating a second fallback
        // allocation and copying the complete SoA.
        data_ = host_data;
      }
      soa_ = detail::soa_layout_traits<SoA>::make_layout(data_, sizes...);
      view_ = view_type{soa_};
    }

    template<typename SoAHost>
    void copy_from_host(const soa_host_buffer<SoAHost>& host) {
      static_assert(std::is_same_v<SoAHost, SoA>);
      if (size() != host.size())
        throw std::invalid_argument("Host and device SOA buffers have different sizes");
      if (queue_->obj_required())
        queue_->copy_host2device(host.data(), data_, soa_.metadata().byteSize());
    }

    template<typename SoAHost>
    void copy_to_host(soa_host_buffer<SoAHost>& host) const {
      static_assert(std::is_same_v<SoAHost, SoA>);
      if (size() != host.size())
        throw std::invalid_argument("Host and device SOA buffers have different sizes");
      if (queue_->obj_required())
        queue_->copy_device2host(data_, host.data(), soa_.metadata().byteSize());
    }

    void copy_device2host(const void* device, void* host, const std::size_t bytes) const {
      if (queue_->obj_required())
        queue_->copy_device2host(device, host, bytes);
      // With a host alias, source and destination are the same allocation.
    }

    [[nodiscard]] std::byte* data() { return data_; }
    [[nodiscard]] const std::byte* data() const { return data_; }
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
    std::byte* data_ = nullptr;
    SoA soa_;
    view_type view_;
  };

  // Owns the queue and the host/device storage for one SOA layout.
  template<typename SoA, typename queue_type>
  class soa_buffer {
  public:
    using size_type = typename SoA::size_type;
    using view_type = typename SoA::View;

    explicit soa_buffer(std::shared_ptr<queue_type> queue, const knobs& conf = {})
        : configuration(conf), queue_(std::move(queue)), device_(queue_) {
      if (!queue_)
        throw std::invalid_argument("A SOA buffer requires a queue");
    }

    soa_buffer(const knobs& conf,
               const int id,
               const device_type dev_type,
               const std::size_t capacity_bytes = 0)
        : configuration(conf),
          queue_(std::make_shared<queue_type>(id, dev_type)),
          device_(queue_) {
      if (capacity_bytes > 0)
        reserve(capacity_bytes);
    }

    soa_buffer(const soa_buffer&) = delete;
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

    template<std::size_t N>
    void bind_dimensions(const std::array<size_type, N>& sizes) {
      static_assert(N == static_cast<std::size_t>(SoA::blocksNumber));
      [&]<std::size_t... I>(std::index_sequence<I...>) {
        bind(sizes[I]...);
      }(std::make_index_sequence<N>{});
    }

    template<typename... SizeArgs>
    void bind(const SizeArgs&... sizes) {
      const auto bytes = detail::soa_layout_traits<SoA>::compute_data_size(sizes...);
      if (bytes > capacity_limit_) {
        if (capacity_is_fixed_)
          throw std::length_error("SOA batch exceeds the worker buffer capacity");
        host_.reserve(bytes);
        device_.reserve(bytes);
        capacity_limit_ = bytes;
      }
      host_.bind(sizes...);
      device_.bind_or_alias(host_.data(), sizes...);
      host_view_ = typename soa_host_buffer<SoA>::view_type{host_.soa()};
      device_view_ = typename soa_device_buffer<SoA, queue_type>::view_type{device_.soa()};
    }

    void reserve(const std::size_t bytes) {
      host_.reserve(bytes);
      device_.reserve(bytes);
      capacity_limit_ = bytes;
      capacity_is_fixed_ = true;
    }

    void copy_host2device() {
      device_.copy_from_host(host_);
      valid_ = true;
    }

    void copy_device2host() {
      device_.copy_to_host(host_);
      valid_ = false;
    }

    void copy_device2host_scores() {
      copy_device2host_block([](auto& data) -> decltype(auto) { return data.scores(); });
    }

    void copy_device2host_best() {
      copy_device2host_block([](auto& data) -> decltype(auto) { return data.best(); });
    }

    template<typename BlockGetter>
    void copy_device2host_block(BlockGetter getter) {
      auto host_block = getter(host_.soa());
      auto device_block = getter(device_.soa());
      device_.copy_device2host(device_block.metadata().data(),
                               host_block.metadata().data(),
                               device_block.metadata().byteSize());
    }

    bool is_valid() const { return valid_; }
    void set_valid() { valid_ = true; }
    void set_not_valid() { valid_ = false; }
    void invalidate() { set_not_valid(); }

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
    typename soa_host_buffer<SoA>::view_type host_view_;
    typename soa_device_buffer<SoA, queue_type>::view_type device_view_;
    std::size_t capacity_limit_ = 0;
    bool capacity_is_fixed_ = false;
    bool valid_ = false;
  };

}  // namespace mudock
