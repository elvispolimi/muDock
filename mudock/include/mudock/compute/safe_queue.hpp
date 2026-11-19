#pragma once

#include <cassert>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <memory>
#include <mudock/format/format_id.hpp>
#include <mudock/log.hpp>
#include <mutex>
#include <string>
#include <utility>

#ifdef MUDOCK_USE_MPI
  #include <mpi.h>
  #include <mudock/mpi_implementation/distributed_ranges.hpp>
#endif

namespace mudock {

  template<typename T>
  class safe_queue {
    // this is the actual container of the queue
    std::deque<std::unique_ptr<T>> buffer;
    std::size_t max_buffer_size;

    // this is a counter only for statistical purposes
    std::size_t global_counter;

    // tto signal when to exit
    bool signal_terminate;

    // The producer being finished and the queue being closed are two different events: with MPI work
    // stealing, ligands stolen from other ranks are still enqueued after the local producer is done.
    // The queue is closed (signal_terminate) when the producer is done and nobody holds it open anymore.
    bool producer_done       = false;
    std::size_t open_holders = 0;

    // these variables avoids busy waiting and actually prevent the thread to consume CPU cycles
    mutable std::mutex queue_mutex;
    std::condition_variable inwork_available;
    std::condition_variable outwork_available;

    // optional path (and format) of the file the queued items come from, so that a consumer can re-read
    // a byte range of it (e.g. a single ligand). The queue only stores it: opening and reading the file is
    // up to the consumer. Empty if there is no source file.
    std::string source_path;
    supported_format source_format = supported_format::MOL2;

  public:
    using value_type     = T;
    using value_ptr_type = std::unique_ptr<T>;

    safe_queue(void): max_buffer_size(1), global_counter(0), signal_terminate(false) {}

    // this queue cannot be copied or moved around
    safe_queue(const safe_queue &) = delete;
    safe_queue(safe_queue &&)      = delete;

    // set the maximum number of elements in the queue and, optionally, the file the items come from
    inline void initialize(const std::size_t max_queue_size,
                           std::string path              = {},
                           const supported_format format = supported_format::MOL2) {
      std::unique_lock<std::mutex> lock(queue_mutex);
      max_buffer_size = max_queue_size;
      source_path     = std::move(path);
      source_format   = format;
    }

    // path of the file the items come from, empty if not set
    inline std::string get_source_path(void) const {
      std::unique_lock<std::mutex> lock(queue_mutex);
      return source_path;
    }

    inline supported_format get_source_format(void) const {
      std::unique_lock<std::mutex> lock(queue_mutex);
      return source_format;
    }

    inline std::size_t size(void) const {
      std::unique_lock<std::mutex> lock(queue_mutex);
      return buffer.size();
    }

    inline std::size_t max_size(void) const { return max_buffer_size; }

    inline bool empty(void) const {
      std::unique_lock<std::mutex> lock(queue_mutex);
      return buffer.empty();
    }

    inline std::size_t get_global_counter(void) const {
      std::unique_lock<std::mutex> lock(queue_mutex);
      return global_counter;
    }

    inline void send_terminate_signal(void) {
      std::unique_lock<std::mutex> lock(queue_mutex);
      signal_terminate = true;
      inwork_available.notify_all();
      outwork_available.notify_all();
    }

    // keep the queue open after the producer is done, until release_open() is called
    inline void hold_open(void) {
      std::unique_lock<std::mutex> lock(queue_mutex);
      ++open_holders;
    }

    // stop keeping the queue open: it is closed now if the producer is already done
    inline void release_open(void) {
      std::unique_lock<std::mutex> lock(queue_mutex);
      if (open_holders > 0) {
        --open_holders;
      }
      close_if_finished_locked();
    }

    // the producer will not enqueue anything else: the queue is closed now, unless someone holds it open
    inline void set_producer_done(void) {
      std::unique_lock<std::mutex> lock(queue_mutex);
      producer_done = true;
      close_if_finished_locked();
    }

    inline bool is_producer_done(void) const {
      std::unique_lock<std::mutex> lock(queue_mutex);
      return producer_done;
    }

    inline void clear_terminate_signal(void) {
      std::unique_lock<std::mutex> lock(queue_mutex);
      signal_terminate = false;
    }

    inline std::size_t clear() {
      std::unique_lock<std::mutex> lock(queue_mutex);
      const std::size_t n = buffer.size();
      buffer.clear();
      inwork_available.notify_all();
      return n;
    }

    inline bool get_terminate_signal(void) {
      std::unique_lock<std::mutex> lock(queue_mutex);
      return signal_terminate;
    }

    // this method attempt to remove and return an element from the queue.
    // NOTE: this method might block the execution of the application.
    value_ptr_type dequeue() {
      // wait until there is some event
      std::unique_lock<std::mutex> lock(queue_mutex);
      while (!signal_terminate && buffer.empty()) { // spourious events might happens!
        outwork_available.wait(lock);               // release lock -> wait for a wake_up -> reaquire lock
      }

      // get a new job from the input queue (if any)
      if (!buffer.empty()) {
        auto output_data = std::move(buffer.back());
        buffer.pop_back();
        inwork_available.notify_one();
        return output_data;
      } else {
        assert(signal_terminate);
        return value_ptr_type{};
      }
    }

    // non-blocking version of dequeue: returns an empty pointer immediately if the queue is empty
    value_ptr_type try_dequeue() {
      std::unique_lock<std::mutex> lock(queue_mutex);
      if (buffer.empty()) {
        return value_ptr_type{};
      }
      auto output_data = std::move(buffer.back());
      buffer.pop_back();
      inwork_available.notify_one();
      return output_data;
    }

  private:
    // close the queue if the producer is done and nobody holds it open (queue_mutex must be held)
    inline void close_if_finished_locked(void) {
      if (producer_done && open_holders == 0) {
        signal_terminate = true;
        inwork_available.notify_all();
        outwork_available.notify_all();
      }
    }

  public:
    // this method attempt to insert an element in the queue. In case of success the queue owns the element and the user is not
    // allowed to dereference the pointer. If the operation fails, i.e. the termination signal is set, the owner
    // of the data is still the caller
    bool enqueue(value_ptr_type &input_data) {
      // try to enqueue the element (if there is enough space)
      std::unique_lock<std::mutex> lock(queue_mutex);
      while (!signal_terminate && (buffer.size() >= max_buffer_size)) { // spourious events might happens!
        inwork_available.wait(lock); // release lock -> wait for a wake_up -> reaquire lock
      }

      // if the terminate signal is set, do not enqueue the element
      if (signal_terminate) {
        return false;
      }

      // otherwise, store the data in the back of the container
      buffer.emplace_front(std::move(input_data));
      outwork_available.notify_one();
      global_counter += 1;
      return true;
    }
  };
} // namespace mudock
