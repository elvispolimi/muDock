#pragma once

#include <algorithm>
#include <atomic>
#include <istream>
#include <limits>
#include <mudock/format/supported_format.hpp>
#include <string>
#include <string_view>
#include <oneapi/tbb/parallel_pipeline.h>

namespace mudock {

  // A piece of the input file holding (normally) exactly one ligand, plus its byte range in the file.
  struct ligand_chunk {
    std::string text;
    std::size_t begin = 0; // byte offset of text[0] in the input file; the chunk ends at begin + text.size()
  };

  template<supported_format format>
  class stream_filter {
    std::istream& stream_;
    std::size_t end_;
    const std::size_t max_bytes_per_token_;
    mutable std::string buffered_text_;
    mutable std::size_t buffer_offset_ = 0; // file offset of buffered_text_[0]
    mutable type_of_format<format> format_splitter_;
    mutable bool flushed_ = false;
    std::atomic<bool>* stop_requested;

    // Take the first n bytes of the buffer as a chunk and advance the file offset accordingly
    ligand_chunk take_front(std::size_t n) const {
      ligand_chunk chunk;
      chunk.begin = buffer_offset_;
      if (n == buffered_text_.size()) {
        chunk.text = std::move(buffered_text_);
        buffered_text_.clear();
      } else {
        chunk.text = buffered_text_.substr(0, n);
        buffered_text_.erase(0, n);
      }
      buffer_offset_ += n;
      return chunk;
    }

    // Emit whatever is left in the buffer (the last ligand), or stop the pipeline
    ligand_chunk flush_or_stop(oneapi::tbb::flow_control& fc) const {
      if (!flushed_ && !buffered_text_.empty()) {
        flushed_ = true;
        return take_front(buffered_text_.size());
      }
      fc.stop();
      return {};
    }

  public:
    explicit stream_filter(std::istream& in,
                           std::size_t max_bytes_per_token,
                           std::size_t end = std::numeric_limits<std::size_t>::max(),
                           std::atomic<bool>* stop = nullptr)
        : stream_(in),
          max_bytes_per_token_(max_bytes_per_token),
          stop_requested(stop) {
      const std::streampos cur = stream_.tellg();
      buffer_offset_           = cur == std::streampos(-1) ? 0 : static_cast<std::size_t>(cur);

      if (end != std::numeric_limits<std::size_t>::max()) {
        end_ = end;
        return;
      }

      stream_.seekg(0, std::ios::end);
      end_ = static_cast<std::size_t>(stream_.tellg());
      stream_.seekg(cur);
    }

    // Source filter: reads from the input stream and produces one ligand per chunk
    ligand_chunk operator()(oneapi::tbb::flow_control& fc) const {
      auto should_stop = [&]() {
        return stop_requested != nullptr && stop_requested->load(std::memory_order_relaxed);
      };

      while (true) {
        if (should_stop()) {
          buffered_text_.clear();
          flushed_ = true;
          fc.stop();
          return {};
        }

        // The buffer already holds a complete ligand (a second start token is present): emit it
        if (!buffered_text_.empty()) {
          const auto next = format_splitter_.next_molecule_start_index(std::string_view{buffered_text_});
          if (next != std::string_view::npos) {
            return take_front(next);
          }
        }

        // The stream position is unavailable (EOF reached or stream in a failed state): emit the last ligand
        const std::streampos pos = stream_.tellg();
        if (pos == std::streampos(-1)) {
          return flush_or_stop(fc);
        }

        // We reached the end of the assigned byte range: emit the last ligand
        const std::size_t cur = static_cast<std::size_t>(pos);
        if (cur >= end_) {
          return flush_or_stop(fc);
        }

        const std::size_t bytes_per_token = std::min(max_bytes_per_token_, end_ - cur);
        std::string buf(bytes_per_token, '\0');
        stream_.read(buf.data(), static_cast<std::streamsize>(buf.size()));
        // The read returned no bytes: nothing more to read, emit the last ligand
        if (stream_.gcount() <= 0) {
          return flush_or_stop(fc);
        }

        buf.resize(static_cast<std::size_t>(stream_.gcount()));
        buffered_text_ += buf;
      }
    }
  };

} // namespace mudock
