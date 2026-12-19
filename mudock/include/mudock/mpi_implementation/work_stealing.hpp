#pragma once

#include <atomic>
#include <cstdint>
#include <deque>
#include <exception>
#include <fstream>
#include <memory>
#include <mpi.h>
#include <mudock/compute/safe_queue.hpp>
#include <mudock/format/reader.hpp>
#include <mudock/log.hpp>
#include <mudock/molecule.hpp>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>
#include <mudock/compute/reorder_buffer.hpp>


#ifndef MUDOCK_MPI_MAX_STOLEN_LIGANDS
  #define MUDOCK_MPI_MAX_STOLEN_LIGANDS 1000
#endif

namespace mudock {

  enum requests : int {
    STEAL = 0,
  };

  // MPI tags: requests and replies use different tags so a reply can never be mistaken for a request
  enum message_tags : int {
    TAG_STEAL_REQUEST = 100,
    TAG_STEAL_REPLY   = 101,
  };

  // Only one worker per MPI rank does the work stealing: the first one that calls work_stealer::claim.
  // In this way all the MPI traffic of a rank comes from a single thread.
  inline std::atomic<bool> mpi_stealer_claimed{false};

  // Work stealing between MPI ranks. A ligand is identified by its byte range in the (shared) input file:
  // the victim gives away the range of one of its queued ligands, the thief re-reads and parses it and
  // pushes it in its own input queue.
  //
  // All the methods are non-blocking: the owner worker calls request_step() and respond_step() in its main
  // loop, between one ligand and the next, until finished() is true. Everything is used from that thread.
  //
  // request message (MPI_INT):         [STEAL, done_rank_0, done_rank_1, ...]
  // reply   message (MPI_UINT64_T):    [n, start_0, end_0, ..., start_n-1, end_n-1, done_rank_0, ...]
  //                                     the victim gives away half of its queue (n ligands, n may be 0)
  class work_stealer {
    int id = 0; // MPI rank of this process
    int N  = 1; // total number of MPI ranks

    std::shared_ptr<safe_queue<static_molecule>> input_stack;

    std::shared_ptr<reorder_buffer<static_molecule>> rob;

    std::unordered_set<int> known_workers_done; // MPI ranks that have no more work to give
    bool stealing_finished = false;             // this rank will not send any more steal requests

    // per-rank RNG used to pick steal victims
    std::mt19937 victim_rng{std::random_device{}()};

    // ---- thief side state: the steal request in flight (at most one) ----
    int pending_victim       = -1; // rank we are waiting a reply from, -1 if none
    std::vector<int> request_msg;  // must stay alive until the MPI_Isend completes
    MPI_Request request_send = MPI_REQUEST_NULL;

    // ---- victim side state ----
    // replies are sent with MPI_Isend: their buffers must stay alive until the send completes
    std::deque<std::pair<MPI_Request, std::vector<std::uint64_t>>> pending_replies;
    MPI_Request finish_barrier = MPI_REQUEST_NULL;
    bool barrier_posted        = false;
    bool responding_finished   = false;

    // the ligand file, opened the first time we steal (path taken from the input queue) and kept open
    std::ifstream source;

    // The stealer keeps the input queue open after the local producer is done, so that stolen ligands can
    // still be enqueued. It is released when the work stealing is over (see request_step).
    work_stealer(
      std::shared_ptr<safe_queue<static_molecule>> input,
      std::shared_ptr<reorder_buffer<static_molecule>> rb,
      const int rank, 
      const int num_ranks
    ) : id(rank), 
      N(num_ranks), 
      input_stack(std::move(input)),
      rob(std::move(rb))
    {
      input_stack->hold_open();
    }

    inline std::size_t not_done() {
      int remove = known_workers_done.contains(id) ? 1 : 0;
      return N - known_workers_done.size() - remove;
    }

    // pick a random victim among N that is not id and is not in done
    // returns -1 when there is no eligible victim left
    inline int pick_victim() {
      std::vector<int> candidates;
      candidates.reserve(static_cast<std::size_t>(N));
      for (int rank = 0; rank < N; ++rank) {
        if (rank != id && !known_workers_done.contains(rank)) {
          candidates.push_back(rank);
        }
      }
      if (candidates.empty()) {
        return -1;
      }
      std::uniform_int_distribution<std::size_t> pick(0, candidates.size() - 1);
      return candidates[pick(victim_rng)];
    }

    inline bool all_known_done() const { return known_workers_done.size() >= static_cast<std::size_t>(N); }

    template<typename It>
    inline void merge_done(It first, It last) {
      for (; first != last; ++first) {
        known_workers_done.insert(static_cast<int>(*first));
      }
    }

    // read the bytes [start, end) of the ligand file. The file path comes from the input queue; the file is
    // opened on the first call and reused by the next ones. Throws if there is no path or the read fails.
    std::string read_source_range(const std::size_t start, const std::size_t end) {
      if (!source.is_open()) {
        const std::string path = input_stack->get_source_path();
        if (path.empty()) {
          throw std::runtime_error("work_stealer: the input queue has no source file path");
        }
        source.open(path, std::ios::binary);
        if (!source.is_open()) {
          throw std::runtime_error("work_stealer: unable to open " + path);
        }
      }
      if (end < start) {
        throw std::runtime_error("work_stealer: invalid source range (end < start)");
      }

      std::string text(end - start, '\0');
      source.clear(); // a previous failed read must not block this one
      source.seekg(static_cast<std::streamoff>(start));
      source.read(text.data(), static_cast<std::streamsize>(text.size()));
      if (static_cast<std::size_t>(source.gcount()) != text.size()) {
        throw std::runtime_error("work_stealer: unable to read the requested source range");
      }
      return text;
    }

    // parse the ligand stored in [start, end) of the ligand file and enqueue it.
    // The queue is still open: we hold it open until the work stealing is over.
    inline void add_new_ligand(const std::size_t start, const std::size_t end) {
      const std::string text = read_source_range(start, end);
      auto ligand            = std::make_unique<static_molecule>();
      // same runtime -> compile-time format dispatch used by the file-path parser in reader.hpp
      constexpr_switch<0, get_num_supported_format(), 1>(
          [&](const auto format_index) {
            constexpr auto format = static_cast<supported_format>(format_index());
            *ligand               = parser<format, static_molecule>(text);
          },
          input_stack->get_source_format());
      ligand->set_file_range(start, end);
      input_stack->enqueue(ligand); // refused only if the queue was force-closed (error path)
    }

  public:
    work_stealer(const work_stealer&)            = delete;
    work_stealer& operator=(const work_stealer&) = delete;
    work_stealer(work_stealer&&)                 = default;
    work_stealer& operator=(work_stealer&&)      = default;

    // Returns the stealer of this rank if the caller is the first to ask and there are other ranks,
    // otherwise std::nullopt. Must be called before the producer of `input` is done (i.e. when the
    // workers are created), otherwise the queue may already be closed.
    static std::optional<work_stealer> claim(
      std::shared_ptr<safe_queue<static_molecule>> input,
      std::shared_ptr<reorder_buffer<static_molecule>> rb
    ) {
      int rank = 0, num_ranks = 1;
      MPI_Comm_rank(MPI_COMM_WORLD, &rank);
      MPI_Comm_size(MPI_COMM_WORLD, &num_ranks);
      if (num_ranks <= 1 || mpi_stealer_claimed.exchange(true)) {
        return std::nullopt;
      }
      return work_stealer(std::move(input), std::move(rb), rank, num_ranks);
    }

    // true when this rank has stopped stealing and every rank has stopped sending requests
    [[nodiscard]] inline bool finished() const { return responding_finished; }

    // ---- thief side ----
    // Does one non-blocking step: either checks the reply of the request in flight, or sends a new request.
    void request_step() {
      if (stealing_finished) {
        return;
      }

      // a request is in flight: check if the reply has arrived, without waiting for it
      if (pending_victim >= 0) {
        int has_reply = 0;
        MPI_Status status;
        MPI_Iprobe(pending_victim, TAG_STEAL_REPLY, MPI_COMM_WORLD, &has_reply, &status);
        if (!has_reply) {
          return;
        }
        int count = 0;
        MPI_Get_count(&status, MPI_UINT64_T, &count);
        std::vector<std::uint64_t> reply(static_cast<std::size_t>(count));
        MPI_Recv(reply.data(),
                 count,
                 MPI_UINT64_T,
                 pending_victim,
                 TAG_STEAL_REPLY,
                 MPI_COMM_WORLD,
                 MPI_STATUS_IGNORE);
        // the victim has replied, so it has received our request: this returns immediately
        MPI_Wait(&request_send, MPI_STATUS_IGNORE);
        const int victim = pending_victim;
        pending_victim   = -1;

        // add all the done workers that the victim gossiped to us (they follow the n ranges)
        const auto n = static_cast<std::size_t>(reply[0]);
        merge_done(reply.begin() + 1 + 2 * n, reply.end());

        // parse the stolen ligands and push them in our own input queue
        for (std::size_t i = 0; i < n; ++i) {
          try {
            add_new_ligand(static_cast<std::size_t>(reply[1 + 2 * i]), static_cast<std::size_t>(reply[2 + 2 * i]));
          } catch (const std::exception& e) { error("Unable to parse a stolen ligand due to ", e.what()); }
        }
        if (n > 0) {
          info("Worker ", id, " stole ", n, " ligands from worker ", victim);
        }
        return;
      }

      // we have nothing left to give once the producer is finished and our queue is (almost) empty
      if (input_stack->is_producer_done() && input_stack->size() <= 1) {
        known_workers_done.insert(id);
      }

      // every rank has nothing left to give: stop stealing and let the input queue close
      if (all_known_done()) {
        stealing_finished = true;
        input_stack->release_open();
        return;
      }

      // steal only once our own producer is done (otherwise the queue may be empty just because the
      // pipeline has not filled it yet) and our local queue is (almost) empty
      if (!input_stack->is_producer_done() || input_stack->size() > 1) {
        return;
      }

      const int victim = pick_victim();
      if (victim < 0) {
        return; // every other rank is known to be done: keep consuming our own queue
      }

      // send a steal request + the set of known done workers
      request_msg.assign(1, STEAL);
      request_msg.insert(request_msg.end(), known_workers_done.begin(), known_workers_done.end());
      MPI_Isend(request_msg.data(),
                static_cast<int>(request_msg.size()),
                MPI_INT,
                victim,
                TAG_STEAL_REQUEST,
                MPI_COMM_WORLD,
                &request_send);
      pending_victim = victim;
    }

    // ---- victim side ----
    // Serves the steal requests that have arrived, without blocking. A rank that has finished stealing
    // keeps answering "no work" (instead of going silent) so that thieves never wait forever on a reply.
    void respond_step() {
      if (responding_finished) {
        return;
      }

      while (true) {
        int has_request = 0;
        MPI_Status status;
        MPI_Iprobe(MPI_ANY_SOURCE, TAG_STEAL_REQUEST, MPI_COMM_WORLD, &has_request, &status);
        if (!has_request) {
          break;
        }

        // receive the instruction (is going to be steal) + the set
        int count = 0;
        MPI_Get_count(&status, MPI_INT, &count);
        std::vector<int> request(static_cast<std::size_t>(count));
        const int thief = status.MPI_SOURCE;
        MPI_Recv(request.data(), count, MPI_INT, thief, TAG_STEAL_REQUEST, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

        // add all of the set entries to our set
        merge_done(request.begin() + 1, request.end());

        // give away half of our queue: reply = [n, start_0, end_0, ..., done set]
        auto& [reply_send, reply] = pending_replies.emplace_back(MPI_REQUEST_NULL, std::vector<std::uint64_t>{0});
        if (request[0] == STEAL) {

#ifndef MUDOCK_MPI_STEAL_FROM_ROB
          // QUEUE (CPU) POLICY: give away half of the input queue
          const std::size_t queued = input_stack->size();
          const std::size_t to_give = queued > 2 ? queued / 2 : 0;
          reply.reserve(1 + 2 * to_give + known_workers_done.size());

          for (std::size_t i = 0; i < to_give; ++i) {
            // non-blocking: the other workers may have emptied the queue after the size() check
            auto ligand = input_stack->try_dequeue();
            if (!ligand) {
              break;
            }
            reply.push_back(ligand->file_begin());
            reply.push_back(ligand->file_end());
          }

#else
          // ROB (GPU) POLICY: give away (up to max_stolen_ligands) ligands of the highest non-empty bucket of the
          // reorder buffer. They have not been docked yet, so the thief re-reads them from the file
          constexpr int max_stolen_ligands = MUDOCK_MPI_MAX_STOLEN_LIGANDS;
          auto [stolen, is_valid]          = rob->remove_ligands(max_stolen_ligands);
          if (is_valid) {
            reply.reserve(1 + 2 * static_cast<std::size_t>(stolen.num_ligands) + known_workers_done.size());
            for (int i = 0; i < stolen.num_ligands; ++i) {
              const auto& ligand = stolen.molecules[static_cast<std::size_t>(i)];
              reply.push_back(ligand->file_begin());
              reply.push_back(ligand->file_end());
            }
          }
#endif

          reply[0] = (reply.size() - 1) / 2;
          if (reply[0] > 0) {
            info("Worker ", id, " got stolen ", reply[0], " ligands from worker ", thief);
          }
        }

        // respond with the coordinates and with the new set
        reply.insert(reply.end(), known_workers_done.begin(), known_workers_done.end());
        MPI_Isend(reply.data(),
                  static_cast<int>(reply.size()),
                  MPI_UINT64_T,
                  thief,
                  TAG_STEAL_REPLY,
                  MPI_COMM_WORLD,
                  &reply_send);
      }

      // release the buffers of the replies that have been delivered
      while (!pending_replies.empty()) {
        int sent = 0;
        MPI_Test(&pending_replies.front().first, &sent, MPI_STATUS_IGNORE);
        if (!sent) {
          break;
        }
        pending_replies.pop_front();
      }

      // Termination: we cannot stop answering as soon as *we* are done stealing, because other ranks may
      // still send us requests and would wait forever for a reply. Once we stop stealing we join a
      // non-blocking barrier: it completes only when every rank has stopped stealing, so after that no
      // further request can arrive.
      if (!barrier_posted && stealing_finished) {
        MPI_Ibarrier(MPI_COMM_WORLD, &finish_barrier);
        barrier_posted = true;
      }
      if (barrier_posted) {
        int everyone_finished = 0;
        MPI_Test(&finish_barrier, &everyone_finished, MPI_STATUS_IGNORE);
        if (everyone_finished) {
          // every thief has received its reply, so these complete immediately
          for (auto& [reply_send, reply]: pending_replies) {
            MPI_Wait(&reply_send, MPI_STATUS_IGNORE);
          }
          pending_replies.clear();
          responding_finished = true;
        }
      }
    }
  };

} // namespace mudock
