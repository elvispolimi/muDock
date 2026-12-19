#pragma once

#include <atomic>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <thread>
#include <utility>
#include <mudock/compute/reorder_buffer.hpp>
#include <mudock/compute/safe_queue.hpp>
#include <mudock/compute/stage.hpp>
#include <mudock/compute/threadpool.hpp>
#include <mudock/cpp_implementation/vectorization.hpp>
#include <mudock/knobs.hpp>
#include <mudock/likwid_utils.hpp>
#include <mudock/log.hpp>
#include <mudock/molecule.hpp>

#ifdef MUDOCK_USE_MPI
  #include <mpi.h>
  #include <mudock/mpi_implementation/work_stealing.hpp>
#endif

namespace mudock {

  template<typename stage_t>
  class worker: public worker_interface {
    int id = 0;

    // this a reference to the input and output queues
    std::shared_ptr<safe_queue<static_molecule>> input_stack;
    std::shared_ptr<safe_queue<static_molecule>> output_stack;

    // this is a reoder buffer that we can use to fetch baches of ligands out of order
    std::shared_ptr<reorder_buffer<static_molecule>> rob;

    // this is the functor tha actually implement the virtual screening
    stage_t pipeline;
    std::atomic<std::size_t>* in_flight_ligands = nullptr;

#ifdef MUDOCK_USE_MPI
    // set only on the worker that does the work stealing for this rank (see work_stealer::claim)
    std::optional<work_stealer> stealer;
#endif

    void process(batch<static_molecule>& b) {
#ifdef MUDOCK_SIMULATE_GPU
      info("Rank ", id, " processing batch of ", b.num_ligands, " ligands (max atoms ", b.batch_max_atoms, ")");
#endif
      if (in_flight_ligands != nullptr) {
        in_flight_ligands->fetch_add(b.num_ligands, std::memory_order_relaxed);
      }

      try {
        pipeline.prepare(b);
        pipeline();
        pipeline.teardown(b);
      } catch (const std::runtime_error& e) { error("Unable to virtual screen a batch due to ", e.what()); }

      for (auto& batch_ligand: std::span(b.molecules.data(), b.num_ligands)) {
        output_stack->enqueue(batch_ligand);
      }

      if (in_flight_ligands != nullptr) {
        in_flight_ligands->fetch_sub(b.num_ligands, std::memory_order_relaxed);
      }
    }

    // add a ligand to the reorder buffer and process the batch if it is full
    void consume(std::unique_ptr<static_molecule> ligand) {
      auto [new_batch, is_valid] = rob->add_ligand(std::move(ligand));
      if (is_valid) {
        process(new_batch);
      }
    }

    // finish the half empty batches in the rob
    void flush_rob() {
      auto rob_is_empty = false;
      while (!rob_is_empty) {
        auto [half_batch, is_valid] = rob->flush_one();
        if (is_valid) {
          process(half_batch);
        } else {
          rob_is_empty = true;
        }
      }
    }


    // plain worker: process the input ligands until the queue is closed
    void run_local() {
      while (auto new_ligand = input_stack->dequeue()) {
        consume(std::move(new_ligand));
      }
      flush_rob();
    }

#ifdef MUDOCK_USE_MPI
    // process one ligand of the input queue without blocking. Returns false if there was nothing to do
    inline bool compute_step() {
      auto ligand = input_stack->try_dequeue();
      if (!ligand) {
        return false;
      }
      consume(std::move(ligand));
      return true;
    }

    // stealer worker: interleave computation and work stealing on the same thread
    void run_stealer() {
      // the terminate signal is checked before empty(): once it is set nothing else is enqueued
      while (!(stealer->finished() && input_stack->get_terminate_signal() && input_stack->empty())) {
        const bool worked = compute_step();
        stealer->request_step();
        stealer->respond_step();
        if (!worked) {
          std::this_thread::yield(); // nothing to compute: do not burn the core while waiting
        }
      }
      flush_rob();
    }
#endif

  public:
    worker(std::shared_ptr<safe_queue<static_molecule>>& input_molecules,
           std::shared_ptr<safe_queue<static_molecule>>& output_molecules,
           std::shared_ptr<reorder_buffer<static_molecule>> rb,
           // const std::size_t cpu_id,
           stage_t&& _pipeline,
           std::atomic<std::size_t>* active_ligands = nullptr)
        : input_stack(input_molecules),
          output_stack(output_molecules),
          rob(rb),
          pipeline(std::move(_pipeline)),
          in_flight_ligands(active_ligands) {
#ifdef MUDOCK_USE_MPI
      MPI_Comm_rank(MPI_COMM_WORLD, &id);
      // done in the constructor because the workers are created before the producer starts
      stealer = work_stealer::claim(input_stack, rob);
#endif
    }

    void main() {
#ifdef MUDOCK_USE_MPI
      if (stealer) {
        run_stealer();
        return;
      }
#endif
      run_local();
    }
  };
} // namespace mudock
