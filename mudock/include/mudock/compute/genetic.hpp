#pragma once

#include "mudock/knobs.hpp"

#include <algorithm>
#include <chrono>
#include <concepts>
#include <cstddef>
#include <memory>
#include <mudock/batch.hpp>
#include <mudock/chem/autodock_protein.hpp>
#include <stdexcept>
#include <type_traits>
#if !defined(__CUDACC__) && !defined(__HIPCC__)
  #include <mudock/compute/buffer_utils.hpp>
  #include <mudock/compute/docking.hpp>
  #include <mudock/compute/geometric_transform.hpp>
  #include <mudock/compute/ligand_placement.hpp>
  #include <mudock/compute/scoring.hpp>
  #include <mudock/data_formats/soa_buffer.hpp>
#endif
#include <mudock/compute/queue.hpp>
#include <mudock/compute/genetic_kernel.hpp>
#include <mudock/cpp_implementation/chromosome.hpp>
#include <mudock/log.hpp>
#include <mudock/molecule.hpp>

namespace mudock {

#if !defined(__CUDACC__) && !defined(__HIPCC__)
  template<typename queue_t,
           typename scoring_t,
           typename geometry_t,
           typename layout_set>
    requires std::derived_from<queue_t, queue> &&
             std::derived_from<typename scoring_t::template stage<queue_t, layout_set>,
                               scoring<queue_t, layout_set>>
  struct genetic: public docking<queue_t, layout_set> {
    static constexpr const char stage_name[] = "GENETIC";
    using scoring_stage = typename scoring_t::template stage<queue_t, layout_set>;
    using geometry_stage = typename geometry_t::template stage<queue_t, layout_set>;

    genetic(std::shared_ptr<soa_buffer<layout_set, queue_t>> _data,
            dynamic_molecule& protein,
            typename scoring_t::template stage<queue_t, layout_set> _scoring,
        ligand_placement _placement = {})
      : docking<queue_t, layout_set>(_data),
          score_stage(std::move(_scoring)),
          geom_trans(_data, protein, _placement) {};
    void prepare(batch<static_molecule>& batch) {
      trace_id = batch.trace_id;
      trace_event("batch_received");
      const knobs& configuration  = (*this->data).configuration;
      batch_ligands               = batch.num_ligands;
      batch_atoms                 = batch.batch_max_atoms;
      num_generations             = static_cast<int>(configuration.num_generations);
      this->data->bind_batch(batch);

      const auto seed =
          configuration.seed.has_value()
              ? configuration.seed.value()
              : static_cast<size_t>(std::chrono::high_resolution_clock::now().time_since_epoch().count());
      random_seed = seed;

      load_num_rotamers<queue_t>(batch, this->data);

      geom_trans.prepare(batch);
      score_stage.prepare(batch);

      auto batch_view = this->data->device_view().batch_info();
      auto genetic_view = this->data->device_view().genetic();
      auto scores_view = this->data->device_view().scores();
      auto best_view = this->data->device_view().best();
      const auto& conf = this->data->configuration;
      kernel = std::make_unique<genetic_kernel<queue_t>>(
          batch_ligands,
          static_cast<int>(conf.population_number),
          num_generations,
          static_cast<int>(conf.tournament_length),
          conf.mutation_prob,
          conf.max_translation_half_width.value_or(fp_type{0}),
          random_seed,
          genetic_view.chromosomes().data(),
          genetic_view.next_chromosomes().data(),
          batch_view.num_rotamers().data(),
          scores_view.scores().data(),
          best_view.scores().data(),
          best_view.chromosomes().data(),
          this->data->get_queue());
      this->data->copy_host2device();
      trace_event("input_copies_submitted");
    };
    void operator()() {
      auto genetic_view = this->data->device_view().genetic();
      chromosome* current_population = genetic_view.chromosomes().data();
      chromosome* next_population = genetic_view.next_chromosomes().data();

      assert(kernel && "Kernel method not yet prepared");
      kernel->set_population_buffers(current_population, next_population);
      geom_trans.set_chromosomes_buffer(current_population);
      trace_event("compute_enqueue_begin");
      kernel->initialize();
      for (int generation = 0; generation < num_generations; ++generation) {
        geom_trans();
        score_stage();
        (*kernel)();
        if (generation + 1 < num_generations) {
          std::swap(current_population, next_population);
          kernel->set_population_buffers(current_population, next_population);
          geom_trans.set_chromosomes_buffer(current_population);
        }
      }
      kernel->set_population_buffers(current_population, next_population);
      kernel->finalize();
      trace_event("compute_enqueue_end");
    };

    static std::size_t get_shared_ligand_mem(const int max_atoms, const knobs conf) {
      const int chromosomes_per_ligand = std::max(1, static_cast<int>(conf.population_number));
      std::size_t mem{0};
      mem += sizeof(int);                                              // num_atoms
      mem += sizeof(int);                                              // num_rotamers
      mem += sizeof(chromosome) * chromosomes_per_ligand;              // chromosomes
      mem += sizeof(fp_type) * chromosomes_per_ligand;                 // scores
      mem += 3 * sizeof(fp_type) * max_atoms;                          // coords
      mem += 3 * sizeof(fp_type) * max_atoms * chromosomes_per_ligand; // coord data
      return mem;
    }

    static std::size_t get_private_ligand_mem(const int max_atoms, const knobs conf) {
      std::size_t mem{0};
      mem += sizeof(chromosome) * std::max(1, static_cast<int>(conf.population_number)); // next population
      mem += sizeof(chromosome);                                                         // best chromosomes
      mem += sizeof(fp_type);                                                            // best scores
      mem += scoring_stage::get_private_ligand_mem(max_atoms, conf);
      mem += geometry_stage::get_private_ligand_mem(max_atoms, conf);
      return mem;
    }

    static std::size_t get_ligand_mem(const int max_atoms, const knobs conf) {
      return get_shared_ligand_mem(max_atoms, conf) + get_private_ligand_mem(max_atoms, conf);
    }

  private:
    std::size_t trace_id = 0;
    scoring_stage score_stage;
    geometry_stage geom_trans;
    std::unique_ptr<genetic_kernel<queue_t>> kernel;

    int batch_ligands;
    int batch_atoms;
    int num_generations;
    size_t random_seed;
    void trace_event(const char* event) const {
      if (trace_id == 0)
        return;
      const auto timestamp_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                    std::chrono::steady_clock::now().time_since_epoch())
                                    .count();
      info("Genetic: event=", event, " batch_id=", trace_id, " t_ns=", timestamp_ns);
    }

    void teardown_impl(batch<static_molecule>& batch) {
      assert(batch.num_ligands == batch_ligands && "Genetic algorithm received different batch for teardown");

      // TODO check if the copy can be changed with a swap
      // auto& population_b = (*this->data).template get<buffer_data_type::CHROMOSOMES>();
      // population_b.copy_device2device(best_chromosomes);
      // geom_trans();
      // score_stage();
      // geom_trans.teardown(batch);
      // score_stage.teardown(batch);

      trace_event("copyback_begin");
      this->data->copy_device2host_best();
      (*this->data).get_queue()->synchronize();
      auto best_view = this->data->host_view().best();
      trace_event("compute_and_copyback_complete");

      for (int index{0}; index < batch_ligands; ++index) {
        auto& ligand = *batch.molecules[index];
        geom_ligand geom{ligand};
        const int num_rotamers = static_cast<int>(ligand.num_rotamers());
        apply<cpu_vectorization::AUTO>(ligand.x(),
                                       ligand.y(),
                                       ligand.z(),
                                       best_view.chromosomes()[index],
                                       ligand.num_atoms(),
                                       num_rotamers,
                                       geom.fragments_masks(),
                                       geom.fragmets_starts(),
                                       geom.fragments_stops());
        ligand.properties.assign(property_type::SCORE, std::to_string(best_view.scores()[index]));
      }
    }
  }; // namespace mudock
#endif
} // namespace mudock
