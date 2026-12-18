#pragma once

#include <cstddef>
#include <memory>
#include <mudock/compute/queue.hpp>
#include <mudock/cpp_implementation/chromosome.hpp>

namespace mudock {
  template<typename queue_type>
    requires std::derived_from<queue_type, queue>
  struct genetic_kernel {
    static constexpr char finalize_region_name[]   = "genetic_finalize";
    static constexpr char iterate_region_name[]    = "genetic_iterate";
    static constexpr char initialize_region_name[] = "genetic_initialize";

    genetic_kernel(const int batch_ligands_,
                   const int population_number_,
                   const int num_generations_,
                   const int tournament_length_,
                   const fp_type mutation_prob_,
                   const fp_type max_translation_half_width_,
                   const std::size_t seed_,
                   chromosome* population_,
                   chromosome* next_population_,
                   int* num_rotamers_b_,
                   fp_type* scores_b_,
                   fp_type* best_scores_b_,
                   chromosome* best_chromosomes_b_,
                   std::shared_ptr<queue_type> q_)
        : batch_ligands(batch_ligands_),
          population_number(population_number_),
          num_generations(num_generations_),
          tournament_length(tournament_length_),
          mutation_prob(mutation_prob_),
          max_translation_half_width(max_translation_half_width_),
          population(population_),
          next_population(next_population_),
          num_rotamers_b(num_rotamers_b_),
          scores_b(scores_b_),
          best_scores_b(best_scores_b_),
          best_chromosomes_b(best_chromosomes_b_),
          seed(seed_),
          q(std::move(q_)) {}

    genetic_kernel() = default;

    void operator()();
    void initialize();
    void finalize();

    void set_population_buffers(chromosome* population_, chromosome* next_population_) {
      population = population_;
      next_population = next_population_;
    }

  private:
    int batch_ligands = 0;
    int population_number = 0;
    int num_generations = 0;
    int tournament_length = 0;
    fp_type mutation_prob{};
    fp_type max_translation_half_width{};
    chromosome* population = nullptr;
    chromosome* next_population = nullptr;
    int* num_rotamers_b = nullptr;
    fp_type* scores_b = nullptr;
    fp_type* best_scores_b = nullptr;
    chromosome* best_chromosomes_b = nullptr;
    std::size_t seed = 0;
    std::shared_ptr<queue_type> q;
  };
} // namespace mudock
