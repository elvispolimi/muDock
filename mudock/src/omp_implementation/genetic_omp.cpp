#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <mudock/compute/stages/kernels/genetic_kernel.hpp>
#include <mudock/omp_implementation/queue_omp.hpp>

namespace mudock {
  namespace {
    std::atomic<std::uint64_t> omp_generation_seed{0};

#pragma omp declare target
    std::uint64_t random_next(std::uint64_t& state) {
      state ^= state >> 12;
      state ^= state << 25;
      state ^= state >> 27;
      return state * UINT64_C(2685821657736338717);
    }

    fp_type random_unit(std::uint64_t& state) {
      return static_cast<fp_type>(random_next(state) >> 11) * static_cast<fp_type>(1.0 / 9007199254740992.0);
    }

    int random_index(std::uint64_t& state, const int limit) {
      return static_cast<int>(random_next(state) % static_cast<std::uint64_t>(limit));
    }

    void clamp_translation(chromosome& genes, const fp_type half_width) {
      for (int i = 0; i < 3; ++i) {
        genes[i] = genes[i] < -half_width ? -half_width : (genes[i] > half_width ? half_width : genes[i]);
      }
    }
#pragma omp end declare target

    void genetic_initialize_target(const int device_id,
                                   const int ligand_count,
                                   const int population_size,
                                   const std::uint64_t seed,
                                   const fp_type half_width,
                                   chromosome* __restrict__ population,
                                   const int* __restrict__ rotamers,
                                   fp_type* __restrict__ scores) {
      const int jobs = ligand_count * population_size;
#pragma omp target teams distribute parallel for device(device_id) is_device_ptr(population, rotamers, scores)
      for (int job = 0; job < jobs; ++job) {
        const int ligand    = job / population_size;
        std::uint64_t state = (seed + static_cast<std::uint64_t>(job) + UINT64_C(0x9e3779b97f4a7c15)) | 1;
        chromosome& genes   = population[job];
        scores[job]         = std::numeric_limits<fp_type>::infinity();
        for (int i = 0; i < 3; ++i)
          genes[i] = (random_unit(state) * fp_type{90} - fp_type{45}) * static_cast<fp_type>(0.2);
        if (half_width > fp_type{0})
          clamp_translation(genes, half_width);
        for (int i = 3; i < 6 + rotamers[ligand]; ++i)
          genes[i] = (random_unit(state) * fp_type{90} - fp_type{45}) * fp_type{4};
      }
    }

#pragma omp declare target
    int tournament(std::uint64_t& state,
                   const int size,
                   const int length,
                   const fp_type* __restrict__ scores) {
      int best = random_index(state, size);
      for (int i = 0; i < length; ++i) {
        const int candidate = random_index(state, size);
        if (scores[candidate] < scores[best])
          best = candidate;
      }
      return best;
    }
#pragma omp end declare target

    void genetic_iterate_target(const int device_id,
                                const int ligand_count,
                                const int population_size,
                                const int tournament_length,
                                const fp_type mutation_probability,
                                const std::uint64_t seed,
                                const fp_type half_width,
                                const int* __restrict__ rotamers,
                                const chromosome* __restrict__ population,
                                chromosome* __restrict__ next_population,
                                const fp_type* __restrict__ scores) {
      const int jobs = ligand_count * population_size;
#pragma omp target teams distribute parallel for device(device_id) \
    is_device_ptr(rotamers, population, next_population, scores)
      for (int job = 0; job < jobs; ++job) {
        const int ligand      = job / population_size;
        const int genes_count = 6 + rotamers[ligand];
        std::uint64_t state   = (seed + static_cast<std::uint64_t>(job) + UINT64_C(0xd1b54a32d192ed03)) | 1;
        const fp_type* __restrict__ ligand_scores = scores + ligand * population_size;
        const chromosome* __restrict__ parents    = population + ligand * population_size;
        chromosome& child            = next_population[job];
        const int first              = tournament(state, population_size, tournament_length, ligand_scores);
        const int second             = tournament(state, population_size, tournament_length, ligand_scores);
        const int split              = random_index(state, genes_count);
        for (int gene = 0; gene < genes_count; ++gene)
          child[gene] = gene < split ? parents[first][gene] : parents[second][gene];
        for (int gene = 0; gene < 3; ++gene)
          if (random_unit(state) < mutation_probability)
            child[gene] += (random_unit(state) * fp_type{20} - fp_type{10}) * static_cast<fp_type>(0.2);
        if (half_width > fp_type{0})
          clamp_translation(child, half_width);
        for (int gene = 3; gene < genes_count; ++gene)
          if (random_unit(state) < mutation_probability)
            child[gene] += (random_unit(state) * fp_type{20} - fp_type{10}) * fp_type{4};
      }
    }
    void genetic_finalize_target(const int device_id,
                                 const int ligand_count,
                                 const int population_size,
                                 const int* __restrict__ rotamers,
                                 const chromosome* __restrict__ population,
                                 const fp_type* __restrict__ scores,
                                 fp_type* __restrict__ best_scores,
                                 chromosome* __restrict__ best_chromosomes) {
#pragma omp target teams distribute parallel for device(device_id) \
    is_device_ptr(rotamers, population, scores, best_scores, best_chromosomes)
      for (int ligand = 0; ligand < ligand_count; ++ligand) {
        const fp_type* ligand_scores = scores + ligand * population_size;
        int best                     = 0;
        for (int i = 1; i < population_size; ++i)
          if (ligand_scores[i] < ligand_scores[best])
            best = i;
        best_scores[ligand] = ligand_scores[best];
        for (int gene = 0; gene < 6 + rotamers[ligand]; ++gene)
          best_chromosomes[ligand][gene] = population[ligand * population_size + best][gene];
      }
    }
  } // namespace

  template<>
  void genetic_kernel<queue_omp>::initialize() {
    q->invoke_kernel<initialize_region_name>(genetic_initialize_target,
                                             q->get_id(),
                                             batch_ligands,
                                             population_number,
                                             static_cast<std::uint64_t>(seed),
                                             max_translation_half_width,
                                             population,
                                             num_rotamers_b,
                                             scores_b);
  }

  template<>
  void genetic_kernel<queue_omp>::operator()() {
    const auto invocation_seed =
        static_cast<std::uint64_t>(seed) + omp_generation_seed.fetch_add(1, std::memory_order_relaxed);
    q->invoke_kernel<iterate_region_name>(genetic_iterate_target,
                                          q->get_id(),
                                          batch_ligands,
                                          population_number,
                                          tournament_length,
                                          mutation_prob,
                                          invocation_seed,
                                          max_translation_half_width,
                                          num_rotamers_b,
                                          population,
                                          next_population,
                                          scores_b);
  }

  template<>
  void genetic_kernel<queue_omp>::finalize() {
    q->invoke_kernel<finalize_region_name>(genetic_finalize_target,
                                           q->get_id(),
                                           batch_ligands,
                                           population_number,
                                           num_rotamers_b,
                                           population,
                                           scores_b,
                                           best_scores_b,
                                           best_chromosomes_b);
  }
} // namespace mudock
