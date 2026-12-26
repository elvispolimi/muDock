#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <mudock/compute/bucket_size.hpp>
#include <mudock/compute/ligand_payload_registry.hpp>
#include <mudock/compute/pipelines/pipeline.hpp>
#include <mudock/compute/stages/adt_score.hpp>
#include <mudock/compute/stages/genetic.hpp>
#include <mudock/compute/stages/geometric_transform.hpp>
#include <mudock/cpp_implementation/chromosome.hpp>
#include <mudock/data_formats/genetic_soa.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/molecule.hpp>
#include <utility>

namespace mudock {
  template<typename scoring_t>
  struct genetic_pipeline_data: GeneticData<typename scoring_t::data_layout> {
    using base_type = GeneticData<typename scoring_t::data_layout>;
    using base_type::base_type;

    template<typename Batch>
    static auto batch_sizes(const Batch& batch, const knobs& conf) {
      std::array<typename base_type::size_type, base_type::blocksNumber> sizes{};
      std::size_t index = 0;
      const int ligands = batch.num_ligands;
      const int atoms = batch.batch_max_atoms;
      const int poses = std::max(1, static_cast<int>(conf.population_number));
      const int total_atoms = ligands * atoms;
      const auto geometry_sizes = geometric::batch_sizes(batch, conf);
      const auto scoring_sizes = scoring_t::batch_sizes(batch, conf);
      static_assert(6 + geometry_sizes.size() + scoring_sizes.size() == sizes.size());

      sizes[index++] = total_atoms;
      sizes[index++] = total_atoms * poses;
      sizes[index++] = ligands;
      sizes[index++] = ligands * poses;
      sizes[index++] = ligands * poses;
      sizes[index++] = ligands;
      std::copy(geometry_sizes.begin(), geometry_sizes.end(), sizes.begin() + index);
      index += geometry_sizes.size();
      std::copy(scoring_sizes.begin(), scoring_sizes.end(), sizes.begin() + index);
      return sizes;
    }
  };

  template<typename scoring_t>
  struct genetic_scoring_pipeline: pipeline {
    using pipeline_data_layouts = genetic_pipeline_data<scoring_t>;

    explicit genetic_scoring_pipeline(ligand_placement placement_config = {})
        : pipeline(placement_config) {}

    static void register_ligand_payloads(ligand_payload_registry& registry) {
      scoring_t::register_ligand_payloads(registry);
    }

    template<typename queue_type>
    auto get_pipeline(const knobs& conf,
                      const int id,
                      const device_type dev_type,
                      std::shared_ptr<const dynamic_molecule> protein,
                      const std::size_t capacity_bytes = 1000000000) {
      using buffer_type = soa_buffer<pipeline_data_layouts, queue_type>;
      using genetic_stage = genetic<queue_type, scoring_t, buffer_type>;
      using scoring_stage = typename scoring_t::template stage<buffer_type, false>;
      auto data = std::make_shared<buffer_type>(
          std::make_shared<queue_type>(id, dev_type), conf, capacity_bytes);
      auto scoring = scoring_stage(data,
                                   protein,
                                   ligand_placement{ligand_placement_mode::preserve, std::nullopt});
      return genetic_stage(data,
                           scoring.get_grid_center(),
                           std::move(scoring),
                           placement);
    }

    template<typename queue_type>
    static int get_batch_size(const int atoms,
                              const knobs& conf,
                              const std::size_t max_mem = 1000000000) {
      using genetic_stage = genetic<queue_type, scoring_t, soa_buffer<pipeline_data_layouts, queue_type>>;
      const std::size_t mem_per_ligand =
          static_cast<std::size_t>(genetic_stage::get_ligand_mem(atoms, conf));
      const std::size_t max_bucket_size = std::max<std::size_t>(1, max_mem / mem_per_ligand);
      stage_bucket_trace("PIPELINE(",
                         genetic_stage::stage_name,
                         ") pre-resolve for ",
                         atoms,
                         " atoms: mem_budget=",
                         max_mem,
                         " B, mem_per_ligand=",
                         mem_per_ligand,
                         " B, max_bucket_size=",
                         max_bucket_size,
                         ", estimated_worker_batch_bytes=",
                         max_bucket_size * mem_per_ligand);
      return resolve_stage_bucket_size(genetic_stage::stage_name, atoms, max_bucket_size, mem_per_ligand);
    }
  };

  using genetic_adt_pipeline = genetic_scoring_pipeline<adt_score>;
} // namespace mudock
