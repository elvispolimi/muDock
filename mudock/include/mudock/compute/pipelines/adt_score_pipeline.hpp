#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <mudock/compute/bucket_size.hpp>
#include <mudock/compute/ligand_payload_registry.hpp>
#include <mudock/compute/pipelines/pipeline.hpp>
#include <mudock/compute/stages/adt_score.hpp>
#include <mudock/data_formats/genetic_soa.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/molecule.hpp>
#include <utility>

namespace mudock {
  template<typename scoring_t>
  struct scoring_pipeline_data: ScoringData<typename scoring_t::data_layout> {
    using base_type = ScoringData<typename scoring_t::data_layout>;
    using base_type::base_type;

    template<typename Batch>
    static auto batch_sizes(const Batch& batch, const knobs& conf) {
      std::array<typename base_type::size_type, base_type::blocksNumber> sizes{};
      std::size_t index = 0;
      const int ligands = batch.num_ligands;
      const int atoms = batch.batch_max_atoms;
      const int poses = std::max(1, static_cast<int>(conf.population_number));
      const int total_atoms = ligands * atoms;
      const auto scoring_sizes = scoring_t::batch_sizes(batch, conf);
      static_assert(3 + scoring_sizes.size() == sizes.size());

      sizes[index++] = total_atoms * poses;
      sizes[index++] = ligands;
      sizes[index++] = ligands * poses;
      for (const auto size: scoring_sizes)
        sizes[index++] = size;
      return sizes;
    }
  };

  template<typename scoring_t>
  struct scoring_pipeline: pipeline {
    using pipeline_data_layouts = scoring_pipeline_data<scoring_t>;

    explicit scoring_pipeline(ligand_placement placement_config = {}) : pipeline(placement_config) {}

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
      using scoring_stage = typename scoring_t::template stage<buffer_type>;
      return scoring_stage(std::make_shared<buffer_type>(std::make_shared<queue_type>(id, dev_type),
                                                         conf,
                                                         capacity_bytes),
                           protein,
                           placement);
    }

    template<typename queue_type>
    static int get_batch_size(const int atoms,
                              const knobs& conf,
                              const std::size_t max_mem = 1000000000) {
      using scoring_stage = typename scoring_t::template stage<
          soa_buffer<pipeline_data_layouts, queue_type>>;
      const std::size_t mem_per_ligand =
          static_cast<std::size_t>(scoring_stage::get_ligand_mem(atoms, conf));
      const std::size_t max_bucket_size = std::max<std::size_t>(1, max_mem / mem_per_ligand);
      stage_bucket_trace("PIPELINE(",
                         scoring_stage::stage_name,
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
      return resolve_stage_bucket_size(scoring_stage::stage_name, atoms, max_bucket_size, mem_per_ligand);
    }
  };

  using adt_score_pipeline = scoring_pipeline<adt_score>;
} // namespace mudock
