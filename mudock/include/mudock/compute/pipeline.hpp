#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <mudock/compute/adt_score.hpp>
#include <mudock/compute/bucket_size.hpp>
#include <mudock/compute/genetic.hpp>
#include <mudock/compute/geometric_transform.hpp>
#include <mudock/compute/ligand_placement.hpp>
#include <mudock/data_formats/genetic_soa.hpp>
#include <mudock/data_formats/protein_soa.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/molecule.hpp>
#include <utility>

namespace mudock {

  struct pipeline {
    pipeline(std::shared_ptr<dynamic_molecule> protein, ligand_placement placement = {})
        : protein(std::move(protein)), placement(placement) {}

  protected:
    std::shared_ptr<dynamic_molecule> protein;
    ligand_placement placement;
  };

  template<typename scoring_t>
  struct scoring_pipeline_data: ScoringData<typename scoring_t::data_layout_type> {
    using base_type = ScoringData<typename scoring_t::data_layout_type>;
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

  using geometric_pipeline_soa =
      GeometricPipelineData<Coordinates<>, BatchInfo<>, Genetic<>, GeometryData<>>;

  struct geometric_pipeline_data: geometric_pipeline_soa {
    using base_type = geometric_pipeline_soa;
    using base_type::base_type;

    template<typename Batch>
    static auto batch_sizes(const Batch& batch, const knobs& conf) {
      std::array<typename base_type::size_type, base_type::blocksNumber> sizes{};
      const int ligands = batch.num_ligands;
      const int atoms = batch.batch_max_atoms;
      const int poses = std::max(1, static_cast<int>(conf.population_number));
      const auto geometry_sizes = geometric::batch_sizes(batch, conf);
      static_assert(4 + geometry_sizes.size() == sizes.size());

      sizes[0] = ligands * atoms;
      sizes[1] = ligands * atoms * poses;
      sizes[2] = ligands;
      sizes[3] = ligands * poses;
      std::copy(geometry_sizes.begin(), geometry_sizes.end(), sizes.begin() + 4);
      return sizes;
    }
  };

  template<typename scoring_t>
  struct scoring_pipeline: pipeline {
    using pipeline::pipeline;
    using pipeline_data_layouts = scoring_pipeline_data<scoring_t>;

    scoring_pipeline(std::shared_ptr<dynamic_molecule> protein_ptr,
                     ligand_placement placement_config = {})
        : pipeline(std::move(protein_ptr), placement_config) {}

    template<typename queue_type>
    auto get_pipeline(const knobs& conf,
                      const int id,
                      const device_type dev_type,
                      const std::size_t capacity_bytes = 1000000000) {
      using buffer_type = soa_buffer<pipeline_data_layouts, queue_type>;
      using scoring_stage = typename scoring_t::template stage<buffer_type>;
      return scoring_stage(
          std::make_shared<buffer_type>(std::make_shared<queue_type>(id, dev_type),
                                        conf,
                                        capacity_bytes),
          *protein,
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
      return resolve_stage_bucket_size(scoring_stage::stage_name,
                                       atoms,
                                       max_bucket_size,
                                       mem_per_ligand);
    }
  };

  template<typename geometry_t, typename scoring_t>
  struct genetic_pipeline_data:
      GeneticData<typename geometry_t::data_layout_type, typename scoring_t::data_layout_type> {
    using base_type = GeneticData<typename geometry_t::data_layout_type,
                                  typename scoring_t::data_layout_type>;
    using base_type::base_type;

    template<typename Batch>
    static auto batch_sizes(const Batch& batch, const knobs& conf) {
      std::array<typename base_type::size_type, base_type::blocksNumber> sizes{};
      std::size_t index = 0;
      const int ligands = batch.num_ligands;
      const int atoms = batch.batch_max_atoms;
      const int poses = std::max(1, static_cast<int>(conf.population_number));
      const int total_atoms = ligands * atoms;
      const auto geometry_sizes = geometry_t::batch_sizes(batch, conf);
      const auto scoring_sizes = scoring_t::batch_sizes(batch, conf);
      static_assert(6 + geometry_sizes.size() + scoring_sizes.size() == sizes.size());

      sizes[index++] = total_atoms;
      sizes[index++] = total_atoms * poses;
      sizes[index++] = ligands;
      sizes[index++] = ligands * poses;
      sizes[index++] = ligands * poses;
      sizes[index++] = ligands;
      for (const auto size: geometry_sizes)
        sizes[index++] = size;
      for (const auto size: scoring_sizes)
        sizes[index++] = size;
      return sizes;
    }
  };

  template<typename scoring_t, typename geometry_t>
  struct genetic_scoring_pipeline: pipeline {
    using pipeline::pipeline;
    using pipeline_data_layouts = genetic_pipeline_data<geometry_t, scoring_t>;

    genetic_scoring_pipeline(std::shared_ptr<dynamic_molecule> protein_ptr,
                             ligand_placement placement_config = {})
        : pipeline(std::move(protein_ptr), placement_config) {}

    template<typename queue_type>
    auto get_pipeline(const knobs& conf,
                      const int id,
                      const device_type dev_type,
                      const std::size_t capacity_bytes = 1000000000) {
      using buffer_type = soa_buffer<pipeline_data_layouts, queue_type>;
      using genetic_stage = genetic<queue_type, scoring_t, geometry_t, buffer_type>;
      using scoring_stage = typename scoring_t::template stage<buffer_type, false>;
      auto data = std::make_shared<buffer_type>(
          std::make_shared<queue_type>(id, dev_type), conf, capacity_bytes);
      return genetic_stage(
          data,
          *protein,
          scoring_stage(data,
                        *protein,
                        ligand_placement{ligand_placement_mode::preserve, std::nullopt}),
          placement);
    }

    template<typename queue_type>
    static int get_batch_size(const int atoms,
                              const knobs& conf,
                              const std::size_t max_mem = 1000000000) {
      using genetic_stage = genetic<queue_type,
                                    scoring_t,
                                    geometry_t,
                                    soa_buffer<pipeline_data_layouts, queue_type>>;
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
      return resolve_stage_bucket_size(genetic_stage::stage_name,
                                       atoms,
                                       max_bucket_size,
                                       mem_per_ligand);
    }
  };

  struct geometric_pipeline: pipeline {
    using pipeline::pipeline;
    using pipeline_data_layouts = geometric_pipeline_data;

    geometric_pipeline(std::shared_ptr<dynamic_molecule> protein_ptr,
                       ligand_placement placement_config = {})
        : pipeline(std::move(protein_ptr), placement_config) {}

    template<typename queue_type>
    auto get_pipeline(const knobs& conf,
                      const int id,
                      const device_type device,
                      const std::size_t capacity_bytes = 1000000000) {
      using geometric_stage = typename geometric::template stage<
          soa_buffer<pipeline_data_layouts, queue_type>, true>;
      return geometric_stage(
          std::make_shared<soa_buffer<pipeline_data_layouts, queue_type>>(
              std::make_shared<queue_type>(id, device), conf, capacity_bytes),
          *protein,
          placement);
    }

    template<typename queue_type>
    static int get_batch_size(const int atoms,
                              const knobs& conf,
                              const std::size_t max_mem = 1000000000) {
      using geometric_stage = typename geometric::template stage<
          soa_buffer<pipeline_data_layouts, queue_type>, true>;
      const auto bytes_per_ligand = geometric_stage::get_ligand_mem(atoms, conf);
      const auto chromosome_bytes =
          2 * sizeof(chromosome) * std::max(1, static_cast<int>(conf.population_number));
      const auto total_bytes_per_ligand = bytes_per_ligand + chromosome_bytes;
      const auto max_bucket_size = std::max<std::size_t>(1, max_mem / total_bytes_per_ligand);
      return resolve_stage_bucket_size("GEOMETRIC",
                                       atoms,
                                       max_bucket_size,
                                       total_bytes_per_ligand);
    }
  };

  using adt_score_pipeline = scoring_pipeline<adt_score>;
  using genetic_adt_pipeline = genetic_scoring_pipeline<adt_score, geometric>;

}  // namespace mudock
