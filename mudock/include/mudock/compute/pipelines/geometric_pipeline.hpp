#pragma once

#include <algorithm>
#include <array>
#include <memory>
#include <mudock/compute/bucket_size.hpp>
#include <mudock/compute/pipelines/pipeline.hpp>
#include <mudock/compute/stages/geometric_transform.hpp>
#include <mudock/cpp_implementation/chromosome.hpp>
#include <mudock/data_formats/genetic_soa.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/molecule.hpp>

namespace mudock {
  struct geometric_pipeline_data: GeometricPipelineData<> {
    using base_type = GeometricPipelineData<>;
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

  struct geometric_pipeline: pipeline {
    using pipeline_data_layouts = geometric_pipeline_data;

    geometric_pipeline(point3D placement_center,
                       ligand_placement placement_config = {})
        : pipeline(placement_config), placement_center(placement_center) {}

    template<typename queue_type>
    auto get_pipeline(const knobs& conf,
                      const int id,
                      const device_type device,
                      std::shared_ptr<const dynamic_molecule>,
                      const std::size_t capacity_bytes = 1000000000) {
      using buffer_type = soa_buffer<pipeline_data_layouts, queue_type>;
      using geometric_stage = typename geometric::template stage<buffer_type, true>;
      return geometric_stage(std::make_shared<buffer_type>(std::make_shared<queue_type>(id, device),
                                                           conf,
                                                           capacity_bytes),
                             placement_center,
                             placement);
    }

    template<typename queue_type>
    static int get_batch_size(const int atoms,
                              const knobs& conf,
                              const std::size_t max_mem = 1000000000) {
      using buffer_type = soa_buffer<pipeline_data_layouts, queue_type>;
      using geometric_stage = typename geometric::template stage<buffer_type, true>;
      const auto bytes_per_ligand = geometric_stage::get_ligand_mem(atoms, conf);
      const auto chromosome_bytes =
          2 * sizeof(chromosome) * std::max(1, static_cast<int>(conf.population_number));
      const auto total_bytes_per_ligand = bytes_per_ligand + chromosome_bytes;
      const auto max_bucket_size = std::max<std::size_t>(1, max_mem / total_bytes_per_ligand);
      return resolve_stage_bucket_size("GEOMETRIC", atoms, max_bucket_size, total_bytes_per_ligand);
    }

  protected:
    point3D placement_center;
  };
} // namespace mudock
