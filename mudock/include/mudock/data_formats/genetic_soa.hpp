#pragma once

#include <mudock/cpp_implementation/chromosome.hpp>
#include <mudock/data_formats/batch_soa.hpp>
#include <mudock/data_formats/coordinates_soa.hpp>
#include <mudock/soa_template/soa_blocks.hpp>
#include <mudock/soa_template/soa_layout.hpp>
#include <mudock/type_alias.hpp>

namespace mudock {

  GENERATE_SOA_LAYOUT(Genetic,
                      SOA_COLUMN(chromosome, chromosomes),
                      SOA_COLUMN(chromosome, next_chromosomes))

  GENERATE_SOA_LAYOUT(Scores,
                      SOA_COLUMN(fp_type, scores))

  GENERATE_SOA_LAYOUT(Best,
                      SOA_COLUMN(chromosome, chromosomes),
                      SOA_COLUMN(fp_type, scores))

  // These layouts take geometry/scoring layout templates; alignment parameters are added by the macro.
  GENERATE_SOA_BLOCKS_TEMPLATE(
      GeneticData,
      (template <std::size_t, bool> class GeometryLayout,
       template <std::size_t, bool> class ScoringLayout),
      (GeometryLayout, ScoringLayout),
      (GeometryLayout, ScoringLayout),
      SOA_BLOCK(coordinates, Coordinates),
      SOA_BLOCK(scoring_coordinates, Coordinates),
      SOA_BLOCK(batch_info, BatchInfo),
      SOA_BLOCK(genetic, Genetic),
      SOA_BLOCK(scores, Scores),
      SOA_BLOCK(best, Best),
      SOA_BLOCK(geometry, GeometryLayout),
      SOA_BLOCK(scoring_data, ScoringLayout))

  GENERATE_SOA_BLOCKS_TEMPLATE(
      ScoringData,
      (template <std::size_t, bool> class ScoringLayout),
      (ScoringLayout),
      (ScoringLayout),
      SOA_BLOCK(scoring_coordinates, Coordinates),
      SOA_BLOCK(batch_info, BatchInfo),
      SOA_BLOCK(scores, Scores),
      SOA_BLOCK(scoring_data, ScoringLayout))

}
