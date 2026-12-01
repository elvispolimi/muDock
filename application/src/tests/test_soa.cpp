#include <array>
#include <cstddef>
#include <iostream>
#include <memory>
#include <mudock/cpp_implementation/queue_cpp.hpp>
#include <mudock/data_formats/genetic_soa.hpp>
#include <mudock/data_formats/geometric_soa.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/soa_template/soa_layout.hpp>
#include <stdexcept>
#include <vector>

GENERATE_SOA_LAYOUT(SoATest, SOA_COLUMN(int, x), SOA_COLUMN(double, z));

namespace mudock {
  GENERATE_SOA_LAYOUT(TestScoringPayload, SOA_COLUMN(int, values))
  GENERATE_SOA_BLOCKS(TestScoringData, SOA_BLOCK(payload, TestScoringPayload))
}

int main() {
  constexpr SoATest<>::size_type elements = 4;
  std::vector<std::byte> buffer(SoATest<>::computeDataSize(elements));

  SoATest<> soa(buffer.data(), elements);
  SoATest<>::View view{soa};
  for (SoATest<>::size_type index = 0; index < elements; ++index)
    {
      view.x()[index] = index;
      view.z()[index] = index * 2.0;
    }

  for (SoATest<>::size_type index = 0; index < view.metadata().size(); ++index)
    {
      std::cout << view.x(index) << '\n';
      std::cout << view.z(index) << '\n';
    }

  auto queue = std::make_shared<mudock::queue_cpp>(0, mudock::device_type::CPU);
  mudock::soa_buffer<SoATest<>, mudock::queue_cpp> slab{queue};
  slab.reserve(SoATest<>::computeDataSize(8));
  slab.bind(4);
  auto* const host_base = slab.host_pointer();
  if (host_base != slab.dev_pointer())
    throw std::runtime_error("CPU SOA device view did not alias host storage");

  slab.bind(8);
  if (host_base != slab.host_pointer() || host_base != slab.dev_pointer())
    throw std::runtime_error("SOA storage moved while reusing reserved capacity");

  bool rejected_oversized_batch = false;
  try {
    slab.bind(32);
  } catch (const std::length_error&) {
    rejected_oversized_batch = true;
  }
  if (!rejected_oversized_batch)
    throw std::runtime_error("SOA buffer accepted a batch larger than its reserved capacity");

  using generic_genetic_data = mudock::GeneticData<mudock::GeometryData, mudock::TestScoringData>;
  constexpr std::array<mudock::soa::size_type, generic_genetic_data::blocksNumber> block_sizes{
      1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<std::byte> generic_storage(generic_genetic_data::computeDataSize(block_sizes));
  generic_genetic_data generic_layout(generic_storage.data(), block_sizes);
  auto generic_score_view =
      mudock::TestScoringPayload<>::View{generic_layout.scoring_data().payload()};
  generic_score_view.values()[0] = 17;
  if (generic_score_view.values()[0] != 17)
    throw std::runtime_error("Genetic SOA did not compose the selected scoring layout");
}
