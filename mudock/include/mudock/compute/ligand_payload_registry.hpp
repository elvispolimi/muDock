#pragma once

#include <functional>
#include <mudock/format/input_metadata.hpp>
#include <mudock/molecule.hpp>
#include <utility>
#include <vector>

namespace mudock {
  class ligand_payload_registry {
    std::vector<std::function<void(static_molecule&, const input_metadata&)>> builders;
    bool needs_input_metadata = false;

  public:
    template<class Payload, class Builder>
    void add(Builder builder, const bool requires_metadata) {
      builders.emplace_back([builder = std::move(builder)](static_molecule& molecule,
                                                            const input_metadata& metadata) {
        molecule.set_payload<Payload>(builder(molecule, metadata));
      });
      needs_input_metadata = needs_input_metadata || requires_metadata;
    }

    [[nodiscard]] bool requires_input_metadata() const { return needs_input_metadata; }

    void build(static_molecule& molecule, const input_metadata& metadata) const {
      for (const auto& builder : builders) builder(molecule, metadata);
    }
  };
} // namespace mudock
