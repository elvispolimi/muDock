#pragma once

#include <memory>
#include <mudock/compute/ligand_placement.hpp>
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
} // namespace mudock
