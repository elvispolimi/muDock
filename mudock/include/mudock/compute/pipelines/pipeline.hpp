#pragma once

#include <mudock/compute/ligand_placement.hpp>

namespace mudock {
  struct pipeline {
    explicit pipeline(ligand_placement placement = {}): placement(placement) {}
  protected:
    ligand_placement placement;
  };
} // namespace mudock
