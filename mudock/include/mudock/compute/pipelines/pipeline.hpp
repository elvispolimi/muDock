#pragma once

#include <memory>
#include <mudock/chem/autodock_grid.hpp>
#include <mudock/compute/ligand_placement.hpp>
#include <utility>

namespace mudock {
  struct pipeline {
    pipeline(std::shared_ptr<autodock_grid> grid, ligand_placement placement = {})
        : grid(std::move(grid)), placement(placement) {}

  protected:
    std::shared_ptr<autodock_grid> grid;
    ligand_placement placement;
  };
} // namespace mudock
