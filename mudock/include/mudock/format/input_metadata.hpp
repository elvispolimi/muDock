#pragma once

#include <mudock/chem/autodock_types.hpp>
#include <optional>
#include <vector>

namespace mudock {
  struct pdbqt_input_metadata {
    std::vector<autodock_ff> atom_types;
    int torsdof = -1;
  };

  struct input_metadata {
    std::optional<pdbqt_input_metadata> pdbqt;
  };
} // namespace mudock
