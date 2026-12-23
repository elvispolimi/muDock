#pragma once

#include <optional>
#include <string>
#include <vector>

namespace mudock {
  struct pdbqt_input_metadata {
    std::vector<std::string> atom_types;
    int torsdof = -1;
  };

  struct input_metadata {
    std::optional<pdbqt_input_metadata> pdbqt;
  };
} // namespace mudock
