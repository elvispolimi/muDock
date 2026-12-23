#pragma once

#include <mudock/chem/autodock_types.hpp>
#include <vector>

namespace mudock {
  struct autodock_payload {
    std::vector<autodock_ff> atom_types;
    int torsdof = 0;
  };
} // namespace mudock
