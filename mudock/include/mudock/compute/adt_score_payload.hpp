#pragma once

#include <mudock/chem/autodock_payload.hpp>
#include <mudock/compute/ligand_payload_registry.hpp>
#include <stdexcept>

namespace mudock {
  inline void register_autodock_payload(ligand_payload_registry& registry) {
    registry.add<autodock_payload>(
        [](const static_molecule& molecule, const input_metadata& metadata) {
          if (!metadata.pdbqt)
            throw std::invalid_argument("AutoDock scoring requires PDBQT input metadata");
          if (metadata.pdbqt->atom_types.size() != static_cast<std::size_t>(molecule.num_atoms()))
            throw std::invalid_argument("PDBQT atom metadata does not match the parsed molecule");

          autodock_payload payload;
          payload.atom_types.reserve(metadata.pdbqt->atom_types.size());
          for (const auto& token : metadata.pdbqt->atom_types)
            payload.atom_types.push_back(parse_autodock_type(token));
          payload.torsdof = metadata.pdbqt->torsdof;
          return payload;
        },
        true);
  }
} // namespace mudock
