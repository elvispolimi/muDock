#pragma once

#include <Geometry/point.h>
#include <GraphMol/Atom.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/RWMol.h>
#include <mudock/molecule.hpp>
#include <stdexcept>
#include <string>

namespace mudock {
  template<class molecule_type>
    requires is_molecule<molecule_type>
  molecule_type from_rdkit_molecule(const RDKit::ROMol& source) {
    if (source.getNumAtoms() == 0) throw std::runtime_error("Molecular record contains no atoms");
    molecule_type molecule;
    molecule.resize(static_cast<int>(source.getNumAtoms()), static_cast<int>(source.getNumBonds()));
    for (unsigned int i = 0; i < source.getNumAtoms(); ++i) {
      const auto* atom = source.getAtomWithIdx(i);
      const auto index = static_cast<int>(i);
      molecule.elements(index) = parse_element_symbol(atom->getSymbol());
      molecule.autodock_type(index) = autodock_ff::C;
      molecule.num_hbond(index) = 0;
      molecule.charge(index) = static_cast<fp_type>(atom->getFormalCharge());
      double partial_charge{};
      if (atom->getPropIfPresent("_TriposPartialCharge", partial_charge))
        molecule.charge(index) = static_cast<fp_type>(partial_charge);
      std::string atom_name;
      if (atom->getPropIfPresent("_TriposAtomName", atom_name)) molecule.atom_name(index) = std::move(atom_name);
      if (source.getNumConformers() > 0) {
        const auto& position = source.getConformer().getAtomPos(i);
        molecule.x(index) = static_cast<fp_type>(position.x);
        molecule.y(index) = static_cast<fp_type>(position.y);
        molecule.z(index) = static_cast<fp_type>(position.z);
      }
      molecule.is_aromatic(index) = atom->getIsAromatic();
      if (const auto* residue = dynamic_cast<const RDKit::AtomPDBResidueInfo*>(atom->getMonomerInfo())) {
        molecule.atom_name(index) = residue->getName();
        molecule.residue_name(index) = residue->getResidueName();
        molecule.residue_id(index) = residue->getResidueNumber();
      }
    }
    int index = 0;
    for (const auto* edge : source.bonds()) {
      auto type = bond_type::SINGLE;
      switch (edge->getBondType()) {
        case RDKit::Bond::DOUBLE: type = bond_type::DOUBLE; break;
        case RDKit::Bond::TRIPLE: type = bond_type::TRIPLE; break;
        case RDKit::Bond::AROMATIC: type = bond_type::AROMATIC; break;
        default: break;
      }
      molecule.bonds(index++) = {static_cast<int>(edge->getBeginAtomIdx()),
                                 static_cast<int>(edge->getEndAtomIdx()),
                                 type,
                                 false};
    }
    molecule.set_prepared_types(false);
    std::string property;
    if (source.getPropIfPresent("_Name", property)) molecule.properties.assign(property_type::NAME, property);
    if (source.getPropIfPresent("SCORE", property)) molecule.properties.assign(property_type::SCORE, property);
    if (source.getPropIfPresent("SOURCE_PATH", property))
      molecule.properties.assign(property_type::SOURCE_PATH, property);
    return molecule;
  }

  template<class molecule_type>
    requires is_molecule<molecule_type>
  RDKit::RWMol to_rdkit_molecule(const molecule_type& molecule) {
    RDKit::RWMol result;
    for (int i = 0; i < molecule.num_atoms(); ++i) {
      auto* atom = new RDKit::Atom(static_cast<unsigned int>(get_description(molecule.elements(i)).number));
      atom->setIsAromatic(molecule.is_aromatic(i) != 0);
      atom->setProp("_TriposAtomName", molecule.atom_name(i));
      atom->setProp("_TriposPartialCharge", static_cast<double>(molecule.charge(i)));
      result.addAtom(atom, true, true);
    }
    for (int i = 0; i < molecule.num_bonds(); ++i) {
      const auto& edge = molecule.bonds(i);
      auto type = RDKit::Bond::SINGLE;
      switch (edge.type) {
        case bond_type::DOUBLE: type = RDKit::Bond::DOUBLE; break;
        case bond_type::TRIPLE: type = RDKit::Bond::TRIPLE; break;
        case bond_type::AROMATIC: type = RDKit::Bond::AROMATIC; break;
        default: break;
      }
      result.addBond(static_cast<unsigned int>(edge.source), static_cast<unsigned int>(edge.dest), type);
    }
    if (molecule.num_atoms() > 0) {
      RDKit::Conformer conformer(static_cast<unsigned int>(molecule.num_atoms()));
      for (int i = 0; i < molecule.num_atoms(); ++i)
        conformer.setAtomPos(static_cast<unsigned int>(i),
                             RDGeom::Point3D{molecule.x(i), molecule.y(i), molecule.z(i)});
      result.addConformer(new RDKit::Conformer(conformer), true);
    }
    const auto& name = molecule.properties.get(property_type::NAME);
    if (name != "N/A") result.setProp("_Name", name);
    const auto& score = molecule.properties.get(property_type::SCORE);
    if (score != "N/A") result.setProp("SCORE", score);
    const auto& source = molecule.properties.get(property_type::SOURCE_PATH);
    if (source != "N/A") result.setProp("SOURCE_PATH", source);
    return result;
  }
} // namespace mudock
