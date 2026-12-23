#include <cassert>
#include <cmath>
#include <future>
#include <iomanip>
#include <mudock/compute/adt_score_payload.hpp>
#include <mudock/format/pdbqt.hpp>
#include <mudock/format/reader.hpp>
#include <mudock/format/writer.hpp>
#include <mudock/splitter.hpp>
#include <sstream>
#include <stdexcept>

namespace {
  struct test_ligand_payload {
    int atom_count;
  };

  std::string atom_record(const int serial,
                          const std::string_view name,
                          const double x,
                          const double y,
                          const double z,
                          const double charge,
                          const std::string_view type) {
    std::ostringstream line;
    line << std::left << std::setw(6) << "ATOM" << std::right << std::setw(5) << serial << ' ' << std::left
         << std::setw(4) << name << ' ' << std::setw(3) << "LIG" << " A" << std::right << std::setw(4) << 1
         << "    " << std::fixed << std::setprecision(3) << std::setw(8) << x << std::setw(8) << y
         << std::setw(8) << z << std::setw(6) << 1.0 << std::setw(6) << 0.0 << "    " << std::setw(6)
         << std::setprecision(3) << charge << ' ' << std::setw(2) << type;
    return line.str();
  }
} // namespace

int main() {
  const std::string pdbqt = "REMARK  Name = ethane\n" + atom_record(1, "C1", 0.0, 0.0, 0.0, -0.1, "C") +
                            "\n" + atom_record(2, "C2", 1.5, 0.0, 0.0, 0.1, "C") +
                            "\nROOT\nENDROOT\nBRANCH 1 2\nENDBRANCH 1 2\nTORSDOF 1\n";
  mudock::input_metadata metadata;
  auto molecule =
      mudock::parser_with_input_metadata<mudock::supported_format::PDBQT, mudock::static_molecule>(pdbqt,
                                                                                                   &metadata);
  assert(molecule.num_atoms() == 2);
  assert(!molecule.has_payload<mudock::autodock_payload>());
  assert(molecule.num_bonds() == 1);
  assert(molecule.num_rotamers() == 1);
  assert(molecule.elements(0) == mudock::element::C);
  assert(metadata.pdbqt && metadata.pdbqt->torsdof == 1);
  assert(metadata.pdbqt->atom_types.size() == 2);
  assert(metadata.pdbqt->atom_types.front() == mudock::autodock_ff::C);
  assert(molecule.atom_name(1) == "C2");
  assert(molecule.properties.get(mudock::property_type::NAME) == "ethane");
  assert(std::abs(molecule.x(1) - 1.5F) < 1e-6F);
  assert(std::abs(molecule.charge(0) + 0.1F) < 1e-6F);
  assert(molecule.bonds(0).can_rotate);
  mudock::ligand_payload_registry payload_registry;
  mudock::register_autodock_payload(payload_registry);
  payload_registry.add<test_ligand_payload>(
      [](const mudock::static_molecule& parsed, const mudock::input_metadata&) {
        return test_ligand_payload{parsed.num_atoms()};
      },
      false);
  payload_registry.build(molecule, metadata);
  const auto& autodock_data = molecule.get_payload<mudock::autodock_payload>();
  assert(autodock_data.atom_types.front() == mudock::autodock_ff::C);
  assert(molecule.get_payload<test_ligand_payload>().atom_count == 2);
  mudock::autodock_ligand prepared_ligand{molecule, autodock_data};
  assert(std::abs(molecule.charge(0) + 0.1F) < 1e-6F);
  assert(prepared_ligand.Rii(0) == mudock::get_description(mudock::autodock_ff::C).Rii);
  assert(prepared_ligand.get_Rii().size() == 2);

  bool rejected_missing_payload = false;
  try {
    mudock::static_molecule unprepared;
    (void) unprepared.get_payload<mudock::autodock_payload>();
  } catch (const std::invalid_argument&) { rejected_missing_payload = true; }
  assert(rejected_missing_payload);

  bool rejected_empty = false;
  try {
    (void) mudock::parser<mudock::supported_format::PDBQT, mudock::static_molecule>(std::string_view{});
  } catch (const std::runtime_error&) { rejected_empty = true; }
  assert(rejected_empty);

  const std::string mol2_record = "@<TRIPOS>MOLECULE\nethane\n2 1 0 0 0\nSMALL\nUSER_CHARGES\n"
                                  "@<TRIPOS>ATOM\n1 C1 0.0 0.0 0.0 C.3 1 LIG -0.25\n"
                                  "2 C2 1.5 0.0 0.0 C.3 1 LIG 0.25\n"
                                  "@<TRIPOS>BOND\n1 1 2 1\n";
  const auto mol2_molecule =
      mudock::parser<mudock::supported_format::MOL2, mudock::static_molecule>(mol2_record);
  assert(mol2_molecule.num_atoms() == 2 && mol2_molecule.num_bonds() == 1);
  assert(mol2_molecule.elements(0) == mudock::element::C);
  assert(mol2_molecule.atom_name(0) == "C1");
  assert(std::abs(mol2_molecule.charge(0) + 0.25F) < 1e-6F);
  assert(std::abs(mol2_molecule.charge(1) - 0.25F) < 1e-6F);
  assert(std::abs(mol2_molecule.x(1) - 1.5F) < 1e-6F);

  auto scored_molecule = mol2_molecule;
  scored_molecule.properties.assign(mudock::property_type::SCORE, "-4.25");
  scored_molecule.properties.assign(mudock::property_type::SOURCE_PATH, "ligands.mol2");
  std::stringstream mol2_output;
  mudock::writer<mudock::supported_format::MOL2, mudock::static_molecule>(scored_molecule,
                                                                          mol2_output,
                                                                          "adt");
  assert(mol2_output.str().find("@<TRIPOS>COMMENT") != std::string::npos);
  assert(mol2_output.str().find("SCORING_FUNCTION adt") != std::string::npos);
  assert(mol2_output.str().find("SCORE -4.25") != std::string::npos);
  assert(mol2_output.str().find("SOURCE_PATH ligands.mol2") != std::string::npos);
  const auto mol2_round_trip =
      mudock::parser<mudock::supported_format::MOL2, mudock::static_molecule>(mol2_output.str());
  assert(mol2_round_trip.num_atoms() == scored_molecule.num_atoms());
  assert(mol2_round_trip.num_bonds() == scored_molecule.num_bonds());

  std::stringstream sdf_output;
  mudock::writer<mudock::supported_format::SDF, mudock::static_molecule>(scored_molecule, sdf_output, "adt");
  assert(sdf_output.str().find("<SCORE>") != std::string::npos);
  assert(sdf_output.str().find("-4.25") != std::string::npos);
  assert(sdf_output.str().find("<SCORING_FUNCTION>") != std::string::npos);
  assert(sdf_output.str().find("adt") != std::string::npos);
  assert(sdf_output.str().find("<SOURCE_PATH>") != std::string::npos);
  assert(sdf_output.str().find("ligands.mol2") != std::string::npos);
  mudock::splitter<mudock::sdf> output_sdf_splitter;
  auto output_sdf_records = output_sdf_splitter(sdf_output.str());
  auto output_sdf_tail    = output_sdf_splitter.flush();
  if (!output_sdf_tail.empty())
    output_sdf_records.emplace_back(std::move(output_sdf_tail));
  assert(output_sdf_records.size() == 1);
  const auto sdf_round_trip =
      mudock::parser<mudock::supported_format::SDF, mudock::static_molecule>(output_sdf_records.front());
  assert(sdf_round_trip.num_atoms() == scored_molecule.num_atoms());
  assert(sdf_round_trip.num_bonds() == scored_molecule.num_bonds());
  assert(std::abs(sdf_round_trip.x(1) - scored_molecule.x(1)) < 1e-6F);

  auto pdb_line = atom_record(1, "C1", 2.0, 3.0, 4.0, 0.0, "C");
  pdb_line.replace(76, 2, " C");
  const auto pdb_molecule =
      mudock::parser<mudock::supported_format::PDB, mudock::static_molecule>(pdb_line + "\nEND\n");
  assert(pdb_molecule.num_atoms() == 1 && pdb_molecule.num_bonds() == 0);
  assert(pdb_molecule.elements(0) == mudock::element::C);
  assert(std::abs(pdb_molecule.z(0) - 4.0F) < 1e-6F);

  bool rejected_malformed = false;
  try {
    (void) mudock::parser<mudock::supported_format::PDBQT, mudock::static_molecule>("ATOM      1  BAD");
  } catch (const std::runtime_error&) { rejected_malformed = true; }
  assert(rejected_malformed);

  const std::string sdf_record = "sample\nmuDock\n\n  1  0  0  0  0  0            999 V2000\n"
                                 "    1.0000    2.0000    3.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
                                 "M  END\n$$$$\n";
  mudock::splitter<mudock::sdf> sdf_splitter;
  auto records  = sdf_splitter(sdf_record + sdf_record);
  auto trailing = sdf_splitter.flush();
  if (!trailing.empty())
    records.emplace_back(std::move(trailing));
  assert(records.size() == 2);
  const auto sequential = mudock::parser<mudock::supported_format::SDF, mudock::static_molecule>(records[0]);
  auto parallel         = std::async(std::launch::async, [&] {
    return mudock::parser<mudock::supported_format::SDF, mudock::static_molecule>(records[1]);
  });
  const auto parallel_result = parallel.get();
  assert(sequential.num_atoms() == 1 && sequential.num_bonds() == 0);
  assert(sequential.elements(0) == mudock::element::C);
  assert(std::abs(sequential.x(0) - 1.0F) < 1e-6F);
  assert(parallel_result.num_atoms() == sequential.num_atoms());
  assert(parallel_result.elements(0) == sequential.elements(0));
  assert(std::abs(parallel_result.z(0) - sequential.z(0)) < 1e-6F);

  const mudock::pdbqt splitter;
  assert(splitter.next_molecule_start_index(pdbqt + "REMARK  Name = next\n") != std::string_view::npos);
  assert(splitter.next_molecule_start_index("MODEL 1\n" + pdbqt + "ENDMDL\nMODEL 2\n" + pdbqt) !=
         std::string_view::npos);
  const mudock::pdb pdb_splitter;
  assert(pdb_splitter.next_molecule_start_index("MODEL 1\n" + pdb_line + "\nENDMDL\nMODEL 2\n" + pdb_line) !=
         std::string_view::npos);
}
