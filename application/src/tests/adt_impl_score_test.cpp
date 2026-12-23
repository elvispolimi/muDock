#include <boost/program_options.hpp>
#include <command_line_args.hpp>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <memory>
#include <mudock/chem/autodock_ligand.hpp>
#include <mudock/chem/autodock_grid.hpp>
#include <mudock/compute/stages/adt_score.hpp>
#include <mudock/compute/manager.hpp>
#include <mudock/compute/pipelines/adt_score_pipeline.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/format/reader.hpp>
#include <tests/autogrid.hpp>
#include <mudock/knobs.hpp>
#include <mudock/log.hpp>
#include <mudock/mudock.hpp>
#include <mudock/type_alias.hpp>
#include <mudock/utils.hpp>
#include <sstream>
#include <string>
#include <utility>

int main(int argc, char* argv[]) {
  namespace po                          = boost::program_options;
  std::filesystem::path dpf_path        = std::filesystem::path{"rec.dpf"};
  std::filesystem::path ligand_path     = std::filesystem::path{"ligand.mol2"};
  const auto knobs                      = mudock::knobs{1, 1, 0, 0, 123};
  std::vector<std::string> device_confs = {std::string{use_cpu_conf}};

  po::options_description arguments_description("Available options");
  arguments_description.add_options()("help", "print this help message");
  arguments_description.add_options()("dpf",
                                      po::value(&dpf_path)->default_value(dpf_path),
                                      "Path to the AutoDock DPF and AutoGrid maps");
  arguments_description.add_options()("ligand,l",
                                      po::value(&ligand_path)->default_value(ligand_path),
                                      "Path to the ligand file");
  arguments_description.add_options()(
      "use",
      po::value<std::vector<std::string>>(&device_confs)->multitoken()->composing(),
      "Map each implementation to the device");

  // parse them
  po::options_description all("Allowed Options");
  all.add(arguments_description);
  po::variables_map vm;
  po::store(po::command_line_parser(argc, argv).options(all).run(), vm);

  po::notify(vm);

  auto protein = std::make_shared<mudock::dynamic_molecule>();
  protein->properties.assign(mudock::property_type::DPF_PATH, dpf_path.string());

  mudock::info("Reading and parsing ligand ", ligand_path, " ...");
  mudock::input_metadata metadata;
  auto ligand = std::make_shared<mudock::static_molecule>(
      mudock::parser_with_input_metadata<mudock::static_molecule>(ligand_path, &metadata));
  mudock::ligand_payload_registry payload_registry;
  mudock::register_autodock_payload(payload_registry);
  payload_registry.build(*ligand, metadata);

  mudock::scoring_pipeline<mudock::adt_score> pipe;

  mudock::info("Generating score reference ...");
  auto output_queue = std::make_shared<mudock::safe_queue<mudock::static_molecule>>();
  auto input_queue  = std::make_shared<mudock::safe_queue<mudock::static_molecule>>();
  auto ligand_in    = std::make_unique<mudock::static_molecule>(*ligand);
  input_queue->enqueue(ligand_in);
  input_queue->send_terminate_signal(); // signal that no more ligand will be enqueued in the input queue
  {
    auto threadpool = mudock::threadpool();
    mudock::manager({std::string{use_cpu_conf}}, threadpool, knobs, input_queue, output_queue, pipe, protein);
  }
  output_queue->send_terminate_signal(); // signal that no more ligand will be enqueued in the output queue
  auto ligand_out = output_queue->dequeue();
  std::stringstream ss(ligand_out->properties.get(mudock::property_type::SCORE));
  mudock::fp_type reference_score;
  ss >> reference_score;

  for (auto& conf: device_confs) {
    mudock::info("Comparing reference with ", conf, " ...");
    ligand_in = std::make_unique<mudock::static_molecule>(*ligand);
    input_queue->clear_terminate_signal(); // clear the terminate signal to be able to enqueue new ligands
    output_queue->clear_terminate_signal();
    input_queue->enqueue(ligand_in);
    input_queue->send_terminate_signal(); // signal that no more ligand will be enqueued in the input queue
    {
      auto threadpool = mudock::threadpool();
      mudock::manager({std::string{conf}}, threadpool, knobs, input_queue, output_queue, pipe, protein);
    }
    output_queue->send_terminate_signal(); // signal that no more ligand will be enqueued in the output queue
    ligand_out = output_queue->dequeue();
    std::stringstream sss(ligand_out->properties.get(mudock::property_type::SCORE));
    mudock::fp_type score;
    sss >> score;
    const auto diff = std::abs(score - reference_score);
    // const auto error        = std::max(reference_score * mudock::fp_type{0.001}, mudock::fp_type{0.1});
    const auto max_absolute = std::max(std::fabs(score), std::fabs(reference_score)) / 100;
    const auto error =
        std::clamp(max_absolute, static_cast<mudock::fp_type>(0.001), static_cast<mudock::fp_type>(5));
    if (diff > error) {
      mudock::error(std::format(
          "Difference betweem scores of {} on {} ( CPU {} vs {} {} with an error threshold of {})",
          ligand_path.string(),
          dpf_path.string(),
          reference_score,
          conf,
          score,
          error));
      throw std::runtime_error("Error in score");
    }
  }

  mudock::info(
      std::format("Succesfully verified the score of {} with {}", ligand_path.string(), dpf_path.string()));
  return EXIT_SUCCESS;
}
