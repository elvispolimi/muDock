#include "command_line_args.hpp"

#include <boost/program_options.hpp>
#include <cstddef>
#include <iostream>
#include <mudock/compute/pipelines/pipeline_selector.hpp>
#include <optional>
#include <stdexcept>
#include <string>

command_line_arguments parse_command_line_arguments(const int argc, char* argv[]) {
  namespace po = boost::program_options;

  // define the general command line arguments
  command_line_arguments args;
  po::options_description arguments_description("Available options");
  std::size_t seed{};
  double time_limit_sec{};
  double observer_sec{};
  double max_translation_half_width{};
  std::size_t measure_ligands{};
  std::size_t measure_batches{};
  std::string search_name = std::string{to_string(args.search)};
  std::string score_name  = std::string{to_string(args.scoring)};
  std::string placement_name = std::string{mudock::to_string(args.placement_mode)};
  std::vector<double> placement_point;
  arguments_description.add_options()("help,h", "print this help message");
  arguments_description.add_options()("protein,p",
                                      po::value(&args.protein_path)->default_value(args.protein_path),
                                      "Path to the protein structure, for scoring functions that use it");
  arguments_description.add_options()("dpf",
                                      po::value<std::filesystem::path>(),
                                      "AutoDock DPF referencing precomputed AutoGrid maps (required for ADT)");
  arguments_description.add_options()("ligand,l",
                                      po::value(&args.ligand_path)->default_value(args.ligand_path),
                                      "Path to the prepared ligand file/stream (in PDBQT)");
  arguments_description.add_options()(
      "output,o",
      po::value<std::filesystem::path>(),
      ("Optional output molecule file (" + mudock::supported_output_extensions() +
       "); defaults to score lines on stdout")
          .c_str());
  arguments_description.add_options()(
      "placement",
      po::value(&placement_name)->default_value(placement_name),
      "Ligand placement: center_bbox|preserve|point|probe");
  arguments_description.add_options()(
      "placement-point",
      po::value(&placement_point)->multitoken(),
      "Target point in protein coordinates: X Y Z");
  arguments_description.add_options()(
      "probe",
      po::value(&args.probe_path),
      "Probe molecule whose centroid is used as the ligand target");
  arguments_description.add_options()(
      "use",
      po::value<std::vector<std::string>>(&args.device_confs)->multitoken()->composing(),
      "Map each implementation to the device");
  arguments_description.add_options()(
      "time_limit_sec",
      po::value(&time_limit_sec),
      "Optional benchmark time limit in seconds; when reached, pending input ligands are discarded");
  arguments_description.add_options()("observer",
                                      po::value(&observer_sec),
                                      "Optional throughput observer interval in seconds");
  arguments_description.add_options()(
      "measure_ligands",
      po::value(&measure_ligands),
      "Optional number of successfully completed ligands to measure; stop without output drain when reached. With --measure_batches, both thresholds must be reached");
  arguments_description.add_options()(
      "measure_batches",
      po::value(&measure_batches),
      "Optional number of successfully completed batches to measure; stop without output drain when reached. With --measure_ligands, both thresholds must be reached");
  arguments_description.add_options()(
      "batch_trace",
      po::bool_switch(&args.batch_trace),
      "Log per-batch lifecycle events with a unique ID and monotonic nanosecond timestamps");
  arguments_description.add_options()(
      "measure_force_exit",
      po::bool_switch(&args.measure_force_exit),
      "Terminate the process immediately when a steady-state measurement target is reached");
  arguments_description.add_options()("search",
                                      po::value(&search_name)->default_value(search_name),
                                      "Search algorithm to apply: none|genetic");
  arguments_description.add_options()("score",
                                      po::value(&score_name)->default_value(score_name),
                                      "Scoring function to apply: none|adt");
  // define the knobs command line arguments
  po::options_description knobs_description("Virtual Screening Knobs");
  knobs_description.add_options()(
      "population",
      po::value(&args.knobs.population_number)->default_value(args.knobs.population_number),
      "Number of individual(s) in the GA population");
  knobs_description.add_options()(
      "generations",
      po::value(&args.knobs.num_generations)->default_value(args.knobs.num_generations),
      "Number of generations that GA simulates");
  knobs_description.add_options()(
      "tournament_len",
      po::value(&args.knobs.tournament_length)->default_value(args.knobs.tournament_length),
      "Number of classes to select a parent in GA");
  knobs_description.add_options()(
      "mutation",
      po::value(&args.knobs.mutation_prob)->default_value(args.knobs.mutation_prob),
      "Probability of a mutation to happen during GA");
  knobs_description.add_options()(
      "max-search-box",
      po::value(&max_translation_half_width),
      "Maximum per-axis rigid ligand-center displacement from the placement target in Angstrom");
  knobs_description.add_options()("seed", po::value(&seed), "Seed for random values generators");
  knobs_description.add_options()(
      "tokens",
      po::value(&args.knobs.max_tbb_tokens)->default_value(args.knobs.max_tbb_tokens),
      "Max number of tokens in the TBB pipeline");
  knobs_description.add_options()(
      "bytes_per_token",
      po::value(&args.knobs.max_bytes_per_token)->default_value(args.knobs.max_bytes_per_token),
      "Max number of bytes per token in the TBB pipeline");
  knobs_description.add_options()(
      "queue_size",
      po::value(&args.knobs.max_tbb_queue_size)->default_value(args.knobs.max_tbb_queue_size),
      "Max number of ligands buffered in the TBB input/output queues");
  // parse them
  po::options_description all("Allowed Options");
  all.add(arguments_description).add(knobs_description);
  po::variables_map vm;
  po::store(po::command_line_parser(argc, argv).options(all).run(), vm);

  // handle the help message
  if (vm.count("help") > 0) {
    std::cout << "This application reads ligands from --ligand/-l. When no search or scoring algorithm is"
              << " selected, --output converts the input to the requested format ("
              << mudock::supported_output_extensions() << "). Otherwise it runs the selected pipeline and"
              << " writes processed molecules when --output is provided."
              << std::endl;
    std::cout << std::endl;
    std::cout << "USAGE: " << argv[0] << " --dpf maps.dpf --ligand|-l " << args.ligand_path << " --use " << use_cpu_conf
              << " [--search ALGORITHM] [--score SCORER] [MORE_CONFIGS...] [KNOBS] " << std::endl;
    std::cout << std::endl;
    std::cout << arguments_description << std::endl;
    std::cout << std::endl;
    std::cout << knobs_description << std::endl;
    std::cout << std::endl;
    std::cout << "Pipeline selection:" << std::endl
              << "  Leave search and scoring unset to convert input to the --output format." << std::endl
              << "  Select a search and/or scoring algorithm to run the corresponding pipeline." << std::endl;
    std::cout << std::endl;
    std::cout << "The use flag accepts one or more configurations that describe which implementation"
              << std::endl
              << "should run on which hardware." << std::endl
              << "It has the following grammar: " << std::endl
              << "  --use CONFIGURATION [CONFIGURATION ...]" << std::endl
              << "  CONFIGURATION  -> IMPLEMENTATION:DEVICE:IDS[:WORKERS][:MEMORY_BYTES]" << std::endl
              << "  IMPLEMENTATION -> backend token such as CPP, CUDA, HIP, SYCL, OMP, GH, XSIMD" << std::endl
              << "  DEVICE         -> CPU|GPU" << std::endl
              << "  IDS            -> GROUP[,GROUP]*" << std::endl
              << "  GROUP          -> <device_id>|<device_id>-<device_id>" << std::endl
              << "  WORKERS        -> number of workers per GPU device (optional)" << std::endl
              << "  MEMORY_BYTES   -> per-device bucket memory budget in bytes (optional)" << std::endl
              << "The <device_id> number is directly related to the device id, while the option" << std::endl
              << "<device_id>-<device_id> can be used to specify a range" << std::endl;
    exit(EXIT_SUCCESS);
  }

  // make sure that the arguments make sense before returning them
  po::notify(vm);
  args.protein_path_supplied = vm.count("protein") > 0;
  if (vm.count("dpf")) args.dpf_path = vm["dpf"].as<std::filesystem::path>();
  if (vm.count("output")) args.output_path = vm["output"].as<std::filesystem::path>();
  if (vm.count("seed")) {
    args.knobs.seed = std::optional<size_t>{seed};
  }
  if (vm.count("time_limit_sec")) {
    args.time_limit_sec = std::optional<double>{time_limit_sec};
  }
  if (vm.count("observer")) {
    args.observer = std::optional<double>{observer_sec};
  }
  if (vm.count("max-search-box")) {
    if (!(max_translation_half_width > 0.0))
      throw std::runtime_error("--max-search-box must be greater than zero");
    args.knobs.max_translation_half_width = static_cast<mudock::fp_type>(max_translation_half_width);
  }  
  if (vm.count("measure_ligands")) {
    if (measure_ligands == 0) {
      throw std::invalid_argument("measure_ligands must be greater than zero");
    }
    args.measure_ligands = std::optional<std::size_t>{measure_ligands};
  }
  if (vm.count("measure_batches")) {
    if (measure_batches == 0) {
      throw std::invalid_argument("measure_batches must be greater than zero");
    }
    args.measure_batches = std::optional<std::size_t>{measure_batches};
  }
  args.search  = mudock::parse_search_algorithm(search_name);
  args.scoring = mudock::parse_scoring_function(score_name);
  args.placement_mode = mudock::parse_ligand_placement_mode(placement_name);
  if (!placement_point.empty()) {
    if (placement_point.size() != 3)
      throw std::runtime_error("--placement-point requires exactly three values");
    args.placement_point = mudock::point3D{static_cast<mudock::fp_type>(placement_point[0]),
                                           static_cast<mudock::fp_type>(placement_point[1]),
                                           static_cast<mudock::fp_type>(placement_point[2])};
  }
  if (args.placement_mode == mudock::ligand_placement_mode::point && !args.placement_point)
    throw std::runtime_error("--placement point requires --placement-point X Y Z");
  if (args.placement_mode == mudock::ligand_placement_mode::probe && args.probe_path.empty())
    throw std::runtime_error("--placement probe requires --probe PATH");
  if (args.placement_mode != mudock::ligand_placement_mode::point && args.placement_point)
    throw std::runtime_error("--placement-point is only valid with --placement point");
  if (args.placement_mode != mudock::ligand_placement_mode::probe && !args.probe_path.empty())
    throw std::runtime_error("--probe is only valid with --placement probe");
  return args;
}

mudock::supported_format validate_scoring_inputs(const command_line_arguments& args) {
  if (mudock::scoring_function_requires_dpf(args.scoring) && !args.dpf_path)
    throw std::invalid_argument("Scoring function '" + std::string(mudock::to_string(args.scoring)) +
                                "' requires --dpf with precomputed AutoGrid maps");

  const auto format = mudock::parse_supported_format(args.ligand_path);
  if (!mudock::scoring_function_supports_format(args.scoring, format))
    throw std::invalid_argument("File format not supported by the selected scoring function");
  return format;
}

std::optional<mudock::supported_format> validate_output_format(const command_line_arguments& args) {
  if (!args.output_path) return std::nullopt;
  if (!args.output_path->has_extension())
    throw std::invalid_argument("Output file must have a supported extension (" +
                                mudock::supported_output_extensions() + ")");

  mudock::supported_format format{};
  try {
    format = mudock::parse_supported_format(*args.output_path);
  } catch (const std::exception&) {
    throw std::invalid_argument("Unsupported output format; use " + mudock::supported_output_extensions());
  }
  if (!mudock::is_supported_output_format(format))
    throw std::invalid_argument("Unsupported output format; use " + mudock::supported_output_extensions());
  return format;
}
