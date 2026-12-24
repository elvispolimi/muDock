#include "application_utils.hpp"

#include <mudock/compute/pipelines/pipeline_selector.hpp>
#include <mudock/format/reader.hpp>
#include <stdexcept>

std::optional<application_run_options> validate_application_run(const command_line_arguments& args) {
  const bool no_algorithms = args.search == mudock::search_algorithm::NONE &&
                             args.scoring == mudock::scoring_function::NONE;
  if (args.search != mudock::search_algorithm::NONE && args.scoring == mudock::scoring_function::NONE)
    throw std::invalid_argument("A scoring function is required when a search algorithm is selected");
  if (no_algorithms && !args.output_path) return std::nullopt;

  if (no_algorithms &&
      (args.knobs.max_tbb_tokens == 0 || args.knobs.max_bytes_per_token == 0 ||
       args.knobs.max_tbb_queue_size == 0))
    throw std::invalid_argument("--tokens, --bytes_per_token, and --queue_size must be greater than zero");

  const auto input_format = validate_scoring_inputs(args);
  const auto output_format = validate_output_format(args);
  if (no_algorithms && !output_format)
    throw std::invalid_argument("Conversion requires --output with a supported extension");
  if (no_algorithms && std::filesystem::weakly_canonical(args.ligand_path) ==
                           std::filesystem::weakly_canonical(*args.output_path))
    throw std::invalid_argument("Input and output files must be different");

  return application_run_options{no_algorithms, input_format, output_format};
}

std::shared_ptr<const mudock::dynamic_molecule> prepare_protein_context(
    const command_line_arguments& args) {
  auto protein = std::make_shared<mudock::dynamic_molecule>();
  const bool no_algorithms = args.search == mudock::search_algorithm::NONE &&
                             args.scoring == mudock::scoring_function::NONE;
  if (no_algorithms) return protein;

  if (args.protein_path_supplied || std::filesystem::exists(args.protein_path))
    *protein = mudock::parser<mudock::dynamic_molecule>(args.protein_path);
  if (args.dpf_path)
    protein->properties.assign(mudock::property_type::DPF_PATH, args.dpf_path->string());
  return protein;
}
