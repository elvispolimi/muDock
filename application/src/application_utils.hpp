#pragma once

#include "command_line_args.hpp"

#include <memory>
#include <mudock/molecule.hpp>
#include <optional>

struct application_run_options {
  bool no_algorithms;
  mudock::supported_format input_format;
  std::optional<mudock::supported_format> output_format;
};

[[nodiscard]] std::optional<application_run_options> validate_application_run(
    const command_line_arguments& args);
[[nodiscard]] std::shared_ptr<const mudock::dynamic_molecule> prepare_protein_context(
    const command_line_arguments& args);
