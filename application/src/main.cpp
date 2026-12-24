#include "command_line_args.hpp"
#include "application_utils.hpp"

#include <cstdlib>
#include <fstream>
#include <limits>
#include <memory>
#include <mudock/compute/pipelines/pipeline_selector.hpp>
#include <mudock/format/reader.hpp>
#include <mudock/format/supported_format.hpp>
#include <mudock/molecule.hpp>
#include <mudock/mpi_implementation/byte_range.hpp>
#include <mudock/mudock.hpp>
#include <mudock/tbb_implementation/tbb_pipeline.hpp>
#include <optional>
#include <stdexcept>

#ifdef MUDOCK_USE_MPI
  #include <mpi.h>
  #include <mudock/mpi_implementation/distributed_ranges.hpp>
#endif

namespace {
  int run_selected_pipeline(std::istream& in,
                            const mudock::supported_format format,
                            const command_line_arguments& args,
                            const mudock::ligand_placement placement,
                            const std::uint64_t range_end,
                            const std::optional<mudock::supported_format> output_format,
                            std::ostream& output_stream,
                            std::shared_ptr<const mudock::dynamic_molecule> protein) {
    if (args.search == mudock::search_algorithm::NONE && args.scoring == mudock::scoring_function::NONE)
      mudock::info("Pipeline selection: conversion");
    else
      mudock::info("Pipeline selection: search=", to_string(args.search), ", score=", to_string(args.scoring));
    mudock::info("Ligand placement: ", mudock::to_string(placement.mode));
    if (args.knobs.max_translation_half_width) {
      mudock::info("Maximum genetic translation box half-width: ",
                   *args.knobs.max_translation_half_width,
                   " Angstrom");
    }

    dispatch_selected_pipeline(args.search,
                               args.scoring,
                               format,
                               [&]<typename pipeline_t>(const auto, const auto) {
                                 auto run = [&](pipeline_t& pipe) {
                                   constexpr_switch<0, mudock::get_num_supported_format(), 1>(
                                       [&](const auto format_index) {
                                         constexpr auto selected_format =
                                             static_cast<mudock::supported_format>(decltype(format_index)::value);
                                         mudock::run_tbb_pipeline<selected_format>(in,
                                                                                   args.device_confs,
                                                                                   args.knobs,
                                                                                   pipe,
                                                                                   protein,
                                                                                   range_end,
                                                                                   args.time_limit_sec,
                                                                                   args.observer,
                                                                                   args.measure_ligands,
                                                                                   args.measure_batches,
                                                                                   args.measure_force_exit,
                                                                                   args.batch_trace,
                                                                                   output_format,
                                                                                   &output_stream,
                                                                                   args.scoring == mudock::scoring_function::NONE
                                                                                       ? std::string_view{}
                                                                                       : mudock::to_string(args.scoring));
                                       },
                                       format);
                                 };
                                 pipeline_t pipe{placement};
                                 run(pipe);
                               });

    return EXIT_SUCCESS;
  }
} // namespace

int main(int argc, char** argv) {
  auto args = parse_command_line_arguments(argc, argv);
  const auto run_options = validate_application_run(args);
  if (!run_options) {
    mudock::info("Pipeline selection: no search or scoring algorithm selected; no output requested");
    return EXIT_SUCCESS;
  }
  const auto no_algorithms = run_options->no_algorithms;
  const auto in_format = run_options->input_format;
  const auto output_format = run_options->output_format;
  std::optional<mudock::byte_range> range = std::nullopt;
  std::optional<int> rank                 = std::nullopt;

#ifdef MUDOCK_USE_MPI
  MPI_Init(&argc, &argv);

  int mpi_rank = 0, nranks = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nranks);
  rank = mpi_rank;

  if (output_format && nranks > 1) {
    if (rank == 0) mudock::error("File output currently requires a single MPI process.");
    MPI_Abort(MPI_COMM_WORLD, 2);
  }

  if (rank == 0) {
    mudock::info("Running with ", nranks, " MPI processes.");
  }

  {
    std::ifstream probe(args.ligand_path, std::ios::binary);
    if (!probe) {
      mudock::error("[rank ", *rank, "] Cannot open ligand file: ", args.ligand_path);
      MPI_Abort(MPI_COMM_WORLD, 2);
    }
  }

  constexpr_switch<0, mudock::get_num_supported_format(), 1>(
      [&](const auto format_index) {
        constexpr auto selected_format =
            static_cast<mudock::supported_format>(decltype(format_index)::value);
        range = mudock::distribute_aligned_ranges<selected_format>(args.ligand_path, *rank, nranks);
      },
      in_format);
  mudock::info("rank ", *rank, ": [", range->begin, ", ", range->end, "]\n");
#endif

  auto protein = prepare_protein_context(args);

  std::ofstream output_file;
  std::ostream* output_stream = &std::cout;
  if (args.output_path) {
    output_file.open(*args.output_path, std::ios::out | std::ios::trunc);
    if (!output_file) throw std::runtime_error("Cannot open output file: " + args.output_path->string());
    output_stream = &output_file;
  }

  MUDOCK_MARKER_INIT;

  mudock::ligand_placement placement{args.placement_mode, args.placement_point};
  if (!no_algorithms && args.placement_mode == mudock::ligand_placement_mode::probe) {
    const auto probe = mudock::parser<mudock::dynamic_molecule>(args.probe_path);
    if (probe.num_atoms() == 0) throw std::runtime_error("Probe molecule contains no atoms");
    placement.target = mudock::compute_centroid(probe.get_x(), probe.get_y(), probe.get_z());
    mudock::info("Probe centroid: ",
                 placement.target->x(),
                 ",",
                 placement.target->y(),
                 ",",
                 placement.target->z());
  }

  mudock::info("Reading ligand ", args.ligand_path, " ...");
  std::ifstream in(args.ligand_path, std::ios::binary);
  if (!in) {
    if (rank) {
      mudock::error("[rank ", *rank, "] Can't open input file ", args.ligand_path);
    } else {
      mudock::error("Can't open input file ", args.ligand_path);
    }
#ifdef MUDOCK_USE_MPI
    MPI_Finalize();
#endif
    return 1;
  }

  const auto effective_range =
      range.value_or(mudock::byte_range{0, std::numeric_limits<std::uint64_t>::max()});
  if (effective_range.empty()) {
    if (rank) {
      mudock::info("[rank ", *rank, "] No work (empty range).");
    }
    MUDOCK_MARKER_CLOSE;
    mudock::info("All Done!");
#ifdef MUDOCK_USE_MPI
    MPI_Finalize();
#endif
    return EXIT_SUCCESS;
  }

  in.seekg(static_cast<std::streamoff>(effective_range.begin), std::ios::beg);

  const int status = run_selected_pipeline(in,
                                           in_format,
                                           args,
                                           placement,
                                 effective_range.end,
                                 output_format,
                                 *output_stream,
                                 protein);
  MUDOCK_MARKER_CLOSE;
  if (status == EXIT_SUCCESS) {
    mudock::info("All Done!");
  }

#ifdef MUDOCK_USE_MPI
  MPI_Finalize();
#endif

  return status;
}
