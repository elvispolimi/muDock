#pragma once

#include "mudock/format/supported_format.hpp"
#include "mudock/utils.hpp"

#include <mudock/compute/algorithm.hpp>
#include <mudock/compute/pipelines/adt_score_pipeline.hpp>
#include <mudock/compute/pipelines/genetic_pipeline.hpp>
#include <stdexcept>

namespace mudock {

  template<search_algorithm search, scoring_function scoring>
  struct pipeline_selector;

  // TODO: Wire geometric_pipeline into CLI selection before exposing it:
  // add a search token and help text, define whether output is transformed coordinates or ADT scores,
  // and initialize the chromosomes used by the geometric stage.

  template<>
  struct pipeline_selector<search_algorithm::NONE, scoring_function::NONE> {
    struct identity_pipeline: mudock::pipeline {
      explicit identity_pipeline(ligand_placement placement = {}): pipeline(placement) {}

      static void register_ligand_payloads(ligand_payload_registry&) {}

      struct stage {
        void prepare(batch<static_molecule>&) {}
        void operator()() {}
        void teardown(batch<static_molecule>&) {}
      };

      template<typename queue_type>
      auto get_pipeline(const knobs&,
                        int,
                        device_type,
                        std::shared_ptr<const dynamic_molecule>,
                        std::size_t = 1000000000) {
        return stage{};
      }

      template<typename queue_type>
      static int get_batch_size(int, const knobs&, std::size_t = 1000000000) {
        return 1;
      }
    };
    using type = identity_pipeline;
  };

  template<>
  struct pipeline_selector<search_algorithm::NONE, scoring_function::ADT> {
    using type = mudock::adt_score_pipeline;
  };

  template<>
  struct pipeline_selector<search_algorithm::GENETIC, scoring_function::ADT> {
    using type = mudock::genetic_adt_pipeline;
  };

  template<search_algorithm search, scoring_function scoring>
  using pipeline_selector_t = typename pipeline_selector<search, scoring>::type;

  // Scorers accept every supported input format unless they specialize this
  // policy with a narrower set.
  template<scoring_function scoring>
  struct scoring_function_traits {
    static constexpr bool requires_dpf = false;
    static constexpr bool supports(supported_format) { return true; }
  };

  template<>
  struct scoring_function_traits<scoring_function::NONE> {
    static constexpr bool requires_dpf = false;
    static constexpr bool supports(supported_format) { return true; }
  };

  template<>
  struct scoring_function_traits<scoring_function::ADT> {
    static constexpr bool requires_dpf = true;
    static constexpr bool supports(const supported_format input) { return input == supported_format::PDBQT; }
  };

  inline bool scoring_function_requires_dpf(const scoring_function scoring) {
    bool required = false;
    constexpr_switch<0, num_scoring_functions(), 1>(
        [&](const auto scoring_index) {
          constexpr auto selected = static_cast<scoring_function>(decltype(scoring_index)::value);
          required = scoring_function_traits<selected>::requires_dpf;
        },
        static_cast<int>(scoring));
    return required;
  }

  inline bool scoring_function_supports_format(const scoring_function scoring, const supported_format format) {
    bool supported = false;
    constexpr_switch<0, num_scoring_functions(), 1>(
        [&](const auto scoring_index) {
          constexpr auto selected = static_cast<scoring_function>(decltype(scoring_index)::value);
          supported = scoring_function_traits<selected>::supports(format);
        },
        static_cast<int>(scoring));
    return supported;
  }

  template<typename callback_t>
  void dispatch_selected_pipeline(const search_algorithm search,
                                  const scoring_function scoring,
                                  const supported_format format,
                                  callback_t&& callback) {
    constexpr_switch<0, num_search_algorithms(), 1>(
        [&](const auto search_index) {
          constexpr auto selected_search = static_cast<search_algorithm>(decltype(search_index)::value);
          constexpr_switch<0, num_scoring_functions(), 1>(
              [&](const auto scoring_index) {
                constexpr auto selected_scoring =
                    static_cast<scoring_function>(decltype(scoring_index)::value);
                if constexpr (selected_search != search_algorithm::NONE &&
                              selected_scoring == scoring_function::NONE) {
                  throw std::runtime_error("A scoring function is required when a search algorithm is selected");
                } else {
                  if (!scoring_function_supports_format(selected_scoring, format))
                    throw std::runtime_error("File format not supported by the selected scoring function");
                  using pipeline_t = pipeline_selector_t<selected_search, selected_scoring>;
                  callback.template operator()<pipeline_t>(selected_search, selected_scoring);
                }
              },
              static_cast<int>(scoring));
        },
        static_cast<int>(search));
  }
} // namespace mudock
