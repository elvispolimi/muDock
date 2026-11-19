#pragma once

#include <atomic>
#include <exception>
#include <memory>
#include <mudock/compute/safe_queue.hpp>
#include <mudock/format/reader.hpp>
#include <mudock/format/supported_format.hpp>
#include <mudock/molecule.hpp>
#include <mudock/mudock.hpp>
#include <mudock/tbb_implementation/stream_filter.hpp>
#include <string_view>

namespace mudock {

  template<supported_format format>
  class parser_filter {
  private:
    std::shared_ptr<safe_queue<static_molecule>> input_queue;
    std::atomic<std::size_t>* skipped_ligands = nullptr;
    std::atomic<bool>* stop_requested         = nullptr;

  public:
    explicit parser_filter(std::shared_ptr<safe_queue<static_molecule>> input,
                           std::atomic<std::size_t>* skipped = nullptr,
                           std::atomic<bool>* stop = nullptr)
        : input_queue(std::move(input)),
          skipped_ligands(skipped),
          stop_requested(stop) {}

    void operator()(const ligand_chunk& chunk) const {
      type_of_format<format> splitter;
      std::string_view sv = chunk.text;
      std::size_t offset  = chunk.begin; // file offset of sv[0]

      if (stop_requested != nullptr && stop_requested->load(std::memory_order_relaxed)) {
        return;
      }

      while (!sv.empty()) {
        if (stop_requested != nullptr && stop_requested->load(std::memory_order_relaxed)) {
          return;
        }

        const auto next = splitter.next_molecule_start_index(sv);
        const auto mol  = (next == std::string_view::npos) ? sv : sv.substr(0, next);
        // Byte range of this ligand in the input file: [mol_begin, mol_end)
        const std::size_t mol_begin = offset;
        const std::size_t mol_end   = offset + mol.size();

        try {
          auto ligand         = std::make_unique<static_molecule>(mudock::parser<format, static_molecule>(mol));
          ligand->set_file_range(mol_begin, mol_end);
          const bool enqueued = input_queue->enqueue(ligand);
          if (!enqueued) {
            return;
          }
        } catch (const std::exception&) {
          if (skipped_ligands != nullptr) {
            skipped_ligands->fetch_add(1, std::memory_order_relaxed);
          }
        }

        if (next == std::string_view::npos)
          break;
        sv.remove_prefix(next);
        offset += next;
      }
    }
  };

} // namespace mudock
