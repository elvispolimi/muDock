#pragma once

#include <algorithm>
#include <cstddef>
#include <memory>
#include <mudock/batch.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/molecule.hpp>

namespace mudock {
  template<typename queue_type, typename layout_set>
  struct stage {
    static std::size_t get_shared_ligand_mem(const int, const knobs&) { return 0; }
    static std::size_t get_private_ligand_mem(const int, const knobs&) { return 0; }
    static std::size_t get_ligand_mem(const int atoms, const knobs conf) {
      return get_shared_ligand_mem(atoms, conf) + get_private_ligand_mem(atoms, conf);
    }
    stage(std::shared_ptr<soa_buffer<layout_set, queue_type>> _data): data(_data) {};
    virtual void prepare(batch<static_molecule>&) = 0;
    virtual void operator()()                     = 0;
    void teardown(batch<static_molecule>& b) {
      teardown_impl(b);
      invalid_data();
    };

    virtual ~stage() = default;

    void invalid_data() { data->invalidate(); }

    [[nodiscard]] auto get_queue() const { return data->get_queue(); }

  protected:
    std::shared_ptr<soa_buffer<layout_set, queue_type>> data;

    virtual void teardown_impl(batch<static_molecule>&) = 0;
  };
} // namespace mudock
