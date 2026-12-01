#pragma once

#include <memory>
#include <mudock/batch.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/compute/stage.hpp>
#include <mudock/molecule.hpp>

namespace mudock {

  template<typename queue_type, typename layout_set>
  struct transform: public stage<queue_type, layout_set> {
    transform(std::shared_ptr<soa_buffer<layout_set, queue_type>> _data): stage<queue_type, layout_set>(_data) {};
    virtual void prepare(batch<static_molecule>&) = 0;
    virtual void operator()()                     = 0;

    virtual ~transform() = default;
  };
} // namespace mudock
