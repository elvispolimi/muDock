#pragma once

#include <memory>
#include <mudock/batch.hpp>
#include <mudock/data_formats/soa_buffer.hpp>
#include <mudock/compute/stage.hpp>
#include <mudock/molecule.hpp>

namespace mudock {

  template<typename buffer_type, bool LoadCommonData = true>
  struct transform: public stage<buffer_type, LoadCommonData> {
    transform(std::shared_ptr<buffer_type> _data): stage<buffer_type, LoadCommonData>(_data) {};
    virtual void prepare(batch<static_molecule>&) = 0;
    virtual void operator()()                     = 0;

    virtual ~transform() = default;
  };
} // namespace mudock
