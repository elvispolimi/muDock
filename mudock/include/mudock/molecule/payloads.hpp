#pragma once

#include <memory>
#include <stdexcept>
#include <typeindex>
#include <unordered_map>
#include <utility>

namespace mudock {
  class molecule_payloads {
    std::unordered_map<std::type_index, std::shared_ptr<const void>> values;

  public:
    template<class T>
    void set(T value) {
      values[std::type_index(typeid(T))] = std::make_shared<const T>(std::move(value));
    }

    template<class T>
    [[nodiscard]] const T& get() const {
      const auto it = values.find(std::type_index(typeid(T)));
      if (it == values.end()) throw std::invalid_argument("Ligand payload was not registered by the pipeline");
      return *static_cast<const T*>(it->second.get());
    }

    template<class T>
    [[nodiscard]] bool contains() const {
      return values.contains(std::type_index(typeid(T)));
    }
  };
} // namespace mudock
