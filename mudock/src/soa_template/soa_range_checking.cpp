#include <format>
#include <mudock/soa_template/soa_common.hpp>
#include <stdexcept>

namespace mudock::soa::detail {
  [[noreturn]] void throwRuntimeError(const char* message) { throw std::runtime_error(message); }

  template<>
  [[noreturn]] void throwOutOfRangeError<RangeChecking::enabled>(
      const char* message,
      const IndexWithSourceLocation<RangeChecking::enabled>& index,
      mudock::soa::size_type range) {
    throw std::out_of_range(std::format("{}: index {} out of range {}\n", message, index.value_, range));
  }

  template<>
  [[noreturn]] void throwOutOfRangeError<RangeChecking::disabled>(
      const char* message,
      const IndexWithSourceLocation<RangeChecking::disabled>& index,
      mudock::soa::size_type range) {
    throw std::out_of_range(std::format("{}: index {} out of range {}\n", message, index.value_, range));
  }
} // namespace mudock::soa::detail
