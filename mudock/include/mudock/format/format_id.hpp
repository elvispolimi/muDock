#pragma once

#include <array>
#include <assert.h>
#include <filesystem>
#include <string>
#include <string_view>

namespace mudock {
  enum class supported_format : int { MOL2 = 0, PDBQT, PDB, SDF, MOL };

  struct format_description {
    supported_format format;
    std::string_view extension;
  };

  static constexpr std::array<format_description, 5> FORMAT_EXTENSIONS = {
      {{supported_format::MOL2, "mol2"},
       {supported_format::PDBQT, "pdbqt"},
       {supported_format::PDB, "pdb"},
       {supported_format::SDF, "sdf"},
       {supported_format::MOL, "mol"}}};

  static constexpr auto get_num_supported_format() { return FORMAT_EXTENSIONS.size(); }

  static constexpr std::array<format_description, 2> OUTPUT_FORMAT_EXTENSIONS = {
      {{supported_format::MOL2, "mol2"}, {supported_format::SDF, "sdf"}}};

  [[nodiscard]] constexpr bool is_supported_output_format(const supported_format format) {
    for (const auto& supported : OUTPUT_FORMAT_EXTENSIONS)
      if (supported.format == format) return true;
    return false;
  }

  [[nodiscard]] inline std::string supported_output_extensions() {
    std::string result;
    for (const auto& description : OUTPUT_FORMAT_EXTENSIONS) {
      if (!result.empty()) result += " or ";
      result += ".";
      result += description.extension;
    }
    return result;
  }

  [[nodiscard]] supported_format parse_supported_format(const std::string_view extension);
  [[nodiscard]] inline supported_format parse_supported_format(const std::filesystem::path path) {
    assert(path.has_extension());
    const auto extension = path.extension();
    assert(!extension.empty());
    return parse_supported_format(std::string_view(extension.string().substr(1)));
  }
  [[nodiscard]] std::string_view parse_supported_format(const supported_format format);
} // namespace mudock
