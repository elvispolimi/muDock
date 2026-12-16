#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>
#include <mudock/log.hpp>

namespace mudock {
  inline int resolve_stage_bucket_size(const char* stage_name,
                                       const int atoms,
                                       const std::size_t max_bucket_size,
                                       const std::size_t mem_per_ligand_bytes) {
#ifdef MUDOCK_STAGE_BUCKET_OVERRIDE
    static_assert(MUDOCK_STAGE_BUCKET_OVERRIDE > 0,
                  "MUDOCK_STAGE_BUCKET_OVERRIDE must be > 0.");
    constexpr int bucket_size = MUDOCK_STAGE_BUCKET_OVERRIDE;
#else
    const auto capped_bucket_size =
        std::min(max_bucket_size, static_cast<std::size_t>(std::numeric_limits<int>::max()));
    const int bucket_size = static_cast<int>(std::max<std::size_t>(1, capped_bucket_size));
#endif

    const std::size_t estimated_mem_bytes =
        static_cast<std::size_t>(bucket_size) * mem_per_ligand_bytes;
    const double estimated_mem_mib = static_cast<double>(estimated_mem_bytes) / (1024.0 * 1024.0);
    mudock::stage_bucket_trace(stage_name,
                               " stage bucket for ",
                               atoms,
#ifdef MUDOCK_STAGE_BUCKET_OVERRIDE
                               " atoms fixed override -> ",
#else
                               " atoms memory-aware max ",
                               max_bucket_size,
                               " -> ",
#endif
                               bucket_size,
                               ", estimated worker batch memory -> ",
                               estimated_mem_bytes,
                               " B (",
                               estimated_mem_mib,
                               " MiB)");
    return bucket_size;
  }
} // namespace mudock
