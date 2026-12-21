#pragma once

#include <mudock/type_alias.hpp>

namespace mudock {
  // AutoDock4 constants.h, built with USE_8A_NBCUTOFF.
  namespace autodock_internal {
    inline constexpr fp_type NBC{8.0};
    // AutoDock4 samples its internal nonbonded table at 1/128 Å; using 1/100
    // changes the minimum selected by its smoothing window and shifts scores.
    inline constexpr int A_DIV{128};
    inline constexpr int NEINT{static_cast<int>(NBC * A_DIV)};
    inline constexpr fp_type NBC2{NBC * NBC};
    inline constexpr fp_type EINTCLAMP{100000.0};
    inline constexpr fp_type r_smooth{0.5};
    inline constexpr int xA_default{12};
    inline constexpr int xB_default{6};
  }

  namespace grid_geometry {
    inline constexpr fp_type cutoff_distance{autodock_internal::NBC};
  }

  namespace autodock_score {
    inline constexpr fp_type ELECSCALE = static_cast<fp_type>(332.06363);
    inline constexpr fp_type RMIN_ELEC = static_cast<fp_type>(0.5);
    inline constexpr fp_type RMIN_ELEC_SQUARE{RMIN_ELEC * RMIN_ELEC};
    inline constexpr fp_type qsolpar = static_cast<fp_type>(0.01097);
    inline constexpr fp_type sigma = static_cast<fp_type>(3.6);
    inline constexpr fp_type sigma_square{sigma * sigma};
    inline constexpr fp_type ENERGYPENALTY{500.0};
  }
} // namespace mudock
