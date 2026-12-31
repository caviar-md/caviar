//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#pragma once

#include "caviar/objects/constraint/shake.hpp"

namespace caviar
{
  namespace constraint
  {
    /**
     * M-SHAKE: the constraints of one molecule are solved together by Newton
     * iteration. The velocity stage and input commands are those of Shake.
     */
    class M_shake : public Shake
    {
    public:
      M_shake(class CAVIAR *);
      ~M_shake() {}
      void apply_shake(int64_t);
    };
  }
}
