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
     * RATTLE: SHAKE for the positions plus the velocity stage. Shake does both,
     * so this class only keeps the name usable in input scripts.
     */
    class Rattle : public Shake
    {
    public:
      Rattle(class CAVIAR *);
      ~Rattle() {}
    };
  }
}
