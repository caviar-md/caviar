//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#include "caviar/objects/constraint/rattle.hpp"
#include "caviar/utility/interpreter_io_headers.hpp"

namespace caviar
{
  namespace constraint
  {
    Rattle::Rattle(CAVIAR *fptr) : Shake{fptr}
    {
      FC_OBJECT_INITIALIZE_INFO
      constraint_type = Constraint_t::Rattle;
    }
  }
}
