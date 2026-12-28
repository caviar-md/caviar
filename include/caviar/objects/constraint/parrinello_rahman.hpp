//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#pragma once

#include "caviar/objects/constraint.hpp"
#include "caviar/utility/vector3d.hpp"

#include <fstream>

namespace caviar
{
  class Domain;
  namespace constraint
  {
    /**
     * Parrinello-Rahman barostat for a rectangular box: the three edges are
     * dynamical variables (or one common scale factor with 'isotropic 1').
     * The box mass is set from 'tau_p' and 'compressibility' as in GROMACS.
     * Molecules are moved and their centre of mass velocity rescaled as a whole.
     * The box velocity is not saved for restarts. One MPI process only.
     */
    class Parrinello_rahman : public Constraint
    {
    public:
      Parrinello_rahman(class CAVIAR *);
      ~Parrinello_rahman() {}
      bool read(class caviar::interpreter::Parser *);
      void verify_settings();
      void apply_barostat(int64_t, bool &fix_position_needed);

    private:
      void scale_velocities(const Vector3d<double> &factor);

      Domain *domain = nullptr;
      double tau_p, compressibility, pressure, dt;
      int step, isotropic, output_step;
      bool pressure_set;
      Vector3d<double> box_velocity{0, 0, 0}; // d(edge)/dt
      std::ofstream log;
    };
  }
}
