//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#pragma once

#include "caviar/objects/force_field.hpp"

#include <fstream>
#include <string>
#include <vector>

namespace caviar
{
  namespace force_field
  {
    /**
     * Position restraints and a harmonic pull between two groups, with the
     * conventions of GROMACS:
     *  restrain id kx ky kz : U = sum_a k_a (x_a - x0_a)^2 / 2, x0 = first position
     *  pull_group1/2 id     : d = com2 - com1 along 'pull_axis',
     *                         U = pull_k (d - d0)^2 / 2, d0 = pull_start + rate t
     * The restraints do not contribute to the pressure.
     */
    class Pull_restraint : public Force_field
    {
    public:
      Pull_restraint(class CAVIAR *);
      ~Pull_restraint() {};

      bool read(class caviar::interpreter::Parser *);
      void verify_settings();
      void calculate_acceleration();

    private:
      struct Restraint
      {
        int id;
        Vector3d<double> k, reference{0, 0, 0};
      };
      std::vector<Restraint> restraints;
      std::vector<int> group[2];
      double pull_k{0}, pull_start{0}, pull_rate{0}, dt{0};
      bool start_is_set{false}, initialized{false};
      int axis{0}, output_step{0};
      long calls{0};
      std::string output_file{"o_pull.txt"};
      std::ofstream out;
    };
  }
}
