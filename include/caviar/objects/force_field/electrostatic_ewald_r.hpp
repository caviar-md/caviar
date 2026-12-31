
//========================================================================
//
// Copyright (C) 2019 by Morad Biagooi and Ehsan Nedaaee Oskoee.
//
// This file is part of the CAVIAR package.
//
// The CAVIAR package is free software; you can use it, redistribute
// it, and/or modify it under the terms of the GNU Lesser General
// Public License as published by the Free Software Foundation; either
// version 3.0 of the License, or (at your option) any later version.
// The full text of the license can be found in the file LICENSE at
// the top level of the CAVIAR distribution.
//
//========================================================================

#pragma once

#include <vector>
#include "caviar/objects/force_field.hpp"

namespace caviar
{

  namespace force_field
  {

    /**
     * This class electrostatic elwald real space force-field.
     *
     *
     */
    class Electrostatic_ewald_r : public Force_field
    {
    public:
      Electrostatic_ewald_r(class CAVIAR *);
      ~Electrostatic_ewald_r() {};

      double potential(const Vector3d<double> &);
      double potential(const int);

      Vector3d<double> field(const Vector3d<double> &);
      Vector3d<double> field(const int);

      bool read(class caviar::interpreter::Parser *);
      void verify_settings();
      void calculate_acceleration();

      double energy();

    public:
      std::vector<std::vector<double>> lambda;
      bool lambda_is_set = false;
      double k_electrostatic, alpha;
      Vector3d<double> external_field;

    private:
      // interpolation table of the pair force, used when 'cutoff' is set
      void make_table();
      static constexpr double table_start = 1.0; // r^2 of the first entry
      int use_table = 1;
      std::vector<double> table;
      double table_scale = 0, table_alpha = -1, table_cutoff = -1;
    };

  } // force_field

}
