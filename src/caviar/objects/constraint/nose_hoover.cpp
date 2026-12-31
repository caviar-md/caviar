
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

#include <cmath>
#include <iomanip>
#include "caviar/objects/constraint/nose_hoover.hpp"
#include "caviar/objects/atom_data.hpp"
#include "caviar/utility/interpreter_io_headers.hpp"

namespace caviar
{

  namespace constraint
  {

    Nose_hoover::Nose_hoover(CAVIAR *fptr) : Constraint{fptr}
    {
      FC_OBJECT_INITIALIZE_INFO
      dt = -1.0;
      temperature = -1.0;
      zeta = 0.0;
      eta = 0.0;
      output_step = 0;
      settings_verified = false;
      kb = 1.0;
      mass = -1.0;
      tau = -1.0;
      type = 1;
      constraint_type = Constraint_t::Nose_hoover;
    }

    Nose_hoover::~Nose_hoover() {}

    bool Nose_hoover::read(caviar::interpreter::Parser *parser)
    {
      FC_OBJECT_READ_INFO
      bool in_file = true;
      while (true)
      {
        GET_A_TOKEN_FOR_CREATION
        auto t = token.string_value;
        FC_OBJECT_READ_INFO_STR
        if (string_cmp(t, "mass"))
        {
          GET_OR_CHOOSE_A_REAL(mass, "", "")
          if (mass <= 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "mass have to non-negative.");
        }
        else if (string_cmp(t, "dt"))
        {
          GET_OR_CHOOSE_A_REAL(dt, "", "")
          if (dt <= 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "dt have to non-negative.");
        }
        else if (string_cmp(t, "tau"))
        {
          GET_OR_CHOOSE_A_REAL(tau, "", "")
          if (tau <= 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "dt have to non-negative.");
        }
        else if (string_cmp(t, "type"))
        {
          GET_OR_CHOOSE_A_INT(type, "", "")
          if (type <= 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "type have to non-negative.");
        }
        else if (string_cmp(t, "kb"))
        {
          GET_OR_CHOOSE_A_REAL(kb, "", "")
          if (kb <= 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "kb have to non-negative.");
        }
        else if (string_cmp(t, "temperature"))
        {
          GET_OR_CHOOSE_A_REAL(temperature, "", "")
          if (temperature <= 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "Temperature have to non-negative.");
        }
        else if (string_cmp(t, "output_step")) // log to o_nose_hoover.txt
        {
          GET_OR_CHOOSE_A_INT(output_step, "", "")
        }
        else if (string_cmp(t, "set_atom_data") || string_cmp(t, "atom_data"))
        {
          FIND_OBJECT_BY_NAME(atom_data, it)
          atom_data = object_container->atom_data[it->second.index];
        }
        else
        {
          error->all(FC_FILE_LINE_FUNC_PARSE, "Unknown variable or command");
        }
      }
      return in_file;
    }

    void Nose_hoover::verify_settings()
    {
      FC_NULLPTR_CHECK(atom_data)

      if (dt < 0.0)
        error->all(FC_FILE_LINE_FUNC, "dt is not set.");

      switch (type)
      {
      case (1):
      {
        if (mass < 0.0)
          error->all(FC_FILE_LINE_FUNC, "mass is not set.");
      }
      break;

      case (2):
      {
        if (tau < 0.0)
          error->all(FC_FILE_LINE_FUNC, "tau is not set.");
      }
      break;

      default:
        error->all(FC_FILE_LINE_FUNC, "this Nose-Hoover type is not implemented.  Expected type 1 or 2");
      }
      if (temperature <= 0)
        error->all(FC_FILE_LINE_FUNC, "temperature is not set.");
      settings_verified = true;
    }

    /*
     * One time-reversible step of the Nose-Hoover equations: half a step of
     * the friction zeta, scaling of the velocities, the other half.
     * The conserved quantity is
     *   K + U + Q zeta^2 / 2 + g kb T eta,   eta = integral of zeta dt,
     * with Q = 'mass' (type 1) or g kb T tau^2 (type 2).
     * Uniform scaling keeps rigid bonds satisfied.
     */
    void Nose_hoover::apply_thermostat(int64_t timestep, bool &recalculate_temperature)
    {
      if (!settings_verified)
        verify_settings();
      recalculate_temperature = true;

      const double g = atom_data->degree_of_freedoms();
      const double target = g * kb * temperature; // equilibrium value of 2 K
      const double Q = (type == 1) ? mass : target * tau * tau;

      auto &vel = atom_data->atom_struct_owned.velocity;
      const auto &atom_type = atom_data->atom_struct_owned.type;
      double twice_kinetic = 0;
      for (std::size_t i = 0; i < vel.size(); ++i)
        twice_kinetic += atom_data->atom_type_params.mass[atom_type[i]] * (vel[i] * vel[i]);

      zeta += 0.5 * dt * (twice_kinetic - target) / Q;
      const double scale = std::exp(-zeta * dt);
      for (auto &v : vel)
        v = scale * v;
      eta += zeta * dt;
      zeta += 0.5 * dt * (twice_kinetic * scale * scale - target) / Q;

      if (output_step > 0 && timestep % output_step == 0)
      {
        if (!log.is_open())
          log.open("o_nose_hoover.txt");
        // step, zeta, eta, energy of the heat bath
        log << std::setprecision(12) << timestep << " " << zeta << " " << eta << " "
            << 0.5 * Q * zeta * zeta + target * eta << std::endl;
      }
    }

  } // constraint

}
