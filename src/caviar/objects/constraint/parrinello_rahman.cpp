//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#include "caviar/objects/constraint/parrinello_rahman.hpp"
#include "caviar/utility/interpreter_io_headers.hpp"
#include "caviar/objects/atom_data.hpp"
#include "caviar/objects/domain.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <vector>

namespace caviar
{
  namespace constraint
  {

    Parrinello_rahman::Parrinello_rahman(CAVIAR *fptr) : Constraint{fptr},
                                                         tau_p{-1}, compressibility{-1}, pressure{0}, dt{-1},
                                                         step{1}, isotropic{0}, output_step{0}, pressure_set{false}
    {
      FC_OBJECT_INITIALIZE_INFO
      constraint_type = Constraint_t::Parrinello_rahman;
    }

    bool Parrinello_rahman::read(caviar::interpreter::Parser *parser)
    {
      FC_OBJECT_READ_INFO
      bool in_file = true;
      while (true)
      {
        GET_A_TOKEN_FOR_CREATION
        auto t = token.string_value;
        FC_OBJECT_READ_INFO_STR
        if (string_cmp(t, "tau_p"))
        {
          GET_OR_CHOOSE_A_REAL(tau_p, "", "")
        }
        else if (string_cmp(t, "compressibility") || string_cmp(t, "kappa"))
        {
          GET_OR_CHOOSE_A_REAL(compressibility, "", "")
        }
        else if (string_cmp(t, "pressure"))
        {
          GET_OR_CHOOSE_A_REAL(pressure, "", "")
          pressure_set = true;
        }
        else if (string_cmp(t, "dt"))
        {
          GET_OR_CHOOSE_A_REAL(dt, "", "")
        }
        else if (string_cmp(t, "step"))
        {
          GET_OR_CHOOSE_A_INT(step, "", "")
        }
        else if (string_cmp(t, "isotropic"))
        {
          GET_OR_CHOOSE_A_INT(isotropic, "", "")
        }
        else if (string_cmp(t, "output_step")) // log to o_parrinello_rahman.txt
        {
          GET_OR_CHOOSE_A_INT(output_step, "", "")
        }
        else if (string_cmp(t, "set_atom_data") || string_cmp(t, "atom_data"))
        {
          FIND_OBJECT_BY_NAME(atom_data, it)
          atom_data = object_container->atom_data[it->second.index];
        }
        else if (string_cmp(t, "set_domain") || string_cmp(t, "domain"))
        {
          FIND_OBJECT_BY_NAME(domain, it)
          domain = object_container->domain[it->second.index];
        }
        else
          error->all(FC_FILE_LINE_FUNC_PARSE, "Unknown variable or command");
      }
      return in_file;
    }

    void Parrinello_rahman::verify_settings()
    {
      FC_NULLPTR_CHECK(atom_data)
      FC_NULLPTR_CHECK(domain)
      if (tau_p <= 0 || compressibility <= 0 || dt <= 0 || step <= 0 || !pressure_set)
        error->all(FC_FILE_LINE_FUNC, "parrinello_rahman: set tau_p, compressibility, pressure, dt (and step > 0).");
      if (!atom_data->get_pressure_process())
        error->all(FC_FILE_LINE_FUNC, "parrinello_rahman: atom_data needs 'pressure_process 1'.");
#ifdef CAVIAR_WITH_MPI
      error->all(FC_FILE_LINE_FUNC, "parrinello_rahman: MPI is not supported yet.");
#endif
    }

    // rescales the centre of mass velocity of each molecule (or free atom)
    void Parrinello_rahman::scale_velocities(const Vector3d<double> &factor)
    {
      auto &vel = atom_data->atom_struct_owned.velocity;
      const auto &type = atom_data->atom_struct_owned.type;
      const auto &mol = atom_data->atom_struct_owned.molecule_index;
      const auto n_mol = atom_data->molecule_struct_owned.size();

      std::vector<Vector3d<double>> momentum(n_mol, {0, 0, 0});
      std::vector<double> mass(n_mol, 0.0);
      for (std::size_t i = 0; i < vel.size(); ++i)
        if (mol[i] >= 0)
        {
          const double m = atom_data->atom_type_params.mass[type[i]];
          momentum[mol[i]] += m * vel[i];
          mass[mol[i]] += m;
        }

      for (std::size_t i = 0; i < vel.size(); ++i)
      {
        const Vector3d<double> com = (mol[i] >= 0) ? momentum[mol[i]] * (1.0 / mass[mol[i]]) : vel[i];
        vel[i].x += (factor.x - 1.0) * com.x;
        vel[i].y += (factor.y - 1.0) * com.y;
        vel[i].z += (factor.z - 1.0) * com.z;
      }
    }

    void Parrinello_rahman::apply_barostat(int64_t timestep, bool &fix_position_needed)
    {
      if (timestep % step != 0)
        return;
      FC_OBJECT_VERIFY_SETTINGS

      // the per-axis virial has to add up to the total one
      const auto &wf = atom_data->virialDiagForce;
      const auto &wc = atom_data->virialDiagConstraint;
      const double total = atom_data->virialForce + atom_data->virialConstraint;
      const double sum = wf.x + wf.y + wf.z + wc.x + wc.y + wc.z;
      const double scale = std::abs(atom_data->virialForce) + std::abs(atom_data->virialConstraint) + 1.0;
      if (std::abs(total - sum) > 1e-6 * scale)
        error->all(FC_FILE_LINE_FUNC, "parrinello_rahman: a force field or constraint does not provide the per-axis virial "
                                      "(available: lj, electrostatic_ewald_r, electrostatic_ewald_k, electrostatic_pppm, spring_angle, shake).");

      double p[3] = {wf.x + wc.x, wf.y + wc.y, wf.z + wc.z};
      const auto &vel = atom_data->atom_struct_owned.velocity;
      const auto &type = atom_data->atom_struct_owned.type;
      for (std::size_t i = 0; i < vel.size(); ++i)
      {
        const double m = atom_data->atom_type_params.mass[type[i]];
        p[0] += m * vel[i].x * vel[i].x;
        p[1] += m * vel[i].y * vel[i].y;
        p[2] += m * vel[i].z * vel[i].z;
      }
      const auto size = domain->size_global;
      const double volume = size.x * size.y * size.z;
      for (auto &value : p)
        value /= volume;

      const double length[3] = {size.x, size.y, size.z};
      const double length_max = std::max({size.x, size.y, size.z});
      const double inverse_mass = 4 * M_PI * M_PI * compressibility / (3 * tau_p * tau_p * length_max);
      const double interval = dt * step;
      double v[3] = {box_velocity.x, box_velocity.y, box_velocity.z};
      double xi[3];
      const double average = (p[0] + p[1] + p[2]) / 3;
      for (int d = 0; d < 3; ++d)
      {
        const double mean_length = std::cbrt(volume);
        if (isotropic)
          v[d] += interval * volume * inverse_mass * (average - pressure) / mean_length * (length[d] / mean_length);
        else
          v[d] += interval * volume * inverse_mass * (p[d] - pressure) / length[d];
        xi[d] = std::exp(interval * v[d] / length[d]);
        if (std::abs(xi[d] - 1) > 0.05)
          error->all(FC_FILE_LINE_FUNC, "parrinello_rahman: the box changes by more than 5% in one step. "
                                        "Equilibrate with berendsen_barostat first, or increase tau_p.");
      }
      box_velocity = {v[0], v[1], v[2]};

      // atoms first: moving molecules needs the old box
      for (int d = 0; d < 3; ++d)
      {
        const Vector3d<int> axis{d == 0, d == 1, d == 2};
        atom_data->scale_position(xi[d], axis);
        domain->scale_position(xi[d], axis);
      }
      scale_velocities({1 / xi[0], 1 / xi[1], 1 / xi[2]});
      fix_position_needed = true;

      if (output_step > 0 && timestep % output_step == 0)
      {
        if (!log.is_open())
          log.open("o_parrinello_rahman.txt");
        const auto now = domain->size_global;
        log << std::setprecision(12) << timestep << " " << p[0] << " " << p[1] << " " << p[2] << " "
            << now.x << " " << now.y << " " << now.z << std::endl;
      }
    }

  } // constraint
}
