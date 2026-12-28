//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#include "caviar/objects/force_field/pull_restraint.hpp"
#include "caviar/utility/interpreter_io_headers.hpp"
#include "caviar/objects/atom_data.hpp"
#include "caviar/objects/domain.hpp"

#include <iomanip>

namespace caviar
{
  namespace force_field
  {
    Pull_restraint::Pull_restraint(CAVIAR *fptr) : Force_field{fptr}
    {
      FC_OBJECT_INITIALIZE_INFO
    }

    bool Pull_restraint::read(caviar::interpreter::Parser *parser)
    {
      FC_OBJECT_READ_INFO
      bool in_file = true;
      while (true)
      {
        GET_A_TOKEN_FOR_CREATION
        auto t = token.string_value;
        FC_OBJECT_READ_INFO_STR
        if (string_cmp(t, "restrain"))
        {
          Restraint r;
          GET_OR_CHOOSE_A_INT(r.id, "", "")
          GET_OR_CHOOSE_A_REAL(r.k.x, "", "")
          GET_OR_CHOOSE_A_REAL(r.k.y, "", "")
          GET_OR_CHOOSE_A_REAL(r.k.z, "", "")
          restraints.push_back(r);
        }
        else if (string_cmp(t, "pull_group1") || string_cmp(t, "pull_group2"))
        {
          int id = 0;
          const int g = string_cmp(t, "pull_group1") ? 0 : 1;
          GET_OR_CHOOSE_A_INT(id, "", "")
          group[g].push_back(id);
        }
        else if (string_cmp(t, "pull_k"))
        {
          GET_OR_CHOOSE_A_REAL(pull_k, "", "")
        }
        else if (string_cmp(t, "pull_start"))
        {
          GET_OR_CHOOSE_A_REAL(pull_start, "", "")
          start_is_set = true;
        }
        else if (string_cmp(t, "pull_rate"))
        {
          GET_OR_CHOOSE_A_REAL(pull_rate, "", "")
        }
        else if (string_cmp(t, "dt"))
        {
          GET_OR_CHOOSE_A_REAL(dt, "", "")
        }
        else if (string_cmp(t, "pull_axis"))
        {
          const auto value = parser->get_val_token().string_value;
          axis = value == "x" ? 0 : value == "y" ? 1 : value == "z" ? 2 : -1;
          if (axis < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "pull_axis has to be x, y or z.");
        }
        else if (string_cmp(t, "output_step"))
        {
          GET_OR_CHOOSE_A_INT(output_step, "", "")
        }
        else if (string_cmp(t, "output_file"))
        {
          output_file = parser->get_val_token().string_value;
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
          FC_ERR_UNDEFINED_VAR(t)
      }
      return in_file;
    }

    void Pull_restraint::verify_settings()
    {
      FC_NULLPTR_CHECK(atom_data)
      FC_NULLPTR_CHECK(domain)
      if (group[0].empty() != group[1].empty())
        error->all(FC_FILE_LINE_FUNC, "pull_restraint: give both pull_group1 and pull_group2.");
      if (pull_rate != 0 && dt <= 0)
        error->all(FC_FILE_LINE_FUNC, "pull_restraint: 'pull_rate' needs 'dt'.");
#ifdef CAVIAR_WITH_MPI
      error->all(FC_FILE_LINE_FUNC, "pull_restraint: MPI is not supported yet.");
#endif
    }

    void Pull_restraint::calculate_acceleration()
    {
      FC_OBJECT_VERIFY_SETTINGS

      const auto &pos = atom_data->atom_struct_owned.position;
      auto &acc = atom_data->atom_struct_owned.acceleration;
      const auto &type = atom_data->atom_struct_owned.type;
      const auto &mass = atom_data->atom_type_params.mass;
      const auto &mass_inv = atom_data->atom_type_params.mass_inv;
      const auto index = [&](int id) { return atom_data->atom_id_to_index[id]; };

      if (!initialized)
        for (auto &r : restraints)
          r.reference = pos[index(r.id)];

      for (const auto &r : restraints)
      {
        const int i = index(r.id);
        const auto d = domain->fix_distance(pos[i] - r.reference);
        acc[i] -= mass_inv[type[i]] * Vector3d<double>{r.k.x * d.x, r.k.y * d.y, r.k.z * d.z};
      }

      if (!group[0].empty())
      {
        double com[2], total[2];
        const auto origin = pos[index(group[0][0])];
        for (int g = 0; g < 2; ++g)
        {
          // whole group next to its first atom, which is next to group 1
          const auto first = origin + domain->fix_distance(pos[index(group[g][0])] - origin);
          Vector3d<double> sum{0, 0, 0};
          total[g] = 0;
          for (int id : group[g])
          {
            const int i = index(id);
            const double m = mass[type[i]];
            sum += m * (first + domain->fix_distance(pos[i] - first));
            total[g] += m;
          }
          const double value[3] = {sum.x, sum.y, sum.z};
          com[g] = value[axis] / total[g];
        }
        const double distance = com[1] - com[0];
        if (!initialized && !start_is_set)
          pull_start = distance;
        const double target = pull_start + pull_rate * dt * calls;
        const double force = -pull_k * (distance - target); // on group 2

        for (int g = 0; g < 2; ++g)
          for (int id : group[g])
          {
            const int i = index(id);
            const double f = (g == 1 ? force : -force) * mass[type[i]] / total[g];
            Vector3d<double> vector{axis == 0 ? f : 0, axis == 1 ? f : 0, axis == 2 ? f : 0};
            acc[i] += mass_inv[type[i]] * vector;
          }

        if (output_step > 0 && calls % output_step == 0)
        {
          if (!out.is_open())
            out.open(output_file);
          out << std::setprecision(8) << calls << " " << distance << " " << target << std::endl; // flushed, so a killed job keeps its data
        }
      }
      initialized = true;
      ++calls;
    }
  } // force_field
}
