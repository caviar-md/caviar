//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#include "caviar/objects/constraint/m_shake.hpp"
#include "caviar/utility/interpreter_io_headers.hpp"
#include "caviar/objects/atom_data.hpp"
#include "caviar/objects/domain.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace caviar
{
  namespace constraint
  {
    M_shake::M_shake(CAVIAR *fptr) : Shake{fptr}
    {
      FC_OBJECT_INITIALIZE_INFO
      constraint_type = Constraint_t::M_shake;
    }

    // Gaussian elimination with partial pivoting; the solution replaces b
    static bool solve(std::vector<double> &A, std::vector<double> &b, int n)
    {
      for (int c = 0; c < n; ++c)
      {
        int p = c;
        for (int r = c + 1; r < n; ++r)
          if (std::abs(A[r * n + c]) > std::abs(A[p * n + c]))
            p = r;
        if (A[p * n + c] == 0)
          return false;
        for (int k = 0; k < n; ++k)
          std::swap(A[c * n + k], A[p * n + k]);
        std::swap(b[c], b[p]);
        for (int r = c + 1; r < n; ++r)
        {
          const double f = A[r * n + c] / A[c * n + c];
          for (int k = c; k < n; ++k)
            A[r * n + k] -= f * A[c * n + k];
          b[r] -= f * b[c];
        }
      }
      for (int r = n - 1; r >= 0; --r)
      {
        for (int k = r + 1; k < n; ++k)
          b[r] -= A[r * n + k] * b[k];
        b[r] /= A[r * n + r];
      }
      return true;
    }

    void M_shake::apply_shake(int64_t)
    {
      FC_OBJECT_VERIFY_SETTINGS
      auto &pos = atom_data->atom_struct_owned.position;
      const auto &pos_old = atom_data->atom_struct_owned.position_old;
      const auto &type = atom_data->atom_struct_owned.type;
      const auto &mass_inv = atom_data->atom_type_params.mass_inv;
      const auto unconstrained = pos;

      double virial = 0;
      Vector3d<double> diag{0, 0, 0};

      struct Bond
      {
        int k1, k2;
        double d;
        Vector3d<double> old;
      };
      std::vector<Bond> bonds;
      std::vector<double> A, sigma, total;

      for (auto &molecule : atom_data->molecule_struct_owned)
      {
        if (molecule.ghost)
          continue;
        bonds.clear();
        for (auto &b : molecule.atomic_bond_vector)
          if (bond_type[b.type] != 0)
          {
            const int k1 = atom_data->atom_id_to_index[b.id_1], k2 = atom_data->atom_id_to_index[b.id_2];
            bonds.push_back({k1, k2, b.length, domain->fix_distance(pos_old[k1] - pos_old[k2])});
          }
        const int n = static_cast<int>(bonds.size());
        if (n == 0)
          continue;
        total.assign(n, 0.0);

        for (int counter = 0;; ++counter)
        {
          A.assign(n * n, 0.0);
          sigma.assign(n, 0.0);
          double error_max = 0;
          for (int j = 0; j < n; ++j)
          {
            const auto &b = bonds[j];
            const auto r = domain->fix_distance(pos[b.k1] - pos[b.k2]);
            sigma[j] = r * r - b.d * b.d;
            error_max = std::max(error_max, std::abs(sigma[j]) / (2 * b.d * b.d));
            for (int jp = 0; jp < n; ++jp)
            {
              const auto &o = bonds[jp];
              const double s1 = (b.k1 == o.k1) - (b.k1 == o.k2);
              const double s2 = (b.k2 == o.k1) - (b.k2 == o.k2);
              A[j * n + jp] = 2 * (s1 * mass_inv[type[b.k1]] - s2 * mass_inv[type[b.k2]]) * (r * o.old);
            }
          }
          if (error_max <= error_tolerance)
            break;
          if (counter > iteration_max)
            error->all(FC_FILE_LINE_FUNC, "M-SHAKE: iteration didn't converge");
          if (!solve(A, sigma, n))
            error->all(FC_FILE_LINE_FUNC, "M-SHAKE: singular constraint matrix");
          for (int j = 0; j < n; ++j)
          {
            const auto &b = bonds[j];
            pos[b.k1] -= (sigma[j] * mass_inv[type[b.k1]]) * b.old;
            pos[b.k2] += (sigma[j] * mass_inv[type[b.k2]]) * b.old;
            total[j] += sigma[j];
          }
        }

        // the constraint force along bond j is -2 lambda r_old / dt^2
        for (int j = 0; j < n; ++j)
        {
          const auto &o = bonds[j].old;
          const double f = -2.0 * total[j] / (dt * dt);
          virial += f * (o * o);
          diag += f * Vector3d<double>{o.x * o.x, o.y * o.y, o.z * o.z};
        }
      }

      atom_data->virialConstraint += virial;
      atom_data->virialDiagConstraint += diag;
      add_constraint_velocity(unconstrained);
    }
  }
}
