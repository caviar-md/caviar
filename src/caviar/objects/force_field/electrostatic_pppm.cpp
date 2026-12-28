//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#include "caviar/objects/force_field/electrostatic_pppm.hpp"
#include "caviar/utility/interpreter_io_headers.hpp"
#include "caviar/objects/atom_data.hpp"
#include "caviar/objects/domain.hpp"
#include "caviar/utility/fft3d.hpp"
#include "caviar/utility/macro_constants.hpp"

#include <cmath>

namespace caviar
{
  namespace force_field
  {

    Electrostatic_pppm::Electrostatic_pppm(CAVIAR *fptr) : Force_field{fptr},
                                                           k_electrostatic{1.0}, alpha{0.0}, epsilon_dipole{1.0},
                                                           dipole{false}, grid{32, 32, 32}, mesh_ready{false}
    {
      FC_OBJECT_INITIALIZE_INFO
      order = 5;
    }

    Electrostatic_pme::Electrostatic_pme(CAVIAR *fptr) : Electrostatic_pppm{fptr}
    {
      spme = true;
      order = 4;
    }

    bool Electrostatic_pppm::read(caviar::interpreter::Parser *parser)
    {
      FC_OBJECT_READ_INFO
      bool in_file = true;

      while (true)
      {
        GET_A_TOKEN_FOR_CREATION
        auto t = token.string_value;
        FC_OBJECT_READ_INFO_STR
        if (string_cmp(t, "grid"))
        {
          int n = 0;
          GET_OR_CHOOSE_A_INT(n, "", "")
          grid[0] = grid[1] = grid[2] = n;
        }
        else if (string_cmp(t, "grid_x"))
        {
          GET_OR_CHOOSE_A_INT(grid[0], "", "")
        }
        else if (string_cmp(t, "grid_y"))
        {
          GET_OR_CHOOSE_A_INT(grid[1], "", "")
        }
        else if (string_cmp(t, "grid_z"))
        {
          GET_OR_CHOOSE_A_INT(grid[2], "", "")
        }
        else if (string_cmp(t, "order"))
        {
          GET_OR_CHOOSE_A_INT(order, "", "")
          if (order < 2 || order > max_order)
            error->all(FC_FILE_LINE_FUNC_PARSE, "'order' has to be between 2 and 7.");
        }
        else if (string_cmp(t, "k_electrostatic"))
        {
          GET_OR_CHOOSE_A_REAL(k_electrostatic, "", "")
        }
        else if (string_cmp(t, "alpha"))
        {
          GET_OR_CHOOSE_A_REAL(alpha, "", "")
        }
        else if (string_cmp(t, "epsilon_dipole"))
        {
          GET_OR_CHOOSE_A_REAL(epsilon_dipole, "", "")
          dipole = true;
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

    void Electrostatic_pppm::verify_settings()
    {
      FC_NULLPTR_CHECK(atom_data)
      FC_NULLPTR_CHECK(domain)
      my_mpi_rank = atom_data->get_mpi_rank();
      if (alpha <= 0)
        error->all(FC_FILE_LINE_FUNC, "pppm: 'alpha' has to be positive.");
      for (int d = 0; d < 3; ++d)
      {
        if (grid[d] < order)
          error->all(FC_FILE_LINE_FUNC, "pppm: grid is smaller than the assignment order.");
#ifndef CAVIAR_WITH_FFTW
        if (grid[d] & (grid[d] - 1))
          error->all(FC_FILE_LINE_FUNC, "pppm: without FFTW the grid sizes have to be powers of two.");
#endif
      }
      const auto bc = domain->boundary_condition;
      if (bc.x != 1 || bc.y != 1 || bc.z != 1)
        error->all(FC_FILE_LINE_FUNC, "pppm: the box has to be periodic in x, y and z.");
#ifdef CAVIAR_WITH_MPI
      error->all(FC_FILE_LINE_FUNC, "pppm: MPI is not supported yet.");
#endif
    }

    void Electrostatic_pppm::setup_mesh()
    {
      const auto size = domain->size_global;
      if (mesh_ready && size.x == box_size.x && size.y == box_size.y && size.z == box_size.z)
        return;
      mesh_ready = true;
      box_size = size;
      const double length[3] = {size.x, size.y, size.z};

      std::vector<double> w2[3], alias[3];
      for (int d = 0; d < 3; ++d)
      {
        const int n = grid[d];
        kvec[d].assign(n, 0.0);
        ksq[d].assign(n, 0.0);
        w2[d].assign(n, 0.0);
        alias[d].assign(n, 0.0);
        for (int i = 0; i < n; ++i)
        {
          const int m = (i <= n / 2) ? i : i - n;
          const double k = FC_2PI * m / length[d];
          ksq[d][i] = k * k;
          kvec[d][i] = (2 * i == n) ? 0.0 : k; // no odd derivative at Nyquist
          // squared transform of the assignment function, and its aliases
          for (int a = -3; a <= 3; ++a)
          {
            const double x = M_PI * (m + a * n) / n;
            const double s = (x == 0) ? 1.0 : std::sin(x) / x;
            const double value = std::pow(s, 2 * order);
            alias[d][i] += value;
            if (a == 0)
              w2[d][i] = value;
          }
        }
      }

      if (spme)
      {
        // |b(m)|^-2 : transform of the B-spline sampled at the integers
        double value[max_order] = {0};
        value[0] = 1;
        value[1] = 0;
        for (int p = 3; p <= order; ++p) // M_p at the points 1 .. p-1
          for (int j = p - 2; j >= 0; --j)
            value[j] = ((j + 1) * value[j] + (p - j - 1) * (j > 0 ? value[j - 1] : 0.0)) / (p - 1);
        for (int d = 0; d < 3; ++d)
          for (int i = 0; i < grid[d]; ++i)
          {
            std::complex<double> sum = 0;
            for (int j = 0; j < order - 1; ++j)
              sum += value[j] * std::polar(1.0, FC_2PI * i * j / grid[d]);
            const double norm = std::norm(sum);
            alias[d][i] = norm > 1e-10 ? 1.0 / norm : 0.0; // zero at Nyquist for odd orders
          }
      }

      influence.assign(static_cast<std::size_t>(grid[0]) * grid[1] * grid[2], 0.0);
      std::size_t n = 0;
      for (int i = 0; i < grid[0]; ++i)
        for (int j = 0; j < grid[1]; ++j)
          for (int l = 0; l < grid[2]; ++l, ++n)
          {
            const double k2 = ksq[0][i] + ksq[1][j] + ksq[2][l];
            if (k2 == 0)
              continue;
            const double w = w2[0][i] * w2[1][j] * w2[2][l];
            const double sum = alias[0][i] * alias[1][j] * alias[2][l];
            const double green = FC_4PI * std::exp(-k2 / (4 * alpha * alpha)) / k2;
            influence[n] = spme ? green * sum : green * w / (sum * sum);
          }
    }

    // mesh points and B-spline weights of one atom
    void Electrostatic_pppm::stencil(const Vector3d<double> &r, int index[3][max_order], double weight[3][max_order],
                                     double derivative[3][max_order]) const
    {
      const double pos[3] = {r.x, r.y, r.z};
      const double length[3] = {box_size.x, box_size.y, box_size.z};
      for (int d = 0; d < 3; ++d)
      {
        const double u = pos[d] / length[d] * grid[d];
        const int base = static_cast<int>(std::floor(u - 0.5 * order)) + 1; // first mesh point
        const double f = u - 0.5 * order + 1 - base;                        // in [0, 1)
        double *w = weight[d];
        // cardinal B-spline recursion: w[j] = M_order(f + order - 1 - j)
        w[0] = 1 - f;
        w[1] = f;
        for (int p = 3; p <= order; ++p)
        {
          if (p == order && derivative) // M_n'(u) = M_{n-1}(u) - M_{n-1}(u - 1)
            for (int j = 0; j < order; ++j)
              derivative[d][j] = (j > 0 ? w[j - 1] : 0.0) - (j < order - 1 ? w[j] : 0.0);
          const double div = 1.0 / (p - 1);
          w[p - 1] = div * f * w[p - 2];
          for (int j = p - 2; j > 0; --j)
            w[j] = div * ((f + p - 1 - j) * w[j - 1] + (j + 1 - f) * w[j]);
          w[0] = div * (1 - f) * w[0];
        }
        if (derivative && order == 2)
        {
          derivative[d][0] = -1;
          derivative[d][1] = 1;
        }
        for (int j = 0; j < order; ++j)
          index[d][j] = ((base + j) % grid[d] + grid[d]) % grid[d];
      }
    }

    void Electrostatic_pppm::charge_transform(std::vector<std::complex<double>> &rho, Vector3d<double> &dipole_sum) const
    {
      const auto &pos = atom_data->atom_struct_owned.position;
      rho.assign(influence.size(), {0.0, 0.0});
      dipole_sum = {0, 0, 0};
      int index[3][max_order];
      double w[3][max_order];
      for (std::size_t a = 0; a < pos.size(); ++a)
      {
        const double q = atom_data->atom_type_params.charge[atom_data->atom_struct_owned.type[a]];
        dipole_sum += q * pos[a];
        stencil(pos[a], index, w);
        for (int i = 0; i < order; ++i)
          for (int j = 0; j < order; ++j)
          {
            const std::size_t row = (static_cast<std::size_t>(index[0][i]) * grid[1] + index[1][j]) * grid[2];
            const double qxy = q * w[0][i] * w[1][j];
            for (int l = 0; l < order; ++l)
              rho[row + index[2][l]] += qxy * w[2][l];
          }
      }
      fft3d(rho, grid[0], grid[1], grid[2], -1);
    }

    void Electrostatic_pppm::calculate_acceleration()
    {
      FC_OBJECT_VERIFY_SETTINGS
      setup_mesh();

      std::vector<std::complex<double>> rho;
      Vector3d<double> dipole_sum;
      charge_transform(rho, dipole_sum);

      const double volume = box_size.x * box_size.y * box_size.z;
      const double prefactor = k_electrostatic / volume;
      const std::size_t total = influence.size();

      // field E(k) = -i k phi(k). The virial is summed on the way.
      std::vector<std::complex<double>> field[3];
      if (spme) // analytic differentiation: only the potential is needed
        field[0].resize(total);
      else
        for (auto &f : field)
          f.resize(total);
      double virial = 0;
      Vector3d<double> diag{0, 0, 0};
      std::size_t n = 0;
      for (int i = 0; i < grid[0]; ++i)
        for (int j = 0; j < grid[1]; ++j)
          for (int l = 0; l < grid[2]; ++l, ++n)
          {
            const double k2 = ksq[0][i] + ksq[1][j] + ksq[2][l];
            const double e_k = influence[n] * std::norm(rho[n]);
            virial += e_k * (1.0 - k2 / (2 * alpha * alpha));
            if (k2 > 0)
            {
              const double c = 2.0 * (1.0 / k2 + 1.0 / (4 * alpha * alpha));
              diag.x += e_k * (1.0 - c * ksq[0][i]);
              diag.y += e_k * (1.0 - c * ksq[1][j]);
              diag.z += e_k * (1.0 - c * ksq[2][l]);
            }
            const auto phi = prefactor * influence[n] * rho[n];
            if (spme)
            {
              field[0][n] = phi;
              continue;
            }
            const std::complex<double> minus_i_phi(phi.imag(), -phi.real());
            field[0][n] = kvec[0][i] * minus_i_phi;
            field[1][n] = kvec[1][j] * minus_i_phi;
            field[2][n] = kvec[2][l] * minus_i_phi;
          }
      for (auto &f : field)
        if (!f.empty())
          fft3d(f, grid[0], grid[1], grid[2], +1);

      const double dipole_coef = k_electrostatic * FC_4PI / ((1.0 + 2.0 * epsilon_dipole) * volume);
      if (atom_data->get_pressure_process())
      {
        virial *= 0.5 * prefactor;
        diag = (0.5 * prefactor) * diag;
        if (dipole)
          virial += 0.5 * dipole_coef * (dipole_sum * dipole_sum);
        atom_data->virialForce += virial;
        if (dipole)
        {
          const double half_m2 = 0.5 * dipole_coef * (dipole_sum * dipole_sum);
          diag.x += half_m2 - dipole_coef * dipole_sum.x * dipole_sum.x;
          diag.y += half_m2 - dipole_coef * dipole_sum.y * dipole_sum.y;
          diag.z += half_m2 - dipole_coef * dipole_sum.z * dipole_sum.z;
        }
        atom_data->virialDiagForce += diag;
      }

      const auto &pos = atom_data->atom_struct_owned.position;
      const int pos_size = static_cast<int>(pos.size());
#ifdef CAVIAR_WITH_OPENMP
#pragma omp parallel for
#endif
      for (int a = 0; a < pos_size; ++a)
      {
        const auto type = atom_data->atom_struct_owned.type[a];
        const double q = atom_data->atom_type_params.charge[type];
        int index[3][max_order];
        double w[3][max_order];
        double dw[3][max_order];
        stencil(pos[a], index, w, spme ? dw : nullptr);
        double ex = 0, ey = 0, ez = 0;
        for (int i = 0; i < order; ++i)
          for (int j = 0; j < order; ++j)
          {
            const std::size_t row = (static_cast<std::size_t>(index[0][i]) * grid[1] + index[1][j]) * grid[2];
            const double wxy = w[0][i] * w[1][j];
            if (spme)
            {
              for (int l = 0; l < order; ++l)
              {
                const double phi = field[0][row + index[2][l]].real();
                ex -= phi * dw[0][i] * w[1][j] * w[2][l] * grid[0] / box_size.x;
                ey -= phi * w[0][i] * dw[1][j] * w[2][l] * grid[1] / box_size.y;
                ez -= phi * wxy * dw[2][l] * grid[2] / box_size.z;
              }
              continue;
            }
            for (int l = 0; l < order; ++l)
            {
              const double weight = wxy * w[2][l];
              const std::size_t m = row + index[2][l];
              ex += weight * field[0][m].real();
              ey += weight * field[1][m].real();
              ez += weight * field[2][m].real();
            }
          }
        Vector3d<double> force = q * Vector3d<double>{ex, ey, ez};
        if (dipole)
          force -= (q * dipole_coef) * dipole_sum;
        atom_data->atom_struct_owned.acceleration[a] += force * atom_data->atom_type_params.mass_inv[type];
      }
    }

    // reciprocal, self and dipole energy, as electrostatic_ewald_k::energy()
    double Electrostatic_pppm::energy()
    {
      FC_OBJECT_VERIFY_SETTINGS
      setup_mesh();

      std::vector<std::complex<double>> rho;
      Vector3d<double> dipole_sum;
      charge_transform(rho, dipole_sum);

      const double volume = box_size.x * box_size.y * box_size.z;
      double e = 0;
      for (std::size_t n = 0; n < influence.size(); ++n)
        e += influence[n] * std::norm(rho[n]);
      e *= 0.5 * k_electrostatic / volume;

      double q2 = 0;
      for (auto type : atom_data->atom_struct_owned.type)
        q2 += std::pow(atom_data->atom_type_params.charge[type], 2);
      e -= k_electrostatic * alpha * FC_PIS_INV * q2;

      if (dipole)
        e += 0.5 * k_electrostatic * FC_4PI / ((1.0 + 2.0 * epsilon_dipole) * volume) * (dipole_sum * dipole_sum);
      return e;
    }

  } // force_field
}
