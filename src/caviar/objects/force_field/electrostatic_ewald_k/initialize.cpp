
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

#include "caviar/objects/force_field/electrostatic_ewald_k.hpp"
#include "caviar/utility/interpreter_io_headers.hpp"
#include "caviar/objects/atom_data.hpp"
#include "caviar/objects/domain.hpp"
#include "caviar/utility/macro_constants.hpp"

#include <cmath>
#include <iomanip>

namespace caviar
{

  namespace force_field
  {

    void Electrostatic_ewald_k::initialize()
    {
      // the k vectors and prefactors have to follow the box (e.g. with a barostat)
      const auto size = domain->size_global;
      const bool first_time = !calculated_once;
      if (first_time || size.x != box_size.x || size.y != box_size.y || size.z != box_size.z)
      {
        calculated_once = true;
        box_size = size;

        const auto bc = domain->boundary_condition;
        const auto bc_sum = bc.x + bc.y + bc.z;
        if (first_time && bc_sum < 2)
          output->warning("Electrostatic_ewald_k:: domain boundary "
                          "condition has to be periodic in at least two dimensions. It doesn't "
                          "affect 'Electrostatic_ewald_k' but it will affect 'Electrostatic_ewald_r'.");
        if (first_time && bc_sum == 2 && slab_geometry == false)
        {
          output->warning(" Note that an ewald slab correction is needed to gain "
                          "correct results when there's two dim. periodic boundary condition.");
        }

        lx = domain->size_global.x;
        ly = domain->size_global.y;
        lz = domain->size_global.z;

        if (slab_geometry)
        {
          if (slab_normal_axis == 0)
            lx = slab_lz;
          if (slab_normal_axis == 1)
            ly = slab_lz;
          if (slab_normal_axis == 2)
            lz = slab_lz;

          bool inconsistency = true;
          if ((bc.x == 0) && (slab_normal_axis == 0))
            inconsistency = false;
          if ((bc.y == 0) && (slab_normal_axis == 1))
            inconsistency = false;
          if ((bc.z == 0) && (slab_normal_axis == 2))
            inconsistency = false;

          if (first_time && inconsistency)
            output->warning(" There's an inconsistency between 'slab_normal_axis' "
                            "and boundary condition. 'slab_normal_axis' should be non-periodic");
        }

        lx_inv = 1.0 / lx;
        ly_inv = 1.0 / ly;
        lz_inv = 1.0 / lz;
        l_xyz_inv = 1.0 / (lx * ly * lz);

        make_k_vectors();

        if (dipole)
        {
          dipole_coef = k_electrostatic * FC_4PI * l_xyz_inv / (1 + 2.0 * epsilon_dipole);
        }
      }

      if (dipole)
        calculate_dipole_sum();

      calculate_potential_k_coef_cmplx();
    }

    void Electrostatic_ewald_k::calculate_dipole_sum()
    {
      const auto &pos = atom_data->atom_struct_owned.position;
      dipole_sum = Vector3d<double>{0, 0, 0};
#ifdef CAVIAR_WITH_OPENMP
      // #pragma omp parallel for reduction (+:dipole_sum) //weird error in gavazang compiler but no error in my laptop
      //   error: ‘caviar::force_field::Electrostatic_ewald_k::dipole_sum’ is not a variable in clause ‘reduction’
#endif
      for (unsigned int j = 0; j < pos.size(); ++j)
      {

#ifdef CAVIAR_WITH_MPI
        if (atom_data->atom_struct_owned.mpi_rank[j] != my_mpi_rank)
          continue;
#endif

        const auto type_j = atom_data->atom_struct_owned.type[j];
        const auto charge_j = atom_data->atom_type_params.charge[type_j];
        dipole_sum += charge_j * pos[j];
      }
      dipole_field_vector = -dipole_sum * dipole_coef;
    }

    void Electrostatic_ewald_k::calculate_half_space_phases(const Vector3d<double> &r, double *re, double *im) const
    {
      // exp(i k.r) = ex^kx * ey^ky * ez^kz, so only three sin/cos pairs are
      // needed per position. The powers are built by repeated multiplication.
      thread_local std::vector<std::complex<double>> ex, ey, ez;
      const auto powers = [](std::vector<std::complex<double>> &e, int k_max, double angle)
      {
        e.resize(2 * k_max + 1);
        const std::complex<double> step(std::cos(angle), std::sin(angle));
        e[k_max] = 1.0;
        for (int m = 1; m <= k_max; ++m)
        {
          e[k_max + m] = e[k_max + m - 1] * step;
          e[k_max - m] = std::conj(e[k_max + m]);
        }
      };
      powers(ex, kx_max, FC_2PI * lx_inv * r.x);
      powers(ey, ky_max, FC_2PI * ly_inv * r.y);
      powers(ez, kz_max, FC_2PI * lz_inv * r.z);

      // Same order as in make_k_vectors(), starting just after k = 0.
      int n = 0;
      for (int kx = 0; kx <= kx_max; ++kx)
      {
        for (int ky = (kx == 0 ? 0 : -ky_max); ky <= ky_max; ++ky)
        {
          const auto exy = ex[kx_max + kx] * ey[ky_max + ky];
          const double a = exy.real(), b = exy.imag();
          for (int kz = (kx == 0 && ky == 0 ? 1 : -kz_max); kz <= kz_max; ++kz, ++n)
          {
            const auto z = ez[kz_max + kz];
            re[n] = a * z.real() - b * z.imag();
            im[n] = a * z.imag() + b * z.real();
          }
        }
      }
    }

    void Electrostatic_ewald_k::calculate_potential_k_coef_cmplx()
    {
      const auto &pos = atom_data->atom_struct_owned.position;
      const int pos_size = static_cast<int>(pos.size());
      const int half = n_k_vectors / 2;
      std::vector<double> sum_re(half, 0.0), sum_im(half, 0.0);

#ifdef CAVIAR_WITH_OPENMP
#pragma omp parallel
#endif
      {
        std::vector<double> re(half), im(half), my_re(half, 0.0), my_im(half, 0.0);
#ifdef CAVIAR_WITH_OPENMP
#pragma omp for nowait
#endif
        for (int j = 0; j < pos_size; ++j)
        {
#ifdef CAVIAR_WITH_MPI
          if (atom_data->atom_struct_owned.mpi_rank[j] != my_mpi_rank)
            continue;
#endif
          const auto type_j = atom_data->atom_struct_owned.type[j];
          const auto charge_j = atom_data->atom_type_params.charge[type_j];
          calculate_half_space_phases(pos[j], re.data(), im.data());
          for (int n = 0; n < half; ++n)
          {
            my_re[n] += charge_j * re[n];
            my_im[n] += charge_j * im[n];
          }
        }
#ifdef CAVIAR_WITH_OPENMP
#pragma omp critical
#endif
        for (int n = 0; n < half; ++n)
        {
          sum_re[n] += my_re[n];
          sum_im[n] += my_im[n];
        }
      }

      // the charges are real, so S(-k) = conj(S(k))
      potential_k_coef_cmplx.resize(n_k_vectors);
      for (int n = 0; n < half; ++n)
      {
        potential_k_coef_cmplx[half + n] = {sum_re[n], sum_im[n]};
        potential_k_coef_cmplx[half - 1 - n] = {sum_re[n], -sum_im[n]};
      }
    }

    void Electrostatic_ewald_k::calculate_alpha()
    {
      /*
        output->info("Electrostatic_ewald_k: calculate_alpha");
        int sum_of_setup = static_cast<int>(by_alpha) + static_cast<int>(by_accuracy)
                          + static_cast<int>(by_cutoff_r) ;
        if (sum_of_setup > 1) error->all("Electrostatic_ewald_k::calculate: accuracy, cutoff and alpha cannot be set together.");
        if (sum_of_setup == 0) error->all("Electrostatic_ewald_k::calculate: accuracy or cutoff or alpha has to be set.");
        if (by_alpha) {
          error->all("Electrostatic_ewald_k::calculate_alpha: not developed yet. a  cutoff formula");
        }
        if (by_cutoff_r) {
          // W. Smith, Information Quarterly for Computer Simulation of Condensed Phases, 21 (1986) 37
          alpha = 3.5 / cutoff_r;
          error->all("Electrostatic_ewald_k::calculate_alpha: not developed yet");
        }
        if (by_accuracy) {
          if (domain==nullptr) error->all("Electrostatic_ewald_k::calculate: domain_set = nullptr");
          if (neighborlist==nullptr) error->all("Electrostatic_ewald_k::calculate: neighborlist = nullptr");
          cutoff_r = neighborlist -> cutoff;
          const auto no_bins = neighborlist -> no_bins;

          double ln_accuracy = std::log(accuracy);
          double no_bins_mean = (1.0/3.0)*(no_bins.x + no_bins.y + no_bins.z);
          // J. Perram, H. Petersen and S. De Leeuw, Mol. Phys. 65 (1988) 875.
          // there's a modification by no basis, which is the mean of no_bins that used.
          // in the paper there's : alpha = no_bins * std::sqrt(...)
          alpha =  no_bins_mean * std::sqrt (-ln_accuracy);
          double P_inv = 1.0 / M_PI;
          kx_max = - no_bins.x * P_inv * ln_accuracy;
          ky_max = - no_bins.y * P_inv * ln_accuracy;
          kz_max = - no_bins.z * P_inv * ln_accuracy;
          //
        }*/
    }

    void Electrostatic_ewald_k::make_k_vectors()
    {

      k_vector.clear();
      k_vector_sq.clear();
      field_k_coef.clear();

      // k_vector.reserve(n_k_vectors);
      // k_vector_sq.reserve(n_k_vectors);
      // field_k_coef.reserve(n_k_vectors);

      const auto alpha_sq = alpha * alpha;
      const auto four_alpha2_inv = 1.0 / (4.0 * alpha_sq);

      //  XXX Do Not Parallel this part. The vectors have to be made in order
      for (auto kx = -kx_max; kx <= kx_max; ++kx)
      {
        for (auto ky = -ky_max; ky <= ky_max; ++ky)
        {
          for (auto kz = -kz_max; kz <= kz_max; ++kz)
          {

            Vector3d<double> k_vec{FC_2PI * kx * lx_inv, FC_2PI * ky * ly_inv, FC_2PI * kz * lz_inv};

            const auto k_vec_sq = k_vec * k_vec;
            if (k_vec_sq == 0)
              continue;

            auto k_vec_sq_inv = 1.0 / k_vec_sq;

            k_vector.emplace_back(k_vec);
            k_vector_sq.emplace_back(k_vec_sq);
            field_k_coef.emplace_back(k_vec_sq_inv * std::exp(-k_vec_sq * four_alpha2_inv));
          }
        }
      }

      // The loops above include both ends: (2*k_max+1)^3 - 1 vectors.
      n_k_vectors = static_cast<int>(k_vector.size());
    }

  } // force_field

}
