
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
#include "caviar/utility/macro_constants.hpp"

#include <cmath>
#include <iomanip>
#include <complex>

namespace caviar
{

  namespace force_field
  {

    Electrostatic_ewald_k::Electrostatic_ewald_k(CAVIAR *fptr) : Force_field{fptr},
                                                                 k_electrostatic{1.0}
    {
      FC_OBJECT_INITIALIZE_INFO

      initialized = false;
      calculated_once = false;
      dipole = false;
      epsilon_dipole = 1.0;
      kx_max = 1;
      ky_max = 1;
      kz_max = 1;
      slab_geometry = false;
      slab_normal_axis = 2;
      slab_lz = 1.0;
    }

    bool Electrostatic_ewald_k::read(caviar::interpreter::Parser *parser)
    {
      FC_OBJECT_READ_INFO
      bool in_file = true;

      while (true)
      {
        GET_A_TOKEN_FOR_CREATION
        auto t = token.string_value;
        FC_OBJECT_READ_INFO_STR
        if (string_cmp(t, "k_max"))
        {
          int k_max = 1;
          GET_OR_CHOOSE_A_INT(k_max, "", "")
          if (k_max < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "'k_max' have to non-negative.");
          kx_max = ky_max = kz_max = k_max;
        }
        else if (string_cmp(t, "kx_max"))
        {
          GET_OR_CHOOSE_A_INT(kx_max, "", "")
          if (kx_max < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "'kx_max' have to non-negative.");
        }
        else if (string_cmp(t, "ky_max"))
        {
          GET_OR_CHOOSE_A_INT(ky_max, "", "")
          if (ky_max < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "'ky_max' have to non-negative.");
        }
        else if (string_cmp(t, "kz_max"))
        {
          GET_OR_CHOOSE_A_INT(kz_max, "", "")
          if (kz_max < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "'kz_max' have to non-negative.");
        }
        else if (string_cmp(t, "slab_normal_axis"))
        {
          slab_geometry = true;
          const auto t = parser->get_val_token();
          if (t.kind == caviar::interpreter::Kind::identifier)
          {
            const auto ts = t.string_value;
            slab_normal_axis = -1;
            if (string_cmp(ts, "x"))
              slab_normal_axis = 0;
            if (string_cmp(ts, "y"))
              slab_normal_axis = 1;
            if (string_cmp(ts, "z"))
              slab_normal_axis = 2;
            if (slab_normal_axis == -1)
              error->all(FC_FILE_LINE_FUNC_PARSE, "expected 'x' or 'y' or 'z' for axis.");
          }
        }
        else if (string_cmp(t, "k_electrostatic"))
        {
          GET_OR_CHOOSE_A_REAL(k_electrostatic, "", "")
          if (k_electrostatic < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "'k_electrostatic' has to be non-negative.");
        }
        else if (string_cmp(t, "epsilon_dipole"))
        {
          GET_OR_CHOOSE_A_REAL(epsilon_dipole, "", "")
          if (epsilon_dipole < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "'epsilon_dipole' has to be non-negative.");
          dipole = true;
        }
        else if (string_cmp(t, "slab_lz") || string_cmp(t, "slab_thickness"))
        {
          slab_geometry = true;
          GET_OR_CHOOSE_A_REAL(slab_lz, "", "")
          if (slab_lz < 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "slab_lz have to non-negative.");
        }
        else if (string_cmp(t, "alpha"))
        {
          GET_OR_CHOOSE_A_REAL(alpha, "", "")
          if (alpha < 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "alpha have to non-negative.");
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

    void Electrostatic_ewald_k::verify_settings()
    {
      FC_NULLPTR_CHECK(atom_data)
      FC_NULLPTR_CHECK(domain)
      my_mpi_rank = atom_data->get_mpi_rank();

      unsigned atom_data_type_max = 0;
      for (auto &&t : atom_data->atom_struct_owned.type)
      {
        if (atom_data_type_max < t)
          atom_data_type_max = t;
      }
    }

    void Electrostatic_ewald_k::calculate_acceleration()
    {
      FC_OBJECT_VERIFY_SETTINGS

      initialize();

      /* XXX working scheme but of order N^2
        const auto &pos = atom_data -> atom_struct_owned.position;
        for (unsigned int i=0;i<pos.size();++i) {
        const auto type_i = atom_data -> atom_struct_owned.type [i] ;
        const auto charge_i = atom_data -> atom_type_params.charge [ type_i ];
        const auto mass_inv_i = atom_data -> atom_type_params.mass_inv [ type_i ];
        Vector3d<double> sum_j {0,0,0};
        for (unsigned int j=0;j<pos.size();++j) {

          const auto type_j = atom_data -> atom_struct_owned.type [j] ;
          const auto charge_j = atom_data -> atom_type_params.charge [ type_j ];
          const auto r_ij = pos[i] - pos[j];
          Vector3d<double> sum_k {0,0,0};
          for (int k = 0; k<n_k_vectors; ++k) {
            sum_k += FC_4PI * field_k_coef[k] * k_vector[k] * std::sin(k_vector[k]*r_ij);
          }
          sum_j += charge_j * sum_k;
        }
        const auto force =  k_electrostatic * charge_i * l_xyz_inv * sum_j;
        atom_data -> atom_struct_owned.acceleration[i] += force * mass_inv_i;
        }
      */

      // XXX Working scheme of the order N. Best one.
      // k and -k give the same force, so only half of the k vectors are summed.
      const auto &pos = atom_data->atom_struct_owned.position;
      const int pos_size = static_cast<int>(pos.size());
      const int half = n_k_vectors / 2;
      const bool get_pressure_process = atom_data->get_pressure_process();

      // coef[n] * S(k_n), shared by all atoms
      std::vector<double> c_re(half), c_im(half), kx(half), ky(half), kz(half);
      for (int n = 0; n < half; ++n)
      {
        const int k = half + n;
        c_re[n] = field_k_coef[k] * potential_k_coef_cmplx[k].real();
        c_im[n] = field_k_coef[k] * potential_k_coef_cmplx[k].imag();
        kx[n] = k_vector[k].x;
        ky[n] = k_vector[k].y;
        kz[n] = k_vector[k].z;
      }

#ifdef CAVIAR_WITH_OPENMP
#pragma omp parallel
#endif
      {
        std::vector<double> re(half), im(half);
#ifdef CAVIAR_WITH_OPENMP
#pragma omp for
#endif
        for (int i = 0; i < pos_size; ++i)
        {
#ifdef CAVIAR_WITH_MPI
          if (atom_data->atom_struct_owned.mpi_rank[i] != my_mpi_rank)
            continue;
#endif
          const auto type_i = atom_data->atom_struct_owned.type[i];
          const auto charge_i = atom_data->atom_type_params.charge[type_i];
          const auto mass_inv_i = atom_data->atom_type_params.mass_inv[type_i];

          calculate_half_space_phases(pos[i], re.data(), im.data());
          double fx = 0, fy = 0, fz = 0;
          for (int n = 0; n < half; ++n)
          {
            const double w = c_re[n] * im[n] - c_im[n] * re[n]; // Im(conj(S) exp(ik.r))
            fx += kx[n] * w;
            fy += ky[n] * w;
            fz += kz[n] * w;
          }
          auto force = (2.0 * k_electrostatic * charge_i * l_xyz_inv * FC_4PI) * Vector3d<double>{fx, fy, fz};

          if (dipole)
          {
            force += charge_i * dipole_field_vector;
          }

          atom_data->atom_struct_owned.acceleration[i] += force * mass_inv_i;
        }
      }

      // Reciprocal-space virial: sum_k E(k) (1 - k^2 / (2 alpha^2)), where E(k)
      // is the energy of one k vector. It is added to the trace of the virial.
      if (get_pressure_process)
      {
        double virial = 0;
        Vector3d<double> diag{0, 0, 0};
        for (int n = 0; n < half; ++n)
        {
          const int k = half + n;
          const double e_k = FC_4PI * k_electrostatic * l_xyz_inv * field_k_coef[k] * std::norm(potential_k_coef_cmplx[k]);
          virial += e_k * (1.0 - k_vector_sq[k] / (2.0 * alpha * alpha));
          const double c = 2.0 * (1.0 / k_vector_sq[k] + 1.0 / (4.0 * alpha * alpha));
          diag.x += e_k * (1.0 - c * k_vector[k].x * k_vector[k].x);
          diag.y += e_k * (1.0 - c * k_vector[k].y * k_vector[k].y);
          diag.z += e_k * (1.0 - c * k_vector[k].z * k_vector[k].z);
        }
        if (dipole) // equal to the dipole energy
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
      //*/

      // XXX Working scheme of the order N.
      /*
        const auto &pos = atom_data -> atom_struct_owned.position;
        static std::complex<double> ii(0.0, 1.0);

        for (unsigned int i=0;i<pos.size();++i) {
          const auto type_i = atom_data -> atom_struct_owned.type [i] ;
          const auto charge_i = atom_data -> atom_type_params.charge [ type_i ];
          const auto mass_inv_i = atom_data -> atom_type_params.mass_inv [ type_i ];

          std::complex<double> sum_kx (0.0, 0.0);
          std::complex<double> sum_ky (0.0, 0.0);
          std::complex<double> sum_kz (0.0, 0.0);

          for (int k = 0; k<n_k_vectors; ++k) {

            const auto sum_j_c = std::conj(potential_k_coef_cmplx[k]);
            const auto c = field_k_coef[k] * sum_j_c * std::exp(ii*(k_vector[k]*pos[i]));
            sum_kx += k_vector[k].x * c;
            sum_ky += k_vector[k].y * c;
            sum_kz += k_vector[k].z * c;

          }

          const double sum_jx = std::imag(sum_kx);
          const double sum_jy = std::imag(sum_ky);
          const double sum_jz = std::imag(sum_kz);

          Vector3d<double> sv {sum_jx, sum_jy, sum_jz};

          const auto sum = FC_4PI *  sv ;

          const auto force =  k_electrostatic * charge_i * l_xyz_inv * sum;
          atom_data -> atom_struct_owned.acceleration[i] += force * mass_inv_i;

        }

      */

      // XXX Scheme using field functions.
      /*
       const auto &pos = atom_data -> atom_struct_owned.position;
       const unsigned pos_size = pos.size();

       for (unsigned i = 0; i < pos_size; ++i) {
         const auto pos_i = atom_data->atom_struct_owned.position [i];
         const auto type_i = atom_data -> atom_struct_owned.type [ i ];
         const auto charge_i = atom_data -> atom_type_params.charge [ type_i ];
         const auto mass_inv_i = atom_data -> atom_type_params.mass_inv [ type_i ];

         const auto force = charge_i * field (pos_i);  // working
     //    const auto force = charge_i * field (i);  // working
         atom_data -> atom_struct_owned.acceleration[i] += force * mass_inv_i;

       }

      */
    }

  } // force_field

}
