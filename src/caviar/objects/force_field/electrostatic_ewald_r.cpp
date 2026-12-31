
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

#include "caviar/objects/force_field/electrostatic_ewald_r.hpp"
#include "caviar/utility/interpreter_io_headers.hpp"
#include "caviar/objects/neighborlist.hpp"
#include "caviar/objects/atom_data.hpp"
#include "caviar/utility/macro_constants.hpp"

#include <cmath>
#include <iomanip>

namespace caviar
{

  namespace force_field
  {

    Electrostatic_ewald_r::Electrostatic_ewald_r(CAVIAR *fptr) : Force_field{fptr},
                                                                 k_electrostatic{1.0}
    {
      cutoff = 0; // 0: every pair of the neighbor list
      FC_OBJECT_INITIALIZE_INFO
      alpha = 1.0;
    }

    bool Electrostatic_ewald_r::read(caviar::interpreter::Parser *parser)
    {
      FC_OBJECT_READ_INFO
      bool in_file = true;

      while (true)
      {
        GET_A_TOKEN_FOR_CREATION
        auto t = token.string_value;
        FC_OBJECT_READ_INFO_STR
        if (string_cmp(t, "cutoff"))
        {
          GET_OR_CHOOSE_A_REAL(cutoff, "", "")
          if (cutoff < 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "Force field cutoff have to non-negative.");
        }
        else if (string_cmp(t, "k_electrostatic"))
        {
          GET_OR_CHOOSE_A_REAL(k_electrostatic, "", "")
          if (k_electrostatic < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "k_electrostatic has to be non-negative.");
        }
        else if (string_cmp(t, "alpha"))
        {
          GET_OR_CHOOSE_A_REAL(alpha, "", "")
          if (alpha < 0.0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "alpha have to non-negative.");
        }
        else if (string_cmp(t, "lambda"))
        {
          GET_A_STDVECTOR_STDVECTOR_REAL_ELEMENT_R(lambda, 1.0)
          if (vector_value < 0)
            error->all(FC_FILE_LINE_FUNC_PARSE, "Sigma have to be non-negative.");
          lambda_is_set = true;
        }
        else if (string_cmp(t, "set_neighborlist") || string_cmp(t, "neighborlist"))
        {
          FIND_OBJECT_BY_NAME(neighborlist, it)
          neighborlist = object_container->neighborlist[it->second.index];
        }
        else if (string_cmp(t, "table")) // 0: call erfc and exp for every pair
        {
          GET_OR_CHOOSE_A_INT(use_table, "", "")
        }
        else if (string_cmp(t, "set_atom_data") || string_cmp(t, "atom_data"))
        {
          FIND_OBJECT_BY_NAME(atom_data, it)
          atom_data = object_container->atom_data[it->second.index];
        }
        else
          FC_ERR_UNDEFINED_VAR(t)
      }

      return in_file;
    }

    void Electrostatic_ewald_r::verify_settings()
    {
      FC_NULLPTR_CHECK(atom_data)
      FC_NULLPTR_CHECK(neighborlist)
      my_mpi_rank = atom_data->get_mpi_rank();

      unsigned atom_data_type_max = 0;
      for (auto &&t : atom_data->atom_struct_owned.type)
      {
        if (atom_data_type_max < t)
          atom_data_type_max = t;
      }

      if (lambda_is_set)
      {
        if (lambda.size() <= atom_data_type_max)
          lambda.resize(atom_data_type_max + 1);
        for (unsigned int i = 0; i < lambda.size(); ++i)
        {
          if (lambda[i].size() <= atom_data_type_max)
            lambda[i].resize(atom_data_type_max + 1, 1.0);
        }
      }
    }

    // Table of (2 alpha / sqrt(pi) exp(-alpha^2 r^2) + erfc(alpha r) / r) / r^2
    // against r^2, read with linear interpolation. The relative error is below
    // 1e-6 (largest at the smallest distance); closer pairs are computed exactly.
    void Electrostatic_ewald_r::make_table()
    {
      if (!table.empty() && table_alpha == alpha && table_cutoff == cutoff)
        return;
      const std::size_t points = 65536;
      table_alpha = alpha;
      table_cutoff = cutoff;
      const double step = (cutoff * cutoff - table_start) / points;
      table_scale = 1.0 / step;
      table.resize(points + 2);
      for (std::size_t n = 0; n < points + 2; ++n)
      {
        const double s = table_start + n * step, r = std::sqrt(s);
        table[n] = (2 * alpha * FC_PIS_INV * std::exp(-alpha * alpha * s) + std::erfc(alpha * r) / r) / s;
      }
    }

    void Electrostatic_ewald_r::calculate_acceleration()
    {
      FC_OBJECT_VERIFY_SETTINGS

      // XXX Working scheme (neighlist) with both 'cell_list' and 'verlet_list'
      ///*
      const auto &pos = atom_data->atom_struct_owned.position;
      const unsigned pos_size = pos.size();
      const auto alpha_sq = alpha * alpha;
      const auto cutoff_sq = cutoff * cutoff;
      if (use_table && cutoff > 0)
        make_table();
      const bool tabulated = use_table && cutoff > 0;
      double virialLocal = 0, virial_x = 0, virial_y = 0, virial_z = 0;
      const auto &nlist = neighborlist->neighlist;
#ifdef CAVIAR_WITH_OPENMP
#pragma omp parallel for reduction(+ : virialLocal, virial_x, virial_y, virial_z)
#endif
      for (unsigned i = 0; i < pos_size; ++i)
      {
#ifdef CAVIAR_WITH_MPI
        if (atom_data->atom_struct_owned.mpi_rank[i] != my_mpi_rank)
          continue;
#endif
        const auto pos_i = atom_data->atom_struct_owned.position[i];
        const auto type_i = atom_data->atom_struct_owned.type[i];
        const auto charge_i = atom_data->atom_type_params.charge[type_i];
        const auto mass_inv_i = atom_data->atom_type_params.mass_inv[type_i];
        const int id_i = atom_data->atom_struct_owned.id[i];
        const auto mol_index_i = atom_data->atom_struct_owned.molecule_index[i];
        const bool may_exclude = lambda_is_set && mol_index_i >= 0;
        Vector3d<double> force_i{0, 0, 0};

        for (auto j : nlist[i])
        {
          const bool is_ghost = j >= pos_size;
          if (is_ghost)
            j -= pos_size;

          const auto rijml = (is_ghost ? atom_data->atom_struct_ghost.position[j] : pos[j]) - pos_i;
          const auto rijml_sq = rijml * rijml;
          if (rijml_sq == 0)
            continue;

          const int mol_index_j = may_exclude ? (is_ghost ? atom_data->atom_struct_ghost.molecule_index[j]
                                                          : atom_data->atom_struct_owned.molecule_index[j])
                                              : -1;
          const bool same_molecule = may_exclude && mol_index_i == mol_index_j;

          // Intramolecular pairs are always treated: their correction has no cutoff.
          if (cutoff > 0 && rijml_sq > cutoff_sq && !same_molecule)
            continue;

          const auto type_j = is_ghost ? atom_data->atom_struct_ghost.type[j] : atom_data->atom_struct_owned.type[j];
          const int id_j = is_ghost ? atom_data->atom_struct_ghost.id[j] : atom_data->atom_struct_owned.id[j];
          // Scaling of intramolecular pairs: 0 excludes the pair. Atoms that
          // are not part of a molecule have molecule_index -1.
          const double lambda_ij = same_molecule ? lambda[type_i][type_j] : 1.0;

          double sum_r_x;
          if (tabulated && lambda_ij == 1.0 && rijml_sq >= table_start && rijml_sq < cutoff_sq)
          {
            const double x = (rijml_sq - table_start) * table_scale;
            const auto n = static_cast<std::size_t>(x);
            sum_r_x = table[n] + (x - n) * (table[n + 1] - table[n]);
          }
          else
          {
            // The k-space sum contains every pair in full (erf part), so the
            // real-space part is erfc + (lambda - 1): -erf for an excluded pair.
            const auto rijml_norm = std::sqrt(rijml_sq);
            const auto screened = std::erfc(alpha * rijml_norm) + lambda_ij - 1.0;
            sum_r_x = (2 * alpha * FC_PIS_INV * std::exp(-alpha_sq * rijml_sq) + screened / rijml_norm) / rijml_sq;
          }

          const double forceCoef = -k_electrostatic * charge_i * atom_data->atom_type_params.charge[type_j] * sum_r_x;

          if (id_i < id_j)
          {
            virialLocal += -forceCoef * rijml_sq;
            virial_x += -forceCoef * rijml.x * rijml.x;
            virial_y += -forceCoef * rijml.y * rijml.y;
            virial_z += -forceCoef * rijml.z * rijml.z;
          }
          const auto force = forceCoef * rijml;
          force_i += force;

          if (!is_ghost)
          {
            const auto mass_inv_j = atom_data->atom_type_params.mass_inv[type_j];

#ifdef CAVIAR_WITH_OPENMP
#pragma omp atomic
            atom_data->atom_struct_owned.acceleration[j].x -= force.x * mass_inv_j;
#pragma omp atomic
            atom_data->atom_struct_owned.acceleration[j].y -= force.y * mass_inv_j;
#pragma omp atomic
            atom_data->atom_struct_owned.acceleration[j].z -= force.z * mass_inv_j;
#else
            atom_data->atom_struct_owned.acceleration[j] -= force * mass_inv_j;
#endif
          }
        }

#ifdef CAVIAR_WITH_OPENMP
#pragma omp atomic
        atom_data->atom_struct_owned.acceleration[i].x += force_i.x * mass_inv_i;
#pragma omp atomic
        atom_data->atom_struct_owned.acceleration[i].y += force_i.y * mass_inv_i;
#pragma omp atomic
        atom_data->atom_struct_owned.acceleration[i].z += force_i.z * mass_inv_i;
#else
        atom_data->atom_struct_owned.acceleration[i] += force_i * mass_inv_i;
#endif
      }
      //*/

      // XXX Working scheme (binlist) of  'cell_list'
      /*
        const auto &pos = atom_data -> atom_struct_owned.position;
        const unsigned pos_size = pos.size();
        const auto alpha_sq = alpha*alpha;

        const auto &binlist = neighborlist -> binlist;
        const auto &nb = neighborlist -> neigh_bin;


        for (unsigned i = 0; i < pos_size; ++i) {
          const auto pos_i = atom_data->atom_struct_owned.position [i];
          const auto type_i = atom_data -> atom_struct_owned.type [ i ];
          const auto charge_i = atom_data -> atom_type_params.charge [ type_i ];
          const auto mass_inv_i = atom_data -> atom_type_params.mass_inv [ type_i ];

          const auto nb_i = neighborlist -> neigh_bin_index (pos_i);
          for (unsigned nb_j = 0; nb_j < nb[nb_i].size(); ++nb_j) {
          const auto &nb_ij = nb[nb_i][nb_j];

          for (unsigned bl_i = 0; bl_i < binlist [nb_ij.x] [nb_ij.y] [nb_ij.z].size(); ++bl_i) {

            unsigned int j = binlist[nb_ij.x] [nb_ij.y] [nb_ij.z][bl_i];

            if (i>j) continue; // Works as multiplying a '0.5' to the sum. ...
            // ... We have to do this because  we use Newton's third law down there.
            //

            bool is_ghost = j >= pos_size;
            Vector3d<double> pos_j;
            double type_j;
            if (is_ghost) {
              j -= pos_size;
              pos_j = atom_data->atom_struct_ghost.position [j];
              type_j = atom_data->atom_struct_ghost.type [j];
            } else {
              pos_j = atom_data->atom_struct_owned.position [j];
              type_j = atom_data->atom_struct_owned.type [j];

            }

            const auto charge_j = atom_data -> atom_type_params.charge [ type_j ];
            const auto mass_inv_j = atom_data -> atom_type_params.mass_inv [ type_j ];
            const auto r_ij = pos_i - pos_j;

            if (r_ij.x==0 && r_ij.y==0 && r_ij.z==0) continue;

            const auto rijml = r_ij;
            const auto rijml_sq = rijml*rijml;
            const auto rijml_norm = std::sqrt(rijml_sq);
            const auto erfc_arg = alpha*rijml_norm;

            //if (erfc_arg > erfc_cutoff) continue;

            const auto sum_r = (2*alpha*FC_PIS_INV*std::exp(-alpha_sq*rijml_sq)
                             + std::erfc(erfc_arg) / rijml_norm )*(rijml/rijml_sq);

            const auto force =  k_electrostatic * charge_i * charge_j *sum_r;

            atom_data -> atom_struct_owned.acceleration[i] += force * mass_inv_i;
            if (!is_ghost)
              atom_data -> atom_struct_owned.acceleration[j] -= force * mass_inv_j;

          }
          }
        }
      */

      // XXX Working Scheme using field functions. Only 'binlist' field works.
      /*
       const auto &pos = atom_data -> atom_struct_owned.position;
       const unsigned pos_size = pos.size();

       for (unsigned i = 0; i < pos_size; ++i) {
         const auto pos_i = atom_data->atom_struct_owned.position [i];
         const auto type_i = atom_data -> atom_struct_owned.type [ i ];
         const auto charge_i = atom_data -> atom_type_params.charge [ type_i ];
         const auto mass_inv_i = atom_data -> atom_type_params.mass_inv [ type_i ];

         const auto force = charge_i * field (pos_i); // Working (binlist)
     //    const auto force = charge_i * field (i); // XXX (neighlist) won't work
         atom_data -> atom_struct_owned.acceleration[i] += force * mass_inv_i;

       }

      */
      atom_data->virialForce += virialLocal;
      atom_data->virialDiagForce += Vector3d<double>{virial_x, virial_y, virial_z};
    }

  } // force_field

}
