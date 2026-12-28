//========================================================================
// This file is part of the CAVIAR package, distributed under the GNU Lesser
// General Public License version 3.0 or later (see LICENSE).
//========================================================================

#pragma once

#include "caviar/objects/force_field.hpp"

#include <complex>
#include <vector>

namespace caviar
{
  namespace force_field
  {
    /**
     * Reciprocal-space part of the Ewald sum on a mesh (particle-particle
     * particle-mesh, ik differentiation). It replaces electrostatic_ewald_k;
     * the real-space part is still electrostatic_ewald_r, with the same alpha.
     * Orthorhombic periodic boxes, one MPI process. No slab geometry.
     */
    class Electrostatic_pppm : public Force_field
    {
    public:
      Electrostatic_pppm(class CAVIAR *);
      ~Electrostatic_pppm() {};

      bool read(class caviar::interpreter::Parser *);
      void verify_settings();
      void calculate_acceleration();
      double energy();

    protected:
      // true: smooth particle mesh Ewald (electrostatic_pme), with deconvolution
      // by the B-spline factors and analytic differentiation of the splines
      bool spme{false};
      int order;

    private:
      static constexpr int max_order = 7;

      void setup_mesh();
      void stencil(const Vector3d<double> &r, int index[3][max_order], double weight[3][max_order],
                   double derivative[3][max_order] = nullptr) const;
      // spreads the charges and returns their transform and the dipole sum
      void charge_transform(std::vector<std::complex<double>> &rho, Vector3d<double> &dipole_sum) const;

      double k_electrostatic, alpha, epsilon_dipole;
      bool dipole;
      int grid[3];

      // recomputed when the box changes
      bool mesh_ready;
      Vector3d<double> box_size;
      std::vector<double> influence; // Green's function times 4 pi
      std::vector<double> kvec[3];   // wave vectors used for the gradient
      std::vector<double> ksq[3];    // squared wave vectors
    };
    /** Smooth particle mesh Ewald (Essmann et al. 1995), as used by GROMACS. */
    class Electrostatic_pme : public Electrostatic_pppm
    {
    public:
      Electrostatic_pme(class CAVIAR *fptr);
    };
  } // force_field
}
