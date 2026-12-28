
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

#include "caviar/objects/atom_data.hpp"
#include "caviar/interpreter/communicator.hpp"
#include "caviar/objects/domain.hpp"

#include <algorithm>

namespace caviar
{

  // True if the set of ghosts is still complete: nothing has moved farther than
  // ghost_reuse_distance since they were chosen, and the box is the same.
  // Atoms are only wrapped back into the box when this is false (see
  // exchange_owned_single_md_domain), so in between they may be slightly outside.
  bool Atom_data::ghosts_are_reusable()
  {
#ifdef CAVIAR_WITH_MPI
    return false;
#else
    const auto &pos = atom_struct_owned.position;
    const auto size = domain->size_global;
    if (ghost_reuse_distance <= 0 || pos.size() != ghost_reference.size() ||
        size.x != ghost_box.x || size.y != ghost_box.y || size.z != ghost_box.z)
      return false;

    const double limit = ghost_reuse_distance * ghost_reuse_distance;
    for (std::size_t i = 0; i < pos.size(); ++i)
    {
      const auto moved = pos[i] - ghost_reference[i];
      if (moved * moved > limit)
        return false;
    }
    return true;
#endif
  }

  // moves the existing ghosts with their atoms
  bool Atom_data::reuse_ghosts()
  {
    if (!ghosts_are_reusable())
      return false;
    const auto &pos = atom_struct_owned.position;

    for (std::size_t k = 0; k < ghost_parent.size(); ++k)
    {
      const auto i = ghost_parent[k];
      atom_struct_ghost.position[k] = pos[i] + ghost_shift[k];
      if (make_ghost_velocity)
        atom_struct_ghost.velocity[k] = atom_struct_owned.velocity[i];
    }
    return true;
  }

  void Atom_data::exchange_ghost_single_md_domain(long) // timestep
  {
#if defined(CAVIAR_SINGLE_MPI_MD_DOMAIN)
    if (domain->me != 0)
      return;
#endif

    if (reuse_ghosts())
      return;

    ++ghost_version;
    ghost_parent.clear();
    ghost_shift.clear();
    ghost_reference = atom_struct_owned.position;
    ghost_box = domain->size_global;

    atom_struct_ghost.position.clear();
    atom_struct_ghost.velocity.clear();
    atom_struct_ghost.id.clear();
    atom_struct_ghost.type.clear();
    atom_struct_ghost.molecule_index.clear();

    const auto bc = domain->boundary_condition;

    const auto x_llow = domain->lower_global.x + ghost_cutoff;
    const auto x_lupp = domain->upper_global.x - ghost_cutoff;
    const auto y_llow = domain->lower_global.y + ghost_cutoff;
    const auto y_lupp = domain->upper_global.y - ghost_cutoff;
    const auto z_llow = domain->lower_global.z + ghost_cutoff;
    const auto z_lupp = domain->upper_global.z - ghost_cutoff;

    const auto x_width = domain->size_global.x;
    const auto y_width = domain->size_global.y;
    const auto z_width = domain->size_global.z;

    auto &pos = atom_struct_owned.position;
    auto &vel = atom_struct_owned.velocity;
    auto &id = atom_struct_owned.id;
    auto &type = atom_struct_owned.type;
    auto &m_index = atom_struct_owned.molecule_index;

    auto &g_pos = atom_struct_ghost.position;
    auto &g_vel = atom_struct_ghost.velocity;
    auto &g_id = atom_struct_ghost.id;
    auto &g_type = atom_struct_ghost.type;
    auto &g_m_index = atom_struct_ghost.molecule_index;

    unsigned int num_local_atoms = atom_struct_owned.id.size();

    // serial: the loop appends to shared vectors
    for (unsigned int i = 0; i < num_local_atoms; ++i)
    {
      const auto xlc = pos[i].x < x_llow;
      const auto xuc = pos[i].x > x_lupp;
      const auto ylc = pos[i].y < y_llow;
      const auto yuc = pos[i].y > y_lupp;
      const auto zlc = pos[i].z < z_llow;
      const auto zuc = pos[i].z > z_lupp;

      int x_val, y_val, z_val;
      if (xlc)
        x_val = -1;
      else if (xuc)
        x_val = +1;
      else
        x_val = 0;

      if (ylc)
        y_val = -1;
      else if (yuc)
        y_val = +1;
      else
        y_val = 0;

      if (zlc)
        z_val = -1;
      else if (zuc)
        z_val = +1;
      else
        z_val = 0;

      const auto first_ghost = g_pos.size();

      x_val *= bc.x;
      y_val *= bc.y;
      z_val *= bc.z; // boundary condition

      // not sure if this 'make_ghost_velocity' condition makes much change in the
      // serial code or for low number of particles.
      if (make_ghost_velocity)
      {
        if (x_val != 0)
        {
          g_pos.emplace_back(pos[i].x - x_val * x_width, pos[i].y, pos[i].z);
          g_vel.emplace_back(vel[i].x, vel[i].y, vel[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (y_val != 0)
        {
          g_pos.emplace_back(pos[i].x, pos[i].y - y_val * y_width, pos[i].z);
          g_vel.emplace_back(vel[i].x, vel[i].y, vel[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (z_val != 0)
        {
          g_pos.emplace_back(pos[i].x, pos[i].y, pos[i].z - z_val * z_width);
          g_vel.emplace_back(vel[i].x, vel[i].y, vel[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (x_val != 0 && y_val != 0)
        {
          g_pos.emplace_back(pos[i].x - x_val * x_width, pos[i].y - y_val * y_width, pos[i].z);
          g_vel.emplace_back(vel[i].x, vel[i].y, vel[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (x_val != 0 && z_val != 0)
        {
          g_pos.emplace_back(pos[i].x - x_val * x_width, pos[i].y, pos[i].z - z_val * z_width);
          g_vel.emplace_back(vel[i].x, vel[i].y, vel[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (y_val != 0 && z_val != 0)
        {
          g_pos.emplace_back(pos[i].x, pos[i].y - y_val * y_width, pos[i].z - z_val * z_width);
          g_vel.emplace_back(vel[i].x, vel[i].y, vel[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (x_val != 0 && y_val != 0 && z_val != 0)
        {
          g_pos.emplace_back(pos[i].x - x_val * x_width, pos[i].y - y_val * y_width, pos[i].z - z_val * z_width);
          g_vel.emplace_back(vel[i].x, vel[i].y, vel[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
      }
      else
      {
        if (x_val != 0)
        {
          g_pos.emplace_back(pos[i].x - x_val * x_width, pos[i].y, pos[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (y_val != 0)
        {
          g_pos.emplace_back(pos[i].x, pos[i].y - y_val * y_width, pos[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (z_val != 0)
        {
          g_pos.emplace_back(pos[i].x, pos[i].y, pos[i].z - z_val * z_width);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (x_val != 0 && y_val != 0)
        {
          g_pos.emplace_back(pos[i].x - x_val * x_width, pos[i].y - y_val * y_width, pos[i].z);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (x_val != 0 && z_val != 0)
        {
          g_pos.emplace_back(pos[i].x - x_val * x_width, pos[i].y, pos[i].z - z_val * z_width);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (y_val != 0 && z_val != 0)
        {
          g_pos.emplace_back(pos[i].x, pos[i].y - y_val * y_width, pos[i].z - z_val * z_width);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
        if (x_val != 0 && y_val != 0 && z_val != 0)
        {
          g_pos.emplace_back(pos[i].x - x_val * x_width, pos[i].y - y_val * y_width, pos[i].z - z_val * z_width);
          g_id.emplace_back(id[i]);
          g_type.emplace_back(type[i]);
          g_m_index.emplace_back(m_index[i]);
        }
      }

      for (auto k = first_ghost; k < g_pos.size(); ++k)
      {
        ghost_parent.push_back(i);
        ghost_shift.push_back(g_pos[k] - pos[i]);
      }
    }
  }

}
