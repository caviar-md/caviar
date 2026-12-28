#!/usr/bin/env python3
"""Write a CAVIAR input for one umbrella window from a GROMACS .gro file.

The water/methane system of nvt_umbrella.mdp / md_umbrella.mdp: SPC/E water,
two AMBER methanes, rigid bonds, force-switched LJ (8.5-9 A), PME, Berendsen
298 K, 1 fs, position restraints and a centre-of-mass pull along x.

  python3 gro2casl.py conf34.gro -o window.casl --steps 1200000
"""
import argparse
import numpy as np

KE = 1389.35458           # kJ/mol A / e^2, as GROMACS
KT298 = 298 * 0.0083144626
# type: (name, mass, charge, epsilon kJ/mol, sigma A)
TYPES = [("OW", 15.9994, -0.8476, 0.650629, 3.16557), ("HW", 1.008, 0.4238, 0.0, 0.0),
         ("HC", 1.0, 0.0757, 0.1317729, 2.64953), ("CT", 12.0, -0.3028, 0.457730, 3.39967)]


def read_gro(path):
    lines = open(path).read().split("\n")
    n = int(lines[1])
    atoms = [(l[5:10].strip(), l[10:15].strip(),
              np.array([float(l[20:28]), float(l[28:36]), float(l[36:44])]) * 10) for l in lines[2:2 + n]]
    box = np.array(lines[2 + n].split()[:3], float) * 10
    return atoms, box


def molecules(atoms):
    """atom indices of methane 1, methane 2 and each water"""
    out, i = [], 0
    while i < len(atoms):
        size = 5 if atoms[i][0] == "CH4" else 3
        out.append(list(range(i, i + size)))
        i += size
    assert [len(m) for m in out[:2]] == [5, 5], "expected the two methanes first"
    return out


def atom_type(name, residue):
    if residue == "CH4":
        return 3 if name.startswith("C") else 2
    return 0 if name.startswith("O") else 1


def script(atoms, box, steps, seed=1, grid=32, order=4, out_step=50, restraints=True, dt=0.01):
    mols = molecules(atoms)
    types = [atom_type(name, res) for res, name, _ in atoms]
    half = box / 2
    pos = [(x - half + half) % box - half for _, _, x in atoms]   # each atom inside the box
    s = []
    for i, (t, p) in enumerate(zip(types, pos)):
        s += [f"unique atom a{i}", f"a{i} type {t}", f"a{i} position {p[0]:.4f} {p[1]:.4f} {p[2]:.4f}"]
    for m, ids in enumerate(mols):
        s.append(f"unique molecule m{m}")
        s += [f"m{m} add_atom a{i}" for i in ids]
        if len(ids) == 3:
            o, h1, h2 = 0, 1, 2
            s += [f"m{m} atomic_bond {o} {h1} 0 1.0", f"m{m} atomic_bond {o} {h2} 0 1.0",
                  f"m{m} atomic_bond {h1} {h2} 0 1.6330"]
        else:
            s += [f"m{m} atomic_bond 0 {h} 0 1.092" for h in range(1, 5)]
            s += [f"m{m} atomic_angle {a} 0 {b} 0 {np.radians(108.35):.6f}"
                  for a in range(1, 5) for b in range(a + 1, 5)]
    s.append("unique molecule_group mg")
    s.append("domain box dom")
    for a, length in zip("xyz", box):
        s += [f"dom {a}min {-length / 2:.4f}", f"dom {a}max {length / 2:.4f}"]
    s += ["dom boundary_condition 1 1 1", "dom generate"]
    s += [f"mg add_molecule m{m} at_position 0 0 0" for m in range(len(mols))]

    s += ["atom_data basic adata", "adata ghost_cutoff 10.5", "adata k_b 1.0", "adata set_domain dom"]
    for i, (_, mass, q, _, _) in enumerate(TYPES):
        s += [f"adata add_type_mass {i} {mass}", f"adata add_type_charge {i} {q}"]
    s += ["adata add_molecule_group mg", f"adata add_random_velocity {seed} 1.0"]

    s += ["neighborlist basic neigh", "neigh set_atom_data adata", "neigh set_domain dom", "neigh cutoff 9.0",
          "neigh cutoff_extra_coef 1.1", f"neigh dt {dt}", "neigh build_cell_list"]

    s += ["force_field lj lj", "lj set_atom_data adata", "lj set_domain dom", "lj set_neighborlist neigh",
          "lj cutoff 9.0", "lj force_switch 8.5", "lj ignore_intra_molecule"]
    for i, (_, _, _, eps, sigma) in enumerate(TYPES):
        s += [f"lj epsilon_atom {i} {eps}", f"lj sigma_atom {i} {sigma}"]

    alpha = 3.12341 / 9.0   # erfc(alpha * 9 A) = 1e-5 = ewald-rtol
    s += ["force_field electrostatic_ewald_r er", "er set_atom_data adata", "er set_neighborlist neigh",
          f"er k_electrostatic {KE}", f"er alpha {alpha:.6f}", "er cutoff 9.0"]
    s += [f"er lambda {i} {j} 0.0" for i in range(4) for j in range(4)]
    s += ["force_field electrostatic_pme pme", "pme set_atom_data adata", "pme set_domain dom",
          f"pme k_electrostatic {KE}", f"pme alpha {alpha:.6f}", f"pme grid {grid}", f"pme order {order}"]
    s += ["force_field spring_angle sa", "sa set_atom_data adata", "sa set_domain dom", "sa elastic_coef 0 329.95"]
    forces = ["lj", "er", "pme", "sa"]

    if restraints:
        # define = -DPOSRES_METHANE1 -DPOSRES_METHANE20, 1000 kJ/mol/nm^2 = 10 /A^2
        s += ["force_field pull_restraint pr", "pr set_atom_data adata", "pr set_domain dom"]
        s += [f"pr restrain {i} 10 10 10" for i in mols[0]]
        s += [f"pr restrain {i} 0 10 10" for i in mols[1]]
        s += [f"pr pull_group1 {i}" for i in mols[0]] + [f"pr pull_group2 {i}" for i in mols[1]]
        # pull_coord1_k = 1000 kJ/mol/nm^2, start = distance in this structure
        s += ["pr pull_k 10.0", "pr pull_axis x", f"pr output_step {out_step}", "pr output_file \"o_pull.txt\""]
        forces.append("pr")

    s += ["constraint shake shk", f"shk dt {dt}", "shk set_atom_data adata", "shk set_domain dom",
          "shk bond_type 0 1", "shk error_tolerance 1e-8",
          "constraint Berendsen ber", "ber coupling 1.0", f"ber temperature {KT298:.6f}", f"ber dt {dt}",
          "ber set_atom_data adata",
          "constraint cm_motion cm", "cm set_atom_data adata", "cm velocity_steps 10",   # nstcomm
          "writer atom_data wr", "wr set_atom_data adata", "wr set_domain dom",
          "wr temperature_step 1000", "wr xyz_step 100000"]
    s += ["md_simulator basic sim", f"sim dt {dt}", "sim set_atom_data adata", "sim integrator_type leap_frog"]
    s += [f"sim add_force_field {f}" for f in forces]
    s += ["sim add_neighborlist neigh", "sim add_constraint shk", "sim add_constraint cm", "sim add_constraint ber", "sim add_writer wr",
          "sim initial_step 0", f"sim final_step {steps}", "sim run", "exit"]
    return "\n".join(s) + "\n"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("gro")
    p.add_argument("-o", "--output", default="window.casl")
    p.add_argument("--steps", type=int, default=1200000, help="1 fs each (200 ps + 1 ns)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--grid", type=int, default=32, help="power of two, unless built with FFTW")
    a = p.parse_args()
    atoms, box = read_gro(a.gro)
    open(a.output, "w").write(script(atoms, box, a.steps, a.seed, a.grid))
