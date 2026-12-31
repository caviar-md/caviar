#!/usr/bin/env python3
"""Integrators with rigid bonds: energy conservation and Langevin temperature.

Usage: python3 run.py /path/to/CAVIAR
A small fluid of rigid two-atom molecules (masses 40 and 4). The total energy is
computed here from the printed positions and velocities.
"""
import os, subprocess, sys, tempfile
import numpy as np

L, RC, EPS, SIG, BOND, N = 22.0, 8.0, 1.0, 3.0, 1.2, 4
MASS = [40.0, 4.0]
NMOL = N**3


def script(integrator, constraint, steps, dt, extra=()):
    s = ["unique atom a", "a type 0", "a position -0.6 0 0", "unique atom b", "b type 1", "b position 0.6 0 0",
         "unique molecule m", "m add_atom a", "m add_atom b", f"m atomic_bond 0 1 0 {BOND}",
         "unique molecule_group g", "domain box dom"]
    for c in "xyz":
        s += [f"dom {c}min {-L/2}", f"dom {c}max {L/2}"]
    s += ["dom boundary_condition 1 1 1", "dom generate"]
    for i in range(N):
        for j in range(N):
            for k in range(N):
                p = (np.array([i, j, k]) + .5) * L / N - L / 2
                s.append(f"g add_molecule m at_position {p[0]} {p[1]} {p[2]}")
    s += ["atom_data basic ad", "ad ghost_cutoff 10", "ad k_b 1.0", "ad set_domain dom",
          f"ad add_type_mass 0 {MASS[0]}", "ad add_type_charge 0 0", f"ad add_type_mass 1 {MASS[1]}",
          "ad add_type_charge 1 0", "ad add_molecule_group g", "ad add_random_velocity 1 0.4",
          "neighborlist basic nl", "nl set_atom_data ad", "nl set_domain dom", f"nl cutoff {RC}",
          "nl cutoff_extra_coef 1.2", f"nl dt {dt}", "nl build_cell_list",
          "force_field lj lj", "lj set_atom_data ad", "lj set_domain dom", "lj set_neighborlist nl",
          f"lj cutoff {RC}", "lj ignore_intra_molecule"]
    for t in (0, 1):
        s += [f"lj epsilon_atom {t} {EPS}", f"lj sigma_atom {t} {SIG}"]
    s += [f"constraint {constraint} c", f"c dt {dt}", "c set_atom_data ad", "c set_domain dom", "c bond_type 0 1",
          "c error_tolerance 1e-10",
          "writer atom_data wr", "wr set_atom_data ad", "wr set_domain dom", f"wr xyz_step {max(1, steps // 50)}",
          "wr xyz_output_velocity 1",
          "md_simulator basic sim", f"sim dt {dt}", "sim set_atom_data ad", f"sim integrator_type {integrator}",
          "sim add_force_field lj", "sim add_neighborlist nl", "sim add_constraint c"]
    s += list(extra) + ["sim add_writer wr", "sim initial_step 0", f"sim final_step {steps + 1}", "sim run", "exit"]
    return "\n".join(s) + "\n"


def run(binary, text, log=None):
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "in.casl"), "w").write(text)
        r = subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d, capture_output=True, text=True, timeout=250)
        path = os.path.join(d, "o_xyz.xyz")
        if not os.path.exists(path):
            raise RuntimeError(r.stdout[-400:])
        lines = open(path).read().split("\n")
        if log is not None:
            log.append(np.loadtxt(os.path.join(d, "o_nose_hoover.txt")))
    n = 2 * NMOL
    return [np.array([l.split() for l in lines[i + 2:i + 2 + n]], float) for i in range(0, len(lines) - n, n + 2)]


def analyse(frame):
    """total energy, kinetic energy, worst bond length error, worst relative velocity along a bond"""
    types, x, v = frame[:, 0].astype(int), frame[:, 1:4], frame[:, 4:7]
    mass = np.array(MASS)[types]
    kinetic = 0.5 * (mass[:, None] * v**2).sum()
    d = x[:, None] - x[None]
    d -= L * np.round(d / L)
    i, j = np.triu_indices(len(x), 1)
    r = np.linalg.norm(d[i, j], axis=1)
    r = r[((i // 2) != (j // 2)) & (r < RC)]
    u = lambda r: 4 * EPS * ((SIG / r)**12 - (SIG / r)**6)
    fc = 4 * EPS * (12 * SIG**12 / RC**13 - 6 * SIG**6 / RC**7)
    energy = kinetic + (u(r) - u(RC) + fc / (2 * RC) * (r * r - RC * RC)).sum()
    bond = x[0::2] - x[1::2]
    bond -= L * np.round(bond / L)
    length = np.linalg.norm(bond, axis=1)
    along = np.abs((bond * (v[0::2] - v[1::2])).sum(1)).max()
    return energy, kinetic, np.abs(length - BOND).max(), along


def main(binary):
    ok = True
    for integrator in ("leap_frog", "velocity_verlet"):
        for constraint in ("shake", "rattle", "m_shake"):
            try:
                a = np.array([analyse(f) for f in run(binary, script(integrator, constraint, 4000, 0.005))])[1:]
                drift = np.abs(a[:, 0] - a[0, 0]).max() / a[:, 1].mean()
                passed = drift < 5e-3 and a[:, 2].max() < 1e-4 and a[:, 3].max() < 1e-3
                print(f"{integrator:16s}{constraint:8s} energy drift/kinetic {drift:.1e}  bond error {a[:, 2].max():.1e}"
                      f"  r.v {a[:, 3].max():.1e}  {'PASS' if passed else 'FAIL'}")
            except Exception as e:
                passed = False
                print(f"{integrator:16s}{constraint:8s} did not run  FAIL  {str(e)[-150:]}")
            ok &= passed

    # Nose-Hoover: conserved quantity (energy + heat bath) and mean temperature
    kT = 2.0
    nh = ["constraint nose_hoover th", "th type 2", "th tau 0.5", f"th temperature {kT}", "th kb 1.0",
          "th dt 0.005", "th set_atom_data ad", "th output_step 1", "sim add_constraint th"]
    for integrator in ("leap_frog", "velocity_verlet"):
        try:
            steps, log = 8000, []
            frames = run(binary, script(integrator, "shake", steps, 0.005, nh), log)[1:]
            a = np.array([analyse(f) for f in frames])
            bath = log[0][:: steps // 50, 3][: len(a)]
            total = a[: len(bath), 0] + bath
            drift = np.abs(total - total[0]).max() / a[:, 1].mean()
            got = a[10:, 1].mean() / (0.5 * (5 * NMOL - 3))
            passed = drift < 5e-3 and abs(got / kT - 1) < 0.05
            print(f"nose_hoover     {integrator:16s} conserved drift/kinetic {drift:.1e}  kT {got:.3f} (target {kT})"
                  f"  {'PASS' if passed else 'FAIL'}")
        except Exception as e:
            passed = False
            print(f"nose_hoover     {integrator:16s} did not run  FAIL  {str(e)[-150:]}")
        ok &= passed

    # Langevin: 5 degrees of freedom per rigid molecule, whatever the masses
    kT = 2.0
    for constraint in ("shake", "rattle", "m_shake"):
        extra = [f"sim temperature {kT}", "sim friction 1.0", "sim kb 1.0"]
        try:
            a = np.array([analyse(f) for f in run(binary, script("velocity_verlet_langevin", constraint, 6000, 0.01, extra))])[15:]
            got = a[:, 1].mean() / (2.5 * NMOL)
            passed = abs(got / kT - 1) < 0.05 and a[:, 3].max() < 1e-3
            print(f"langevin        {constraint:8s} kT {got:.3f} (target {kT})  r.v {a[:, 3].max():.1e}  {'PASS' if passed else 'FAIL'}")
        except Exception as e:
            passed = False
            print(f"langevin        {constraint:8s} did not run  FAIL  {str(e)[-150:]}")
        ok &= passed
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1])
