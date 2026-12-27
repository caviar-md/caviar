#!/usr/bin/env python3
"""Compare CAVIAR Ewald accelerations with an independent numpy Ewald sum.

Usage: python3 run.py /path/to/CAVIAR
System: rigid-geometry water molecules in an orthorhombic periodic box,
intramolecular pairs excluded. Also checks the reference itself against a
finite difference of its own energy.
"""
import subprocess, sys, tempfile, os
from math import erfc, exp, pi
import numpy as np

L = np.array([23.0, 25.0, 27.0])
KE, ALPHA, KMAX, RC = 1389.38550539, 0.347, 7, 9.0
GEOM = np.array([[-.815, 0, 0], [.815, 0, 0], [0, .5794, 0]])
QMOL = np.array([.4238, .4238, -.8476])
MASS = np.array([1.0, 1.0, 15.999])
CENTRES = [(10.3, 0, 0), (-10.2, 1.5, .5), (0, 0, 0), (2.9, 1.1, .7), (-1, -4, 9), (.5, 7, -12)]


def reference(x, q, mol, dipole):
    V = L.prod()
    r = range(-KMAX, KMAX + 1)
    k = 2 * pi * np.array([(a, b, c) for a in r for b in r for c in r if a or b or c]) / L
    k2 = (k * k).sum(1)
    A = np.exp(-k2 / (4 * ALPHA**2)) / k2
    e = np.exp(1j * x @ k.T)
    S = q @ e
    F = KE * 4 * pi / V * q[:, None] * ((np.imag(np.conj(S) * e) * A) @ k)
    U = KE * 2 * pi / V * (A * abs(S)**2).sum() - KE * ALPHA / pi**.5 * (q * q).sum()
    if dipole:
        M = q @ x
        U += KE * 2 * pi / (3 * V) * (M @ M)
        F -= KE * 4 * pi / (3 * V) * q[:, None] * M
    for i in range(len(q)):
        for j in range(i + 1, len(q)):
            d = x[i] - x[j]
            d -= L * np.round(d / L)
            rr = np.linalg.norm(d)
            same = mol[i] == mol[j]
            if rr > RC * 1.1 and not same:   # r_list of the script below
                continue
            s = erfc(ALPHA * rr) - same
            U += KE * q[i] * q[j] * s / rr
            f = KE * q[i] * q[j] * (2 * ALPHA / pi**.5 * exp(-(ALPHA * rr)**2) + s / rr) * d / rr**2
            F[i] += f
            F[j] -= f
    return F, U


def script(dipole):
    out = ["unique atom h1", "h1 type 1", "h1 position -.815 0 0", "unique atom h2", "h2 type 1",
           "h2 position .815 0 0", "unique atom o", "o type 0", "o position 0 .5794 0"]
    for n in range(len(CENTRES)):
        w = f"w{n}"
        out += [f"unique molecule {w}", f"{w} add_atom h1", f"{w} add_atom h2", f"{w} add_atom o",
                f"{w} atomic_bond 0 1 0 1.63", f"{w} atomic_bond 1 2 0 1.0", f"{w} atomic_bond 2 0 0 1.0"]
    out += ["unique molecule_group mg", "domain box dom"]
    for a, l in zip("xyz", L):
        out.append(f"dom {a}min {-l/2} {a}max {l/2}")
    out += ["dom boundary_condition 1 1 1", "dom generate"]
    out += [f"mg add_molecule w{n} at_position {c[0]} {c[1]} {c[2]}" for n, c in enumerate(CENTRES)]
    out += ["atom_data basic adata", "adata ghost_cutoff 10.0", "adata k_b 1.0", "adata set_domain dom",
            "adata add_type_mass 0 15.999", "adata add_type_charge 0 -0.8476",
            "adata add_type_mass 1 1.0", "adata add_type_charge 1 0.4238", "adata add_molecule_group mg",
            "neighborlist basic neigh", "neigh set_atom_data adata", "neigh set_domain dom",
            f"neigh cutoff {RC}", "neigh cutoff_extra_coef 1.1", "neigh dt 0.001", "neigh build_cell_list",
            "force_field electrostatic_ewald_r r", "r set_atom_data adata", "r set_neighborlist neigh",
            f"r k_electrostatic {KE}", f"r alpha {ALPHA}"]
    out += [f"r lambda {i} {j} 0.0" for i in range(2) for j in range(2)]
    out += ["force_field electrostatic_ewald_k k", "k set_atom_data adata", "k set_domain dom",
            f"k k_electrostatic {KE}", f"k alpha {ALPHA}", f"k k_max {KMAX}"]
    if dipole:
        out.append("k epsilon_dipole 1.0")
    out += ["writer atom_data wr", "wr set_atom_data adata", "wr set_domain dom", "wr xyz_step 1",
            "wr xyz_output_acceleration 1", "wr xyz_output_id 1",
            "md_simulator basic sim", "sim set_atom_data adata", "sim integrator_type leap_frog",
            "sim add_force_field r", "sim add_force_field k", "sim add_neighborlist neigh",
            "sim add_writer wr", "sim initial_step 0", "sim final_step 1", "sim dt 0.000001",
            "sim run", "exit"]
    return "\n".join(out) + "\n"


def main(binary):
    x = np.vstack([GEOM + c for c in CENTRES])
    q = np.tile(QMOL, len(CENTRES))
    mass = np.tile(MASS, len(CENTRES))
    mol = np.repeat(range(len(CENTRES)), 3)
    ok = True
    for dipole in (False, True):
        F, _ = reference(x, q, mol, dipole)
        h, i, axis = 1e-5, 5, 1
        xp, xm = x.copy(), x.copy()
        xp[i, axis] += h
        xm[i, axis] -= h
        fd = -(reference(xp, q, mol, dipole)[1] - reference(xm, q, mol, dipole)[1]) / (2 * h)
        assert abs(fd - F[i, axis]) < 1e-4, "reference force is not -dU/dx"
        with tempfile.TemporaryDirectory() as d:
            open(os.path.join(d, "in.casl"), "w").write(script(dipole))
            subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d, capture_output=True, timeout=120)
            rows = open(os.path.join(d, "o_xyz.xyz")).read().split("\n")[2:2 + len(q)]
        rows = [r.split() for r in rows]
        pos = np.array([r[2:5] for r in rows], float)
        acc = np.array([r[5:8] for r in rows], float)
        idx = [int(np.argmin([np.linalg.norm((p - y) - L * np.round((p - y) / L)) for y in x])) for p in pos]
        assert sorted(idx) == list(range(len(q))), "atoms missing from output"
        err = np.abs(acc - (F / mass[:, None])[idx]).max()
        passed = err < 5e-4
        ok &= passed
        print(f"dipole={int(dipole)}  max|a_caviar - a_ref| = {err:.2e}  (max |a| = {np.abs(acc).max():.3g})  {'PASS' if passed else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1])
