#!/usr/bin/env python3
"""Check the pppm force field against a converged independent Ewald sum.

Usage: python3 run.py /path/to/CAVIAR [pppm|pme]
"""
import importlib.util, os, re, sys
import numpy as np


def load(folder):
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", folder, "run.py")
    spec = importlib.util.spec_from_file_location(folder.replace("-", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


t6 = load("t6-pressure")
t5 = t6.t5
t5.KMAX = 12  # converged reference (the mesh sum has no k_max)


METHOD = "electrostatic_pppm"


def use_pppm(text, grid, order=None):
    order = order or (4 if METHOD.endswith("pme") else 5)
    text = text.replace("electrostatic_ewald_k k", f"{METHOD} k")
    return text.replace(f"k k_max {t5.KMAX}", f"k grid {grid}\nk order {order}")


def frame(files, ncol_from):
    rows = [r.split() for r in files["o_xyz.xyz"].split("\n") if len(r.split()) >= 8][-3 * t6.N:]
    ids = [int(r[1]) for r in rows]
    return ids, np.array([r[2:5] for r in rows], float), np.array([r[ncol_from:ncol_from + 3] for r in rows], float)


def main(binary, method="pppm"):
    global METHOD
    METHOD = "electrostatic_" + method
    ok = True

    def report(name, value, limit):
        nonlocal ok
        passed = value < limit
        ok &= passed
        print(f"{name:44s} {value:9.2e}  (limit {limit:.0e})  {'PASS' if passed else 'FAIL'}")

    for dipole in (False, True):
        errors = []
        for grid in (16, 32, 64):
            _, files = t6.run(binary, use_pppm(t5.script(dipole), grid))
            ids, pos, acc = frame(files, 5)
            F = t5.reference(pos, t6.Q[ids], t6.MOL[ids], dipole)[0]
            errors.append(np.abs(acc - F / t6.MASS[ids][:, None]).max())
        report(f"force error, grid 32, dipole={int(dipole)}", errors[1], 2e-2)
        report(f"error ratio grid 64 / grid 16, dipole={int(dipole)}", errors[2] / errors[0], 0.05)

        h = 1e-5
        ref = -(t6.energy(1 + h, dipole) - t6.energy(1 - h, dipole)) / (2 * h)
        out, _ = t6.run(binary, use_pppm(t6.virial_script(dipole), 32))
        m = re.findall(r"Constraint: (\S+) ExternalForce:\s*\S+ Force: (\S+)", out)[-1]
        got = 3 * t6.L0.prod() * (float(m[0]) + float(m[1]))
        report(f"virial error (kJ/mol), dipole={int(dipole)}", abs(got - ref), 3e-2)

    s = t5.script(False).replace("adata add_molecule_group mg", "adata add_molecule_group mg\nadata pressure_process 1")
    s = s.replace("sim run\n", "constraint Berendsen_barostat b\nb tp 0.001\nb kappa 1.0\nb pressure 1.0\nb xi_max 0.02\n"
                  "b step 5\nb dt 0.001\nb set_atom_data adata\nb set_domain dom\nsim add_constraint b\nsim run\n")
    s = s.replace("sim final_step 1", "sim final_step 4").replace("wr xyz_step 1", "wr xyz_step 3\nwr volume_step 3")
    _, files = t6.run(binary, use_pppm(s, 32))
    scale = (float(files["o_volume.txt"].split()[-1]) / t6.L0.prod()) ** (1 / 3)
    ids, pos, acc = frame(files, 5)
    t5.L = t6.L0 * scale
    F = t5.reference(pos, t6.Q[ids], t6.MOL[ids], False)[0]
    t5.L = t6.L0.copy()
    assert abs(scale - 1) > 1e-3
    report("force error after the box was scaled", np.abs(acc - F / t6.MASS[ids][:, None]).max(), 2e-2)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
