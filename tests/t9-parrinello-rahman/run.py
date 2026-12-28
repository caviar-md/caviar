#!/usr/bin/env python3
"""Check the per-axis pressure and the Parrinello-Rahman box motion.

Usage: python3 run.py /path/to/CAVIAR
"""
import importlib.util, os, sys
import numpy as np


def load(folder):
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", folder, "run.py")
    spec = importlib.util.spec_from_file_location(folder.replace("-", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


t6 = load("t6-pressure")
t8 = load("t8-pppm")
t5 = t6.t5
t8.t5 = t5  # both use the same reference module


def barostat(text, tau, pressure, isotropic=0, steps=None):
    text = text.replace("sim run\n", "constraint parrinello_rahman p\np set_atom_data adata\np set_domain dom\n"
                        f"p tau_p {tau}\np compressibility 0.747\np pressure {pressure}\np dt 0.0001\n"
                        f"p isotropic {isotropic}\np output_step 1\nsim add_constraint p\nsim run\n")
    if steps:
        text = text.replace("sim final_step 3", f"sim final_step {steps}")
    return text


def log(binary, text):
    out, files = t6.run(binary, text)
    assert "o_parrinello_rahman.txt" in files, out[-600:]
    return np.array([l.split() for l in files["o_parrinello_rahman.txt"].split("\n") if l], float)


def main(binary):
    ok = True

    def report(name, value, limit):
        nonlocal ok
        passed = value < limit
        ok &= passed
        print(f"{name:52s} {value:9.2e}  (limit {limit:.0e})  {'PASS' if passed else 'FAIL'}")

    V = t6.L0.prod()
    for mesh in (False, True):
        t5.KMAX = 12 if mesh else 7
        for dipole in (False, True):
            text = t6.virial_script(dipole)
            if mesh:
                text = t8.use_pppm(text, 64)
            got = V * log(binary, barostat(text, 1e8, 0.0))[2, 1:4]
            ref = np.zeros(3)
            h = 1e-5
            for d in range(3):
                e = np.zeros(3)
                e[d] = h
                ref[d] = -(t6.energy(1 + e, dipole) - t6.energy(1 - e, dipole)) / (2 * h)
            name = f"virial xx/yy/zz, {'pppm' if mesh else 'ewald_k'}, dipole={int(dipole)}"
            report(name, np.abs(got - ref).max(), 3e-2)

    # box motion: recompute it from the logged pressures
    t5.KMAX = 7
    for isotropic in (0, 1):
        tau, p0, dt = 0.05, 0.001, 0.0001
        rows = log(binary, barostat(t6.virial_script(False), tau, p0, isotropic, steps=40))
        length, v, worst = t6.L0.copy(), np.zeros(3), 0.0
        for row in rows:
            p, volume = row[1:4], length.prod()
            winv = 4 * np.pi**2 * 0.747 / (3 * tau**2 * length.max())
            if isotropic:
                v += dt * volume * winv * (p.mean() - p0) * length / volume ** (2 / 3)
            else:
                v += dt * volume * winv * (p - p0) / length
            length = length * np.exp(dt * v / length)
            worst = max(worst, np.abs(length - row[4:7]).max())
        moved = np.abs(length - t6.L0).max()
        assert moved > 1e-4, f"box did not move ({moved})"
        report(f"box trajectory error, isotropic={isotropic} (moved {moved:.2g} A)", worst, 1e-6)
        if isotropic:
            ratio = rows[:, 4:7] / t6.L0
            report("isotropic: change of box shape", np.abs(ratio - ratio[:, :1]).max(), 1e-9)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1])
