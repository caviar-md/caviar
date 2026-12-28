#!/usr/bin/env python3
"""Forces of pull_restraint (position restraints and pull) against numpy.

Usage: python3 run.py /path/to/CAVIAR
"""
import os, subprocess, sys, tempfile
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "umbrella"))
import gro2casl as g

# two methanes, the first atoms 3 A apart along x
CH4 = np.array([[0, 0, 0], [.63, .63, .63], [-.63, -.63, .63], [-.63, .63, -.63], [.63, -.63, -.63]])


def main(binary):
    atoms = []
    for centre in ([10.5, 0, 0], [-11.0, 0, 0]):     # separated across the boundary
        atoms += [("CH4", "C1" if i == 0 else f"H{i}", p + centre) for i, p in enumerate(CH4)]
    atoms += [("SOL", "OW", np.array([0, 5.0, 0])), ("SOL", "HW1", np.array([.8165, 5.5774, 0])),
              ("SOL", "HW2", np.array([-.8165, 5.5774, 0]))]
    box = np.array([25.0, 25.0, 25.0])
    s = g.script(atoms, box, 201, out_step=1, dt=0.01)
    lines = [l for l in s.split("\n") if not l.startswith(("sim add_force_field lj", "sim add_force_field er",
             "sim add_force_field pme", "sim add_force_field sa", "sim add_constraint"))]
    s = "\n".join(lines).replace("pr pull_k 10.0", "pr pull_k 10.0\npr pull_start 2.5\npr pull_rate 0.2\npr dt 0.01")
    s = s.replace("wr xyz_step 100000", "wr xyz_step 200\nwr xyz_output_acceleration 1")
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "in.casl"), "w").write(s)
        r = subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d, capture_output=True, text=True, timeout=120)
        if not os.path.exists(os.path.join(d, "o_xyz.xyz")):
            sys.exit("CAVIAR failed:\n" + "" + r.stdout[-1500:] + r.stderr[-500:] + str(r.returncode))
        lines = open(os.path.join(d, "o_xyz.xyz")).read().split("\n")
        pull = np.loadtxt(os.path.join(d, "o_pull.txt"))
    n = len(atoms)
    frames = [np.array([l.split() for l in lines[i + 2:i + 2 + n]], float)
              for i in range(0, len(lines) - n, n + 2)]
    first, last = frames[0], frames[-1]
    x0, x, acc = first[:, 1:4], last[:, 1:4], last[:, -3:]
    mass = np.array([g.TYPES[int(t)][1] for t in last[:, 0]])
    mi = lambda v: v - box * np.round(v / box)
    F = np.zeros((n, 3))
    for i in range(5):
        F[i] -= 10 * mi(x[i] - x0[i])
    for i in range(5, 10):
        F[i] -= np.array([0, 10, 10]) * mi(x[i] - x0[i])
    com = [x[g_[0]] + (mass[g_] @ mi(x[g_] - x[g_[0]])) / mass[g_].sum() for g_ in (range(0, 5), range(5, 10))]
    distance = mi(com[1] - com[0])[0]
    step = int(pull[-1, 0])
    target = 2.5 + 0.2 * 0.01 * step
    for group, sign in ((range(0, 5), 1), (range(5, 10), -1)):
        for i in group:
            F[i, 0] += sign * 10 * (distance - target) * mass[i] / mass[list(group)].sum()
    moved = np.abs(mi(x - x0)).max()
    err = np.abs(acc * mass[:, None] - F).max()
    ok = err < 5e-3 and abs(pull[-1, 1] - distance) < 1e-3 and abs(pull[-1, 2] - target) < 1e-6 and moved > 0.01
    print(f"step {step}: atoms moved up to {moved:.3f} A, max force error {err:.2e} kJ/mol/A, "
          f"max force {np.abs(F).max():.3g}  {'PASS' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1])
