#!/usr/bin/env python3
"""Reused ghosts and neighbor lists against rebuilding everything every step.

Usage: python3 run.py /path/to/CAVIAR conf.gro
The two runs have to give the same trajectory; also prints both run times.
"""
import os, subprocess, sys, tempfile, time
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "umbrella"))
import gro2casl as g


def run(binary, text):
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "in.casl"), "w").write(text)
        start = time.time()
        subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d, capture_output=True, timeout=250)
        seconds = time.time() - start
        lines = open(os.path.join(d, "o_xyz.xyz")).read().split("\n")
    frames, i = [], 0
    while i < len(lines):
        if lines[i].strip().isdigit():
            n = int(lines[i])
            frames.append(np.array([l.split() for l in lines[i + 2:i + 2 + n]], float))
            i += n + 2
        else:
            i += 1
    return frames, seconds


def main(binary, gro):
    atoms, box = g.read_gro(gro)
    s = g.script(atoms, box, 401, dt=0.01)
    s = s.replace("wr xyz_step 100000", "wr xyz_step 100\nwr xyz_output_velocity 1\nwr xyz_output_acceleration 1")
    fast, t_fast = run(binary, s)
    slow, t_slow = run(binary, s.replace("neigh build_cell_list", "neigh build_cell_list\nneigh rebuild_test"))
    assert len(fast) == len(slow) >= 5, "missing output frames"
    ok = True
    for step, (a, b) in enumerate(zip(fast, slow)):
        pos = np.abs((a[:, 1:4] - b[:, 1:4] + box / 2) % box - box / 2).max()
        acc = np.abs(a[:, -3:] - b[:, -3:]).max()
        ok &= pos < 1e-3 and acc < 0.05
        print(f"frame {step}: max position difference {pos:.1e} A, max acceleration difference {acc:.1e}")
    print(f"run time {t_fast:.1f} s, rebuilding every step {t_slow:.1f} s   {'PASS' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
