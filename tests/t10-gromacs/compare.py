#!/usr/bin/env python3
"""Forces of one water/methane configuration: CAVIAR against GROMACS.

  python3 compare.py /path/to/CAVIAR conf.gro      (needs numpy and 'gmx')

Both use force-switched LJ, PME (converged: fine mesh, high order) and no
restraints. Water O-H and H-H forces are compared as they are, i.e. without
constraint forces.
"""
import os, re, subprocess, sys, tempfile
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "umbrella"))
import gro2casl as g

MDP = """integrator = md
nsteps = 0
nstfout = 1
cutoff-scheme = Verlet
verlet-buffer-tolerance = -1
rlist = 0.9
rcoulomb = 0.9
rvdw = 0.9
vdw-modifier = force-switch
rvdw-switch = 0.85
coulombtype = PME
ewald-rtol = 1e-5
pme-order = 8
fourierspacing = 0.05
constraints = none
continuation = yes   ; keep the coordinates exactly as in the file
pbc = xyz
"""


def topology(mols):
    s = ["[ defaults ]", "1 2 yes 0.5 0.8333", "[ atomtypes ]"]
    for i, (name, mass, q, eps, sigma) in enumerate(g.TYPES):
        s.append(f"{name} {6 + i} {mass} {q} A {sigma / 10:.8f} {eps}")
    s += ["[ moleculetype ]", "CH4 3", "[ atoms ]", "1 CT 1 CH4 C1 1 -0.3028 12.0"]
    s += [f"{i} HC 1 CH4 H{i-1} {i} 0.0757 1.0" for i in range(2, 6)]
    s += ["[ bonds ]"] + [f"1 {i} 1 0.1092 282250" for i in range(2, 6)]
    s += ["[ angles ]"] + [f"{a} 1 {b} 1 108.35 329.95" for a in range(2, 6) for b in range(a + 1, 6)]
    # GROMACS has no bond forces in CAVIAR's counterpart (rigid): zero them
    s = [re.sub(r" 282250$", " 0", line) for line in s]
    s += ["[ moleculetype ]", "SOL 2", "[ atoms ]", "1 OW 1 SOL OW 1 -0.8476 15.9994", "2 HW 1 SOL HW1 1 0.4238 1.008",
          "3 HW 1 SOL HW2 1 0.4238 1.008", "[ settles ]", "1 1 0.1 0.1633", "[ exclusions ]", "1 2 3", "2 1 3", "3 1 2",
          "[ system ]", "x", "[ molecules ]", "CH4 2", f"SOL {len(mols) - 2}"]
    return "\n".join(s) + "\n"


def gromacs(gro, mols, d):
    open(os.path.join(d, "t.top"), "w").write(topology(mols))
    open(os.path.join(d, "s.mdp"), "w").write(MDP)
    env = dict(os.environ, GMX_MAXBACKUP="-1", OMP_NUM_THREADS="1")
    for cmd in (["grompp", "-f", "s.mdp", "-c", os.path.abspath(gro), "-p", "t.top", "-o", "s.tpr", "-maxwarn", "5"],
                ["mdrun", "-s", "s.tpr", "-deffnm", "s", "-nt", "1"],
                ["traj", "-s", "s.tpr", "-f", "s.trr", "-of", "f.xvg", "-xvg", "none"]):
        r = subprocess.run(["gmx"] + cmd, cwd=d, input="0\n", capture_output=True, text=True, env=env)
        if r.returncode:
            sys.exit(r.stderr[-2000:])
    values = np.array(open(os.path.join(d, "f.xvg")).read().split(), float)[1:]
    return values.reshape(-1, 3) / 10  # kJ/mol/nm -> kJ/mol/A


def caviar(binary, atoms, box, d):
    s = g.script(atoms, box, 1, grid=64, order=6, restraints=False, dt=1e-7)
    s = s.replace("neigh cutoff_extra_coef 1.1", "neigh cutoff_extra_coef 1.0")
    s = re.sub(r"^adata add_random_velocity.*$", "", s, flags=re.M)
    s = re.sub(r"^sim add_constraint.*$", "", s, flags=re.M)
    s = s.replace("wr temperature_step 1000", "wr xyz_output_acceleration 1").replace("wr xyz_step 100000", "wr xyz_step 1")
    open(os.path.join(d, "in.casl"), "w").write(s)
    subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d, capture_output=True, timeout=280)
    lines = open(os.path.join(d, "o_xyz.xyz")).read().split("\n")
    n = len(atoms)
    assert int(lines[0]) == n, f"CAVIAR has {lines[0]} atoms, expected {n}"
    frame = np.array([l.split() for l in lines[2:2 + n]], float)
    types = frame[:, 0].astype(int)
    return frame[:, -3:] * np.array([t[1] for t in g.TYPES])[types][:, None]


def main(binary, gro):
    atoms, box = g.read_gro(gro)
    mols = g.molecules(atoms)
    with tempfile.TemporaryDirectory() as d:
        ref = gromacs(gro, mols, d)
        got = caviar(binary, atoms, box, d)
    diff = np.linalg.norm(got - ref, axis=1)
    rms = np.sqrt((ref**2).sum(1).mean())
    error = np.sqrt((diff**2).mean())
    print(f"atoms {len(atoms)}  rms force {rms:.4g}  rms difference {error:.3g}  relative {error / rms:.2e}"
          f"  max difference {diff.max():.3g}  methane max {diff[:10].max():.3g}  (kJ/mol/A)")
    ok = error / rms < 1e-3
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
