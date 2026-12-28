#!/usr/bin/env python3
"""Single-configuration comparison of CAVIAR with LAMMPS for the water/methane system.

Usage: python3 compare.py /path/to/CAVIAR water-methane.casl
Runs CAVIAR for 1500 NVT steps (no umbrella, no barostat), then computes forces
and the force virial of that configuration with LAMMPS. LAMMPS has no
shifted-force LJ of CAVIAR's form, so that shift is added here.
Needs numpy and the lammps Python package.
"""
import os, re, subprocess, sys, tempfile
import numpy as np
from lammps import lammps

MASS = [15.9994, 1.008, 1.0, 12.0]
Q = [-.8476, .4238, .0757, -.3028]
EPS = np.array([.650629, 0, .1317, .4577])          # kJ/mol
SIG = np.array([3.16557, 0, 2.6495, 3.3996])
KE, KCAL, L, RC, ALPHA = 1389.38550539, 4.184, 25.0, 9.0, 0.347


def caviar(binary, script):
    s = open(script).read()
    s = re.sub(r"^sim add_force_field f_us.*$", "", s, flags=re.M)
    s = re.sub(r"^sim add_constraint c_ber_bar.*$", "", s, flags=re.M)
    s = re.sub(r"^(adata pressure_process 1.*)$", r"\1\nadata debug_virial 1", s, flags=re.M)
    s = s[:s.index("sim initial_step 0")]
    s = re.sub(r"^(\w+ (xyz|energy|temperature|pressure|volume)_step) \d+.*$", r"\1 1500", s, flags=re.M)
    s = s.replace("sim add_writer", "WR_EXTRA\nsim add_writer", 1)
    name = re.search(r"^writer\s+\S+\s+(\S+)", s, flags=re.M).group(1)
    s = s.replace("WR_EXTRA", f"{name} xyz_output_acceleration 1")
    s += "sim initial_step 0\nsim final_step 1501\nsim run\nexit\n"
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "in.casl"), "w").write(s)
        out = subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d,
                             capture_output=True, text=True, timeout=280).stdout
        lines = open(os.path.join(d, "o_xyz.xyz")).read().split("\n")
    i, frames = 0, []
    while i < len(lines):
        if lines[i].strip().isdigit():
            n = int(lines[i])
            frames.append(np.array([l.split() for l in lines[i + 2:i + 2 + n]], float))
            i += n + 2
        else:
            i += 1
    v = re.findall(r"Constraint: \S+ ExternalForce:\s*\S+ Force: (\S+)", out)
    f = frames[-1]
    diag = np.array(re.findall(r"ForceDiag: (\S+) (\S+) (\S+)", out)[1500], float)
    return f[:, 0].astype(int), f[:, 1:4], f[:, -3:], 3 * L**3 * float(v[1500]), diag


def topology(types):
    """methanes first (5 atoms each, carbon = type 3), then waters (H, H, O)"""
    bonds, angles, mol, i, m = [], [], [], 0, 0
    while i < len(types):
        if types[i] == 2 or types[i] == 3:
            c = i + int(np.where(types[i:i + 5] == 3)[0][0])
            h = [j for j in range(i, i + 5) if j != c]
            bonds += [(j, c) for j in h]
            angles += [(a, c, b) for k, a in enumerate(h) for b in h[k + 1:]]
            size = 5
        else:
            assert list(types[i:i + 3]) == [1, 1, 0]
            bonds += [(i, i + 1), (i + 1, i + 2), (i + 2, i)]
            size = 3
        mol += [m] * size
        i += size
        m += 1
    return bonds, angles, mol


def reference(types, x):
    bonds, angles, mol = topology(types)
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none"])
    qs = (KE / KCAL / 332.06371) ** 0.5   # same Coulomb constant as CAVIAR
    cmd = lmp.command
    for c in ("units real", "atom_style full", "boundary p p p",
              f"region r block {-L/2} {L/2} {-L/2} {L/2} {-L/2} {L/2}",
              "create_box 4 r bond/types 1 angle/types 1 extra/bond/per/atom 4 "
              "extra/angle/per/atom 6 extra/special/per/atom 8"):
        cmd(c)
    for i, (t, p) in enumerate(zip(types, x)):
        cmd(f"create_atoms {t+1} single {p[0]} {p[1]} {p[2]}")
        cmd(f"set atom {i+1} mol {mol[i]+1} charge {Q[t]*qs:.10f}")
    for t in range(4):
        cmd(f"mass {t+1} {MASS[t]}")
    cmd(f"pair_style lj/cut/coul/long {RC} {RC}")   # as "cutoff 9.0" of electrostatic_ewald_r
    cmd("pair_modify table 0")
    for i in range(4):
        for j in range(i, 4):
            cmd(f"pair_coeff {i+1} {j+1} {np.sqrt(EPS[i]*EPS[j])/KCAL} {(SIG[i]+SIG[j])/2}")
    for c in ("bond_style zero", "bond_coeff *", "angle_style harmonic",
              f"angle_coeff 1 {329.95/2/KCAL} {np.degrees(1.891)}", "special_bonds lj/coul 0 0 0",
              "kspace_style ewald 1e-6", f"kspace_modify gewald {ALPHA} kmax/ewald 10 10 10"):
        cmd(c)
    for a, b in bonds:
        cmd(f"create_bonds single/bond 1 {a+1} {b+1} special yes")
    for a, b, c in angles:
        cmd(f"create_bonds single/angle 1 {a+1} {b+1} {c+1} special no")
    cmd("compute v all pressure NULL virial")
    cmd("thermo_style custom step c_v")
    cmd("run 0")
    ids = lmp.numpy.extract_atom("id")[:len(x)]
    F = np.empty((len(x), 3))
    F[ids - 1] = lmp.numpy.extract_atom("f")[:len(x)] * KCAL
    tensor = lmp.numpy.extract_compute("v", 0, 1)[:3]  # xx, yy, zz in atm
    W = L**3 * np.array(tensor, float) * 101325 * 1e-30 * 6.02214076e23 / 1000

    # CAVIAR's LJ force: F(r) - F(rc) r / rc
    mol = np.array(mol)
    for i in range(len(x) - 1):
        d = x[i] - x[i + 1:]
        d -= L * np.round(d / L)
        r = np.linalg.norm(d, axis=1)
        j = np.arange(i + 1, len(x))
        m = (r < RC) & (mol[j] != mol[i])
        e = np.sqrt(EPS[types[i]] * EPS[types[j[m]]])
        sg = (SIG[types[i]] + SIG[types[j[m]]]) / 2
        coef = 4 * e * (12 * sg**12 / RC**14 - 6 * sg**6 / RC**8)   # f_i = coef * (x_j - x_i)
        f = -coef[:, None] * d[m]
        F[i] += f.sum(0)
        F[j[m]] -= f
        W += -(coef[:, None] * d[m]**2).sum(0)
    return F, W


def main(binary, script):
    types, x, acc, w_caviar, diag = caviar(binary, script)
    F, w_ref = reference(types, x)
    mass = np.array(MASS)[types]
    diff = np.linalg.norm(acc * mass[:, None] - F, axis=1)
    rms = np.sqrt((F**2).sum(1).mean())
    rel = np.sqrt((diff**2).mean()) / rms
    print(f"atoms {len(types)}   rms force {rms:.4g}   rms difference {np.sqrt((diff**2).mean()):.3g}"
          f"   relative {rel:.2e}   max difference {diff.max():.3g}  (kJ/mol/A)")
    print(f"force virial: CAVIAR {w_caviar:.6g}   LAMMPS {w_ref.sum():.6g} kJ/mol")
    print("per axis    : CAVIAR", np.round(diag, 1), "  LAMMPS", np.round(w_ref, 1))
    ok = rel < 2e-4 and diff.max() < 0.2 and np.abs(diag - w_ref).max() < 3
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
