#!/usr/bin/env python3
"""Check CAVIAR's Ewald virial, kinetic pressure term and box updates.

Usage: python3 run.py /path/to/CAVIAR
The reference virial is a numerical derivative of an independent Ewald energy
with respect to scaling the box and the molecular centres (rigid molecules).
"""
import importlib.util, os, re, subprocess, sys, tempfile
import numpy as np

spec = importlib.util.spec_from_file_location(
    "ewald_ref", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "t5-ewald-forces", "run.py"))
t5 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t5)

N = len(t5.CENTRES)
L0 = t5.L.copy()
X = np.vstack([t5.GEOM + c for c in t5.CENTRES])
Q = np.tile(t5.QMOL, N)
MASS = np.tile(t5.MASS, N)
MOL = np.repeat(range(N), 3)
COM = np.array([(MASS[MOL == m] @ X[MOL == m]) / MASS[MOL == m].sum() for m in range(N)])[MOL]


def energy(scale, dipole):
    t5.L = L0 * scale
    u = t5.reference(X + (scale - 1) * COM, Q, MOL, dipole)[1]
    t5.L = L0.copy()
    return u


def run(binary, text):
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "in.casl"), "w").write(text)
        out = subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d,
                             capture_output=True, text=True, timeout=120).stdout
        files = {f: open(os.path.join(d, f)).read() for f in os.listdir(d) if f.startswith("o_")}
    return out, files


def virial_script(dipole):
    s = t5.script(dipole)
    # bond lengths that match the starting geometry exactly, so that SHAKE only
    # has to counteract the forces
    d = float(np.linalg.norm(t5.GEOM[0] - t5.GEOM[2]))
    s = s.replace("0 1.0\n", f"0 {d:.15f}\n")
    s = s.replace("adata add_molecule_group mg", "adata add_molecule_group mg\nadata pressure_process 1\nadata debug_virial 1")
    s = s.replace("sim run\n", "constraint shake c\nc dt 0.0001\nc set_atom_data adata\nc set_domain dom\n"
                  "c bond_type 0 1\nc error_tolerance 1e-13\nsim add_constraint c\nsim run\n")
    # Look at the third step: in the first one (no earlier SHAKE correction in the
    # velocities) the constraint correction is not yet the steady dt^2 F / m.
    return s.replace("sim dt 0.000001", "sim dt 0.0001").replace("sim final_step 1", "sim final_step 3")


def main(binary):
    ok = True
    V = L0.prod()

    def report(name, got, ref, tol):
        nonlocal ok
        passed = abs(got - ref) <= tol * abs(ref)
        ok &= passed
        print(f"{name:34s} CAVIAR {got:11.5g}   reference {ref:11.5g}   {'PASS' if passed else 'FAIL'}")

    for dipole in (False, True):
        h = 1e-5
        ref = -(energy(1 + h, dipole) - energy(1 - h, dipole)) / (2 * h)
        out, _ = run(binary, virial_script(dipole))
        m = re.findall(r"Constraint: (\S+) ExternalForce:\s*\S+ Force: (\S+)", out)
        got = 3 * V * (float(m[-1][0]) + float(m[-1][1])) if m else float("nan")
        report(f"virial, rigid water, dipole={int(dipole)}", got, ref, 2e-3)

    # kinetic term: 2K/(3V), also when there are constraints
    s = virial_script(False).replace("adata debug_virial 1", "adata debug_virial 1\nadata add_random_velocity 1 1.0")
    s = s.replace("wr xyz_step 1", "wr xyz_step 1\nwr xyz_output_velocity 1")
    out, files = run(binary, s)
    p1 = float(re.findall(r"p1: (\S+)", out)[-1])
    rows = [r.split() for r in files["o_xyz.xyz"].split("\n") if len(r.split()) >= 8][-3 * N:]
    mass = np.where(np.array([int(r[0]) for r in rows]) == 0, 15.999, 1.0)
    vel = np.array([r[5:8] for r in rows], float)
    report("kinetic pressure term", p1, (mass[:, None] * vel**2).sum() / (3 * V), 1e-3)

    # moving rigid molecules: no velocity along the bonds, and at every instant
    # atomic virial = molecular virial - 2 K_rotational
    s = virial_script(False).replace("adata debug_virial 1", "adata debug_virial 1\nadata add_random_velocity 1 1.0")
    s = s.replace("wr xyz_step 1", "wr xyz_step 2\nwr xyz_output_velocity 1")
    out, files = run(binary, s)
    m = re.findall(r"Constraint: (\S+) ExternalForce:\s*\S+ Force: (\S+)", out)[2]  # step 2
    rows = [r.split() for r in files["o_xyz.xyz"].split("\n") if len(r.split()) >= 8][-3 * N:]
    pos = np.array([r[2:5] for r in rows], float)
    vel = np.array([r[5:8] for r in rows], float)
    ids = [int(r[1]) for r in rows]
    order = np.argsort(ids)
    pos, vel = pos[order], vel[order]
    bond = max(abs((pos[a] - pos[b]) @ (vel[a] - vel[b])) for n in range(N)
               for a, b in ((3 * n, 3 * n + 1), (3 * n, 3 * n + 2), (3 * n + 1, 3 * n + 2))
               if np.abs(pos[a] - pos[b]).max() < 5)
    passed = bond < 1e-3
    ok &= passed
    print(f"largest r.v along a rigid bond {bond:.1e}   {'PASS' if passed else 'FAIL'}")
    # whole molecules, moved next to their first atom, then their centres of mass
    mol_com, k_rot = np.zeros_like(pos), 0.0
    for n in range(N):
        a = slice(3 * n, 3 * n + 3)
        p = pos[a] - L0 * np.round((pos[a] - pos[3 * n]) / L0)
        pos[a] = p
        mol_com[a] = MASS[a] @ p / MASS[a].sum()
        vc = MASS[a] @ vel[a] / MASS[a].sum()
        k_rot += 0.5 * (MASS[a][:, None] * (vel[a] - vc)**2).sum()
    h = 1e-5
    u = []
    for sc in (1 + h, 1 - h):
        t5.L = L0 * sc
        u.append(t5.reference(pos + (sc - 1) * mol_com, Q, MOL, False)[1])
        t5.L = L0.copy()
    ref = -(u[0] - u[1]) / (2 * h) - 2 * k_rot
    report("virial, moving rigid water", 3 * V * (float(m[0]) + float(m[1])), ref, 1e-2)

    # after the barostat changes the box, the reciprocal sum must follow it
    s = t5.script(False).replace("adata add_molecule_group mg", "adata add_molecule_group mg\nadata pressure_process 1")
    s = s.replace("sim run\n", "constraint Berendsen_barostat b\nb tp 0.001\nb kappa 1.0\nb pressure 1.0\nb xi_max 0.02\n"
                  "b step 5\nb dt 0.001\nb set_atom_data adata\nb set_domain dom\nsim add_constraint b\nsim run\n")
    s = s.replace("sim final_step 1", "sim final_step 4").replace("wr xyz_step 1", "wr xyz_step 3\nwr volume_step 3")
    # the barostat acts after step 0; the frame of step 3 has forces from the new box
    out, files = run(binary, s)
    scale = (float(files["o_volume.txt"].split()[-1]) / V) ** (1 / 3)
    rows = [r.split() for r in files["o_xyz.xyz"].split("\n") if len(r.split()) >= 8][-3 * N:]
    pos = np.array([r[2:5] for r in rows], float)
    acc = np.array([r[5:8] for r in rows], float)
    ids = [int(r[1]) for r in rows]
    mass = MASS[ids]
    t5.L = L0 * scale
    F = t5.reference(pos, Q[ids], MOL[ids], False)[0]
    t5.L = L0.copy()
    err = np.abs(acc - F / mass[:, None]).max()
    passed = abs(scale - 1) > 1e-3 and err < 2e-3
    ok &= passed
    print(f"forces after box scaling by {scale:.4f}   max error {err:.2e}   {'PASS' if passed else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1])
