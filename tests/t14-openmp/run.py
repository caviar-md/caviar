#!/usr/bin/env python3
"""Forces with 1 and with several OpenMP threads have to agree.

Usage: python3 run.py /path/to/CAVIAR   (built with CAVIAR_WITH_OPENMP=ON)
A race does not show in every run, so this can miss one; it cannot prove safety.
"""
import os, subprocess, sys, tempfile
import numpy as np

L, N = 20.0, 6
FORCES = {
    "lj": ["cutoff 8", "epsilon_atom 0 1", "epsilon_atom 1 1", "sigma_atom 0 2.5", "sigma_atom 1 2.5", "@dom", "@nl"],
    "electrostatic": ["k_electrostatic 10", "@dom", "@nl"],
    "electrostatic_short_range": ["k_electrostatic 10", "cutoff 8", "beta 0.1", "@dom", "@nl"],
    "electrostatic_ewald1d": ["k_electrostatic 10", "cutoff 8", "num_mirrors 1", "sigma 1", "@dom", "@nl"],
    "spring_bond": ["elastic_coef 0 5", "@dom", "@nl"],
}


def script(name):
    s = ["unique atom a", "a type 0", "a position -0.6 0 0", "unique atom b", "b type 1", "b position 0.6 0 0",
         "unique molecule m", "m add_atom a", "m add_atom b", "m atomic_bond 0 1 0 1.0",
         "unique molecule_group g", "domain box dom"]
    for c in "xyz":
        s += [f"dom {c}min {-L/2}", f"dom {c}max {L/2}"]
    s += ["dom boundary_condition " + ("0 0 1" if name == "electrostatic_ewald1d" else "1 1 1"), "dom generate"]
    for i in range(N):
        for j in range(N):
            for k in range(N):
                p = (np.array([i, j, k]) + .5) * L / N - L / 2 + 0.1 * np.sin([i + 2 * j, j + 3 * k, k + 5 * i])
                s.append(f"g add_molecule m at_position {p[0]:.4f} {p[1]:.4f} {p[2]:.4f}")
    s += ["atom_data basic ad", "ad ghost_cutoff 10", "ad k_b 1.0", "ad set_domain dom", "ad add_type_mass 0 2",
          "ad add_type_charge 0 1", "ad add_type_mass 1 3", "ad add_type_charge 1 -1", "ad add_molecule_group g",
          "neighborlist basic nl", "nl set_atom_data ad", "nl set_domain dom", "nl cutoff 8",
          "nl cutoff_extra_coef 1.2", "nl dt 0.001", "nl build_cell_list",
          f"force_field {name} f", "f set_atom_data ad"]
    for line in FORCES[name]:
        s.append({"@dom": "f set_domain dom", "@nl": "f set_neighborlist nl"}.get(line, "f " + line))
    s += ["writer atom_data wr", "wr set_atom_data ad", "wr set_domain dom", "wr xyz_step 1",
          "wr xyz_output_acceleration 1", "md_simulator basic sim", "sim dt 0.000001", "sim set_atom_data ad",
          "sim integrator_type leap_frog", "sim add_force_field f", "sim add_neighborlist nl", "sim add_writer wr",
          "sim initial_step 0", "sim final_step 1", "sim run", "exit"]
    return "\n".join(s) + "\n"


def run(binary, name, threads):
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "in.casl"), "w").write(script(name))
        r = subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d, capture_output=True, text=True,
                           timeout=60, env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
        path = os.path.join(d, "o_xyz.xyz")
        if not os.path.exists(path):
            raise RuntimeError(" ".join(l for l in r.stdout.split("\n") if "ERR" in l or ".cpp" in l)[-200:])
        lines = open(path).read().split("\n")
    n = 2 * N**3
    return np.array([l.split()[-3:] for l in lines[2:2 + n]], float)


def main(binary):
    ok = True
    for name in FORCES:
        try:
            one = run(binary, name, 1)
            scale = np.abs(one).max()
            worst = max(np.abs(run(binary, name, 8) - one).max() for _ in range(5))
            passed = scale > 0 and worst < 1e-4 * scale
            print(f"{name:28s} max |a| {scale:.3g}  max difference {worst:.1e}  {'PASS' if passed else 'FAIL'}")
        except Exception as e:
            passed = False
            print(f"{name:28s} did not run: {e}  FAIL")
        ok &= passed
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1])
