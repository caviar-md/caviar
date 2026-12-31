
## What is this directoy?

This directory contains the test suit which all of them have to be done before
each version release. It also contains some tests for the implementation of the
algorithms.


After any new version or after any change in CAVIAR syntax, all of the
scripts for the runtime tests have to be checked and updated.


Categories of the tests:
- build with all permutations of cmake options.
- run with all permutations of cmake options.



## t5-ewald-forces

`python3 tests/t5-ewald-forces/run.py /path/to/CAVIAR` (needs numpy).
Compares Ewald accelerations, with and without the dipole term, against an
independent sum.

## t6-pressure

`python3 tests/t6-pressure/run.py /path/to/CAVIAR` (needs numpy).
Ewald virial with rigid water against a numerical volume derivative, the kinetic
pressure term, and forces after the barostat has changed the box.

## t7-lammps

`python3 tests/t7-lammps/compare.py /path/to/CAVIAR water-methane.casl`
(needs numpy and the lammps Python package). Forces and force virial of one
configuration of the water/methane system against LAMMPS.

## t8-pppm

`python3 tests/t8-pppm/run.py /path/to/CAVIAR` (needs numpy).
Forces and virial of electrostatic_pppm against a converged Ewald sum.

## t9-parrinello-rahman

`python3 tests/t9-parrinello-rahman/run.py /path/to/CAVIAR` (needs numpy).
Per-axis virial against numerical derivatives, and the box trajectory against
the equation of motion.

## t10-gromacs, t11-pull

`python3 tests/t10-gromacs/compare.py /path/to/CAVIAR conf.gro` compares forces
with GROMACS (needs `gmx`). `python3 tests/t11-pull/run.py /path/to/CAVIAR`
checks the position restraints and the pull.

## t12-neighborlist

`python3 tests/t12-neighborlist/run.py /path/to/CAVIAR conf.gro` (needs numpy).
A normal run must give the same trajectory as one that chooses the ghost atoms
and rebuilds the neighbor list in every step (`neigh rebuild_test`).

## t13-integrators

`python3 tests/t13-integrators/run.py /path/to/CAVIAR` (needs numpy).
Energy conservation of leap frog and velocity Verlet, and the Langevin
temperature, each with shake, rattle and m_shake.

## t14-openmp

`python3 tests/t14-openmp/run.py /path/to/CAVIAR` (OpenMP build, needs numpy).
Forces with 1 and 8 threads. A pass does not prove that there is no race.

## t15-parser

`python3 tests/t15-parser/run.py /path/to/CAVIAR`: CASL expressions and assignments.
