# Methane-methane PMF, matching the GROMACS umbrella setup

* `gro2casl.py`: CAVIAR input for one window from a .gro file.
* `run_windows.sh`: all windows as a SLURM job array.
* `wham.py`: PMF with error bars, from CAVIAR `o_pull.txt` or GROMACS `pullx.xvg`.

Known differences from the GROMACS setup: one Berendsen group instead of two,
SHAKE/RATTLE instead of LINCS/SETTLE, different initial velocities, no
dispersion correction (no effect on forces at constant volume). Runs cannot be
restarted yet.
