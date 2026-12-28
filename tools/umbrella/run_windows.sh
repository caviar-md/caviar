#!/bin/bash
# One CAVIAR job per umbrella window (SLURM job array).
# Put the windows' starting structures (the nvt-eq*.gro files) in windows/,
# set the range to their number, then:  sbatch run_windows.sh
#SBATCH --job-name=caviar-us
#SBATCH --ntasks=1
#SBATCH --time=3-00:00:00
#SBATCH --array=1-19

CAVIAR=${CAVIAR:-$HOME/caviar/build/CAVIAR}
TOOLS=${TOOLS:-$HOME/caviar/tools/umbrella}

gro=$(ls "$PWD"/windows/*.gro | sed -n "${SLURM_ARRAY_TASK_ID}p")
dir=run/$(basename "$gro" .gro)
mkdir -p "$dir" && cd "$dir" || exit 1
python3 "$TOOLS/gro2casl.py" "$gro" -o window.casl --steps 1200000 --seed "$SLURM_ARRAY_TASK_ID"
"$CAVIAR" -i window.casl > log.txt

# When all windows are done (the first 200 ps of 1.2 ns are equilibration):
#   python3 $TOOLS/wham.py --skip 0.1667 run/*/o_pull.txt
