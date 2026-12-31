#!/bin/bash -l
# Turbulence in the flux tube on Raven (MPCDF), one node. First raven_build.sh, then in this directory:
#   sbatch job.sh
# Submit it again to continue a run: it restarts from the last state and appends.
# On another cluster: change the #SBATCH lines, MODULES and HERMES.
#SBATCH --job-name=island-tube
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=72      # NXPE * NYPE below
#SBATCH --time=24:00:00           # The maximum on Raven
#SBATCH --output=%x.%j.out

set -e
here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}
cd "$here"
MODULES=${MODULES:-raven_modules.sh}     # The modules of the build. MODULES=none to load nothing
HERMES=${HERMES:-$here/../../../../build-raven/hermes-3}
LAUNCH=${LAUNCH:-srun}                   # Or for example "mpirun -np 72"
RUN=${RUN:-/ptmp/$USER/island-tube/w7x}  # Directory of the run; made here
GRID=${GRID:-w7x_128x36.nc}   # 128 radial cells of 0.39 mm, 36 along the field
MZ=${MZ:-96}                  # Binormal cells: 0.31 mm. An even number with factors 2, 3 and 5 only
NXPE=${NXPE:-8}               # Processes in x: 128 / NXPE >= 2. In y: tasks / NXPE, a divisor of 18
HOURS=${HOURS:-23.5}          # Stop before the time limit of the job
SEED=${SEED:-0.01}

[ "$MODULES" = none ] || source "$MODULES"
export OMP_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
options="mesh:file=$GRID MZ=$MZ NXPE=$NXPE"
if [ ! -e "$RUN/started" ]; then
  mkdir -p "$RUN"
  cp -n BOUT.inp "$RUN/"
  # The initial state with every process's part, then a field-aligned perturbation on it
  $LAUNCH "$HERMES" -d "$RUN" $options nout=0 > "$RUN/init.log"
  python3 seed.py "$RUN" "$GRID" "$SEED"
  touch "$RUN/started"
  $LAUNCH "$HERMES" -d "$RUN" restart $options wall_limit="$HOURS"
else
  $LAUNCH "$HERMES" -d "$RUN" restart append $options wall_limit="$HOURS"
fi
