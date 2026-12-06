#!/bin/bash
#SBATCH --account=f202509655cpcaa2x
#SBATCH --job-name=boost_convergence
#SBATCH --partition=large-x86
#SBATCH --ntasks-per-node=128
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH -N 1 #nodes
#SBATCH --time=72:00:00
#SBATCH --mail-user=marcobrito@ua.pt
#SBATCH --mail-type=none
# Submit with: sbatch --array=0-2 test/boost_convergence.slurm /path/to/proca_test_...
# If --spectral-high was set during preparation, use --array=0-3 instead.
set -euo pipefail
SCRIPT=/projects/F202407872CPCAA2/marcobrito/ET_ID/Cactus/repos/UAvThorns/UAv_ProcaStarPuncture/test/cluster_convergence.py
RUN_DIR=${1:-/projects/F202407872CPCAA2/marcobrito/ET_ID/Cactus/repos/UAvThorns/proca-tests}
cases=(grid_0 grid_1 grid_2 spectral_high)
case_name=${cases[${SLURM_ARRAY_TASK_ID:?submit as a job array}]}
python3 "$SCRIPT" run "$RUN_DIR" "$case_name" --launcher "srun -n ${SLURM_NTASKS}" --threads "${SLURM_CPUS_PER_TASK:-1}"
