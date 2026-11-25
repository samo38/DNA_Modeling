#!/usr/bin/env bash
#SBATCH --job-name=dna-rg
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail

# Set these to the run directory and LAMMPS executable.
work_dir="/home/saeed/dna_sim/run_1"
lmp_path="/home/saeed/dna_sim/lmp"

# Submit with: sbatch rg.slurm 200
target_nm=${1:-200}
cd "$work_dir"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export FI_PROVIDER="${FI_PROVIDER:-shm}"
output="rg_${SLURM_JOB_ID}"

mpirun -np "${SLURM_NTASKS}" "$lmp_path" -in in.rg \
    -var data init.lmp.data -var rg_target_nm "$target_nm" \
    -var output "$output" -log "${output}.log"
