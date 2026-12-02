#!/bin/bash
#SBATCH --job-name=hub
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --array=1-70
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=4G
#SBATCH --partition=short
#SBATCH --output=logs/hub_%A_%a.log

export OMP_NUM_THREADS=1

file=spinful.py

task_id=$SLURM_ARRAY_TASK_ID
job_id=$SLURM_ARRAY_JOB_ID

L=16
n_jobs=10

# Driven run: fixed Peierls amplitude, scan over drive frequency.
A0=1.0
U0=10.0
V0=0.0

# Half filling (particle-hole symmetric point, <Ntot>=1).
filling=1.0

# Parameter scan over omega, driven (A0=1.0), U0=10.0, V0=0.0, at half filling:
#   omega = (0.0, 1.0, 5.0, 7.0, 10.0, 13.0, 20.0) -> 7 values
# Each omega run with n_jobs (10) partitions.
# Total array size = 7 * 10 = 70.
omega_list=(0.0 1.0 5.0 7.0 10.0 13.0 20.0)

# Each block of n_jobs (10) consecutive task_ids handles one omega value.
# Within a block, id runs 1..n_jobs to partition the energy array in the .py.
combo=$(((task_id - 1) / n_jobs))      # 0..6   -> which omega
id=$(((task_id - 1) % n_jobs + 1))     # 1..10  -> energy-array partition index

omega=${omega_list[$combo]}

global_dir="results_id${job_id}"
mkdir -p $global_dir

results_dir="${global_dir}/results_L${L}_U${U0}_V${V0}_A${A0}_w${omega}_n${filling}"
mkdir -p $results_dir

omega_dir="${results_dir}/omegas"
mkdir -p $omega_dir

correlation_dir="${results_dir}/correlations"
mkdir -p $correlation_dir

conda run -p /home/l.silveira/project_venv python3 "$file" \
    "$id" "$n_jobs" "$omega_dir" "$correlation_dir" "$L" "$U0" "$V0" "$A0" "$omega" "$filling"