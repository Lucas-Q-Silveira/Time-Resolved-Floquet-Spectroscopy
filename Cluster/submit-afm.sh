#!/bin/bash
#SBATCH --job-name=afm_drive
#SBATCH --array=0-49
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --partition=short
#SBATCH --output=logs/afm_drive_%A_%a.log

# One (A0, omega) point per array task; let BLAS use the task's cores
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

mkdir -p logs

file=afm_drive.py


job_id=${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}
label=Hubbard

L=32

N_t=300
t_max=15.0

J=1.0
U=10.0

# (A0, omega) grid: task_idx = A_idx * N_omega + omega_idx
# N_A * N_omega = 5 * 10 = 50 tasks  ->  --array=0-49
A0_list="0.5,1.0,1.5,2.0,3.0"
omega_list="0.0,1.0,3.0,5.0,7.0,8.0,10.0,13.0,15.0,20.0"

task_idx=${SLURM_ARRAY_TASK_ID:-0}

conda run -p /home/l.silveira/project_venv python3 "$file" \
    "$L" "$N_t" "$t_max" "$J" "$U" "$A0_list" "$omega_list" \
    "$task_idx" "$job_id" "$label"
