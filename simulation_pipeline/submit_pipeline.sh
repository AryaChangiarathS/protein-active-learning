#!/bin/bash
#SBATCH --job-name=idp-pipeline
#SBATCH --account=jerelle
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:30:00

# --- Edit these four lines ---
SEQ1=seq1.fasta
SEQ2=seq2.fasta
LAMMPS=~/.local/bin/lmp_viscPkg
TEMP=300          # NVT production temperature in K
# ------------------------------

module purge
module load intel/2024.2
module load intel-mkl/2024.2
module load intel-mpi/gcc/2021.13
module load anaconda3/2023.9
conda activate lammps-env

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export SRUN_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:~/.local/lib64/:~/.conda/envs/lammps-env/lib

python3 main.py "$SEQ1" "$SEQ2" "$LAMMPS" "$TEMP"