#!/bin/bash
#SBATCH --account=jerelle
#SBATCH --nodes=1               # node count
#SBATCH --ntasks=16               # total number of tasks across all nodes
#SBATCH --cpus-per-task=1        # cpu-cores per task (>1 if multi-threaded tasks)
#SBATCH --mem-per-cpu=500MB         # memory per cpu-core (4G is default)
#SBATCH --time=05:20:00          # total run time limit (HH:MM:SS)



module purge
module load intel/2024.2
module load intel-mkl/2024.2
module load intel-mpi/gcc/2021.13
module load anaconda3/2023.9
conda activate lammps-env
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export SRUN_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:~/.local/lib64/:~/.conda/envs/lammps-env/lib

srun  ~/.local/bin/lmp_viscPkg -in NVT_slab.in


