#!/bin/bash
#SBATCH --time=02-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --job-name=Nup49_lowcharge_lifetime_calc.py
#SBATCH --mail-type=ALL
#SBATCH --partition=shortq
source ~/.bashrc
module purge
module add gmx

source activate 1bpa


sbatch --dependency=afternotok:${SLURM_JOBID} $0

python Nup49_lowcharge_lifetime_calc.py &> Nup49_lowcharge_lifetime_calc.log

exit_code=$(tail -1  Nup49_lowcharge_lifetime_calc.log)
exit_code="${exit_code: -1}"

echo $exit_code
