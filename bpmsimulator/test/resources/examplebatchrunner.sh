#!/bin/bash
#SBATCH --time=02-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=56
#SBATCH --job-name=jobarray_calc.py
#SBATCH --mail-type=ALL
#SBATCH --partition=shortq
source ~/.bashrc
module add gmx

source activate 1bpa




mpirun -np 56 python jobarray_calc.py &> jobarray_calc.log

exit_code=$(tail -1  jobarray_calc.log)
exit_code="${exit_code: -1}"

echo $exit_code
