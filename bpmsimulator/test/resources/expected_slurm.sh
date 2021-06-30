#!/bin/bash
#SBATCH --time=02-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --job-name=Nup49_lowcharge_calc.py
#SBATCH --mail-type=ALL
#SBATCH --partition=shortq
source ~/.bashrc
module add gmx

source activate 1bpa



python Nup49_lowcharge_calc.py &> Nup49_lowcharge_calc.log

