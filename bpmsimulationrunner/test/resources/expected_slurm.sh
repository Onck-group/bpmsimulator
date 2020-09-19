#!/bin/bash
#SBATCH --time=02-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --job-name=example.py
#SBATCH --mail-type=ALL
#SBATCH --partition=shortq

module add gmx

conda activate 1bpa



python example.py &> example.log

