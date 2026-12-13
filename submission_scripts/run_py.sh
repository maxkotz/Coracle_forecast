#!/bin/bash
# SLURM job: one Python script with its arguments, from the repository root. Usage: sbatch [options] submission_scripts/run_py.sh <script.py> [arguments]
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --ntasks=1
module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate "${CONDA_ENV:-climate}"
python -u -W ignore "$@"
