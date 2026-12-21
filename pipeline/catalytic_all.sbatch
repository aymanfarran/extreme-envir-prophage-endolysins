#!/bin/bash
#SBATCH --job-name=catalytic_all
#SBATCH --partition=batch
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
export PATH=${CONDA_PREFIX_ROOT:?set CONDA_PREFIX_ROOT to your conda envs directory}/prophage/bin:$PATH
python3 ${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/scripts/catalytic_check_all.py
