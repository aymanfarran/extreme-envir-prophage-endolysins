#!/bin/bash
#SBATCH --job-name=eemc_consensus
#SBATCH --partition=batch
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%j.out
python3 ${PROJECT_ROOT:?set PROJECT_ROOT to the project directory}/scripts/consensus.py
