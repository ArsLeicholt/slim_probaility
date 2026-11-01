#!/bin/bash
#SBATCH --job-name=met_null
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=met_null_%j.out
#SBATCH --error=met_null_%j.err
export OMP_NUM_THREADS=1
python3 -B scripts/met_null_sensitivity.py scripts results_clan/consensus_clan motifs_clan cache results_clan/Met_start_null_sensitivity.csv
echo finished
