#!/bin/bash
#SBATCH --job-name=motif_enrichment
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=64G
#SBATCH --output=motif_enrichment_%j.out
#SBATCH --error=motif_enrichment_%j.err

set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

python3 validation/test_null_model_calculations.py
python3 scripts/motif_enrichment.py --fasta_directory fasta --motifs motifs/motifs.txt \
    --groups motifs/motif_groups.tsv --cache_directory cache --output_directory results \
    --cores "${SLURM_CPUS_PER_TASK}"
python3 scripts/make_results_table.py --results_dir results --annotation motifs/motif_annotation.tsv \
    --baits motifs/bait_motif_table.tsv --out results/motif_enrichment_results.xlsx --csv_dir results/csv
python3 scripts/plot_domain_enrichment.py --results_dir results --baits motifs/bait_motif_table.tsv --outdir figures
