#!/bin/bash
#SBATCH --job-name=motif_clan
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=1000G
#SBATCH --output=motif_clan_%j.out
#SBATCH --error=motif_clan_%j.err

set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export ENGINE_DIR=scripts
M=motifs_clan
OUT=results_clan
mkdir -p "${OUT}"
echo "Start: $(date)  Node: $(hostname)  Job: ${SLURM_JOB_ID}"
md5sum scripts/*.py ${M}/* fasta/*.fasta
python3 -c "import sys,numpy,scipy;print(sys.version.split()[0],numpy.__version__,scipy.__version__)"
python3 validation/test_null_model_calculations.py --replicates 300
SETS="aubel_dn aubel_r disprot uniprot_IDPs_removed_low_disorder"
run() {
    python3 scripts/motif_enrichment.py --fasta_directory fasta --datasets ${SETS} \
        --motifs "$1" --groups "$2" --cache_directory cache --output_directory "$3" --cores 80
}
run ${M}/motifs_consensus.txt ${M}/groups_clan.tsv ${OUT}/consensus_clan
run ${M}/motifs_consensus.txt ${M}/groups_momap.tsv ${OUT}/consensus_momap
run ${M}/motifs_consensus.txt ${M}/groups_clan_no2mer.tsv ${OUT}/consensus_clan_no2mer
run ${M}/motifs_ashi.txt ${M}/groups_clan_ashi.tsv ${OUT}/ashi_clan
python3 scripts/clan_robustness.py --fasta_directory fasta \
    --motifs ${M}/motifs_consensus.txt --groups ${M}/groups_clan.tsv --bait_table ${M}/bait_motif_table.tsv \
    --results_dir ${OUT}/consensus_clan --cache_directory cache --out ${OUT}/clan_robustness.csv \
    --clans FERM_M E-set WW Ubiquitin "Other(eIF4e)" SH3 PDZ-like PKinase PH \
    --seed 1112068 --sims 10000 --boots 10000 --cores 80
echo "Completed: $(date)"
