#!/bin/bash
#SBATCH --job-name=motif_dpunion
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=1000G
#SBATCH --output=motif_dpunion_%j.out
#SBATCH --error=motif_dpunion_%j.err
# Clan analysis repeated with the DisProt regions of each entry merged (every residue once).
# The other three sets are linked unchanged; their outputs must equal results_clan.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export ENGINE_DIR=scripts
M=motifs_clan
F=fasta_disprot_union
C=cache_disprot_union
OUT=results_clan_disprot_union
for d in "${F}" "${C}" "${OUT}"; do
    if [ -e "${d}" ]; then echo "already exists, nothing done: ${d}"; exit 1; fi
done
mkdir "${F}" "${C}" "${OUT}"
echo "Start: $(date)  Node: $(hostname)  Job: ${SLURM_JOB_ID}"
python3 scripts/merge_disprot_regions.py --fasta fasta/disprot.fasta \
    --out "${F}/disprot.fasta" --report "${OUT}/disprot_union_report.txt"
cat "${OUT}/disprot_union_report.txt"
for s in aubel_dn aubel_r uniprot_IDPs_removed_low_disorder; do
    ln -s "../fasta/${s}.fasta" "${F}/${s}.fasta"
    ln -s "../cache/${s}.background.npz" "${C}/${s}.background.npz"
done
md5sum scripts/*.py ${M}/* fasta/disprot.fasta ${F}/*.fasta
python3 -c "import sys,numpy,scipy;print(sys.version.split()[0],numpy.__version__,scipy.__version__)"
python3 validation/test_null_model_calculations.py --replicates 300
SETS="aubel_dn aubel_r disprot uniprot_IDPs_removed_low_disorder"
run() {
    python3 scripts/motif_enrichment.py --fasta_directory "${F}" --datasets ${SETS} \
        --motifs "$1" --groups "$2" --cache_directory "${C}" --output_directory "$3" --cores 80
}
run ${M}/motifs_consensus.txt ${M}/groups_clan.tsv ${OUT}/consensus_clan
run ${M}/motifs_consensus.txt ${M}/groups_momap.tsv ${OUT}/consensus_momap
run ${M}/motifs_consensus.txt ${M}/groups_clan_no2mer.tsv ${OUT}/consensus_clan_no2mer
run ${M}/motifs_ashi.txt ${M}/groups_clan_ashi.tsv ${OUT}/ashi_clan
python3 scripts/clan_robustness.py --fasta_directory "${F}" \
    --motifs ${M}/motifs_consensus.txt --groups ${M}/groups_clan.tsv --bait_table ${M}/bait_motif_table.tsv \
    --results_dir ${OUT}/consensus_clan --cache_directory "${C}" --out ${OUT}/clan_robustness.csv \
    --clans FERM_M E-set WW Ubiquitin "Other(eIF4e)" SH3 PDZ-like PKinase PH \
    --seed 1112068 --sims 10000 --boots 10000 --cores 80
echo "== unchanged sets must be identical to results_clan:"
for sub in consensus_clan consensus_momap consensus_clan_no2mer ashi_clan; do
    for s in aubel_dn aubel_r uniprot_IDPs_removed_low_disorder; do
        for f in results_clan/${sub}/${s}_*.csv; do
            if cmp -s "${f}" "${OUT}/${sub}/$(basename "${f}")"; then echo "same ${sub}/$(basename "${f}")"; else echo "DIFFERENT ${sub}/$(basename "${f}")"; fi
        done
    done
done
echo "Completed: $(date)"
