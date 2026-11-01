#!/bin/bash
#SBATCH --job-name=met_chk
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=met_chk_%j.out
#SBATCH --error=met_chk_%j.err
python3 -B scripts/met_start_check.py motifs_clan/bait_motif_table.tsv fasta
python3 -B - <<'P'
import csv
from scipy.stats import wilcoxon, fisher_exact
d='results_clan/consensus_clan/'
f=lambda n:[float(r["fold_enrichment_global_markov"]) for r in csv.DictReader(open(d+n+"_motif_probabilities.csv"))]
print("wilcoxon dn vs r", wilcoxon(f("aubel_dn"),f("aubel_r"),mode="approx",correction=False))
for c,a,b in (("FERM_M",1315,1226),("WW",369,291),("Ubiquitin",1736,1601),("SH3",1421,1490),("E-set",2114,2207),("PDZ-like",1207,1156),("PKinase",1059,1067),("PH",818,812)):
    print(c,a/3750,b/3750,fisher_exact([[a,3750-a],[b,3750-b]]))
P
