# Motif enrichment in de novo microproteins

Code for the computational motif analysis (Figure 4d and SI Text) of Menart *et al.* (2026).

The analysis asks whether the short linear motifs (SLiMs) of a motif collection occur in a set of
protein sequences more often than expected from the sequences themselves. It

- counts the occurrences of every regular expression (overlapping matches counted),
- computes the expected number of occurrences exactly under null models fitted to each sequence set
  (first-order Markov model, the primary model; composition-only model; position-specific variants),
- reports fold enrichment (observed / expected), a one-sided Poisson p value and a Benjamini–Hochberg q value,
- combines all regular expressions of a domain type into one pattern (a site counts once if any of them
  starts there) and tests these domain-type sites in the same way.

## Repository layout

```
scripts/
  prepare_motif_set.py          bait table (xlsx) -> motif file, domain-type groups, annotation tables
  motif_enrichment.py           main analysis
  make_results_table.py         results workbook (xlsx) and CSV tables
  plot_domain_enrichment.py     panel and supplementary heatmap by domain type (176 regular expressions)
  filter_by_disorder.py         IUPred3 filter used to build the UniProt set
  prepare_clan_motif_set.py     cleaned bait table (xlsx) -> motif files, clan and motif-name groups, annotation tables
  clan_robustness.py            independent recount, Markov-null simulation and sequence bootstrap of the clan counts
  met_start_check.py            number of clan sites that start at residue 1
  met_null_sensitivity.py       clan enrichment with residue 1 fixed to Met in the Markov null
  manuscript_numbers.py         direct de novo vs random test (Fisher, Benjamini-Hochberg) and the numbers quoted in the text
  make_clan_tables.py           results workbook (xlsx) and CSV tables of the clan analysis
  plot_clan_enrichment.py       Figure 4d panel by clan and supplementary heatmap of all clans
  merge_disprot_regions.py      DisProt FASTA -> regions of each DisProt entry merged, every annotated residue once
  dedup_disprot_fasta.py        DisProt FASTA -> identical sequences removed (variant used for comparison)
  compare_disprot_variants.py   DisProt results of the clan analysis for several versions of the DisProt set
validation/
  test_null_model_calculations.py   checks against complete enumeration, simulation and direct calculation
  compare_with_reference.py         compares two result folders value by value
  reference_implementation/
    motif_propability.py            earlier implementation (position-by-position dynamic programming),
                                    used to validate motif_enrichment.py
motifs/
  motifs.txt                    176 unique regular expressions (>id / pattern)
  motif_groups.tsv              domain type of every regular expression (68 domain types)
  motif_annotation.tsv          one row per regular expression with its domain types, domains and baits
  bait_motif_table.tsv          one row per bait domain (261) with its regular expression and domain type
slurm/
  run_motif_enrichment.slurm    complete run on one cluster node
  run_clan_update.slurm         clan analysis: tests, four enrichment runs and the robustness checks
  run_met_check.slurm           residue-1 site counts, Wilcoxon and Fisher checks
  run_met_null.slurm            sensitivity analysis with residue 1 fixed to Met
  run_disprot_union.slurm       clan analysis with the merged DisProt set (other sets unchanged and compared)
  run_disprot_dedup.slurm       clan analysis with identical DisProt sequences removed (comparison only)
input_script_tracking.csv       the input files of each script (the inputs themselves are not included)
```

## Requirements

Python 3.9 or later with the packages in `requirements.txt`. `filter_by_disorder.py` also needs
[IUPred3](https://iupred3.elte.hu).

## Input data (not included)

One FASTA file per sequence set, all in one folder. The file names define the dataset names:

| file | content |
|---|---|
| `aubel_dn.fasta` | 3,750 human de novo sequences (Aubel *et al.*, Genome Biol. Evol. 2024) |
| `aubel_r.fasta` | 3,750 random sequences of the same study (identical lengths, similar composition) |
| `disprot.fasta` | DisProt release 2025_06: 13,347 records, one per annotated disordered region and annotation term; the clan analysis uses these regions merged per protein (see below) |
| `uniprot_IDPs_removed_low_disorder.fasta` | UniProtKB/Swiss-Prot release 2025_04 without DisProt entries (573,403 sequences), filtered with `filter_by_disorder.py` (510,643 sequences) |

```bash
python3 scripts/filter_by_disorder.py uniprot_IDPs_removed.fasta \
    uniprot_IDPs_removed_low_disorder.fasta --iupred3_dir <IUPred3 folder>
```

Motif patterns use uppercase amino-acid letters, `.` for any residue and `[ABC]` for one of the listed
residues. `prepare_motif_set.py` builds the files in `motifs/` from a table with the columns `bait`,
`domain`, `pfam_accession` and `motif_regex`:

```bash
python3 scripts/prepare_motif_set.py --table baits.xlsx --outdir motifs
```

## Running the analysis

```bash
python3 scripts/motif_enrichment.py --fasta_directory fasta --motifs motifs/motifs.txt \
    --groups motifs/motif_groups.tsv --cache_directory cache --output_directory results --cores 80
python3 scripts/make_results_table.py --results_dir results --annotation motifs/motif_annotation.tsv \
    --baits motifs/bait_motif_table.tsv --out results/motif_enrichment_results.xlsx --csv_dir results/csv
python3 scripts/plot_domain_enrichment.py --results_dir results --baits motifs/bait_motif_table.tsv \
    --outdir figures
```

The amino-acid and dipeptide counts of every FASTA file (global and per position bin) and the encoded
sequences are computed once and stored in the cache folder; later runs with other motifs reuse them.
All four sequence sets with the 176 regular expressions take about 3 min on 80 cores and less than
10 GB of memory (UniProt set: 182 million residues).

`slurm/run_motif_enrichment.slurm` runs the tests and all three steps on one cluster node.

## Analysis by bait clan

The clan analysis applies the same test to the cleaned bait table (217 baits, 34 clans, 106 consensus
regular expressions), combining all regular expressions of a clan. It also reports results with the original
regular expressions (152), without two-residue motifs, and for the 88 motif names. The table and the motif
files built from it (`motifs_clan/`) are not included. The table needs the columns `bait_id`,
`bait_accession`, `bait_gene_name`, `bait_domain`, `bait_clan`, `recognition_subclass`,
`recognition_subclass_MoMap`, `ASHI_regex` and `subclass_consensus`. `--old_dir results` compares the shared
regular expressions with the run above. All commands start from the repository root; `--wait` holds each step
until its job has finished, because the next step reads its output:

```bash
python3 scripts/prepare_clan_motif_set.py --table <bait table>.xlsx --outdir motifs_clan
sbatch --wait slurm/run_clan_update.slurm
sbatch --wait slurm/run_met_null.slurm
mkdir -p results_clan/csv
cp results_clan/Met_start_null_sensitivity.csv results_clan/csv/
python3 scripts/manuscript_numbers.py results_clan motifs_clan results_clan/csv
python3 scripts/make_clan_tables.py --run_dir results_clan --motif_dir motifs_clan --old_dir results \
    --out results_clan/clan_motif_enrichment_results.xlsx --csv_dir results_clan/csv
python3 scripts/plot_clan_enrichment.py --results_dir results_clan/consensus_clan \
    --baits motifs_clan/bait_motif_table.tsv --outdir figures_clan \
    --no2mer_dir results_clan/consensus_clan_no2mer
```

`slurm/run_met_check.slurm` prints the residue-1 site counts behind the sensitivity analysis.

### DisProt regions merged

The DisProt FASTA lists a region once per annotation term, and different regions of one protein can overlap,
so the same residues occur several times. `scripts/merge_disprot_regions.py` places the regions of every DisProt
entry at their positions (`pos=start-end` in the header) and joins overlapping or adjacent regions, so that every
annotated residue occurs once; identical stretches are then kept once. This merged set is the
DisProt set of the clan analysis. `slurm/run_disprot_union.slurm` repeats the clan analysis with it; the other
three sets are linked unchanged and the job checks that their outputs equal `results_clan`. The variant that only
removes identical sequences (`scripts/dedup_disprot_fasta.py`, `slurm/run_disprot_dedup.slurm`) was run for
comparison (to include it, make its tables in the same way and add `--variant dedup ...` to the last command).
Tables and figures are then made as above, with `results_clan_disprot_union` in place of `results_clan`. In the
sheet `Regression_vs_20261009`, the DisProt row then differs by design, because the earlier run used the
records as listed:

```bash
sbatch --wait slurm/run_disprot_union.slurm
mkdir -p results_clan_disprot_union/csv
cp results_clan/Met_start_null_sensitivity.csv results_clan_disprot_union/csv/
python3 scripts/manuscript_numbers.py results_clan_disprot_union motifs_clan results_clan_disprot_union/csv
python3 scripts/make_clan_tables.py --run_dir results_clan_disprot_union --motif_dir motifs_clan --old_dir results \
    --out results_clan_disprot_union/clan_motif_enrichment_results.xlsx --csv_dir results_clan_disprot_union/csv
python3 scripts/plot_clan_enrichment.py --results_dir results_clan_disprot_union/consensus_clan \
    --baits motifs_clan/bait_motif_table.tsv --outdir figures_clan_disprot_union \
    --no2mer_dir results_clan_disprot_union/consensus_clan_no2mer
python3 scripts/compare_disprot_variants.py --variant as_listed results_clan results_clan/csv \
    --variant merged results_clan_disprot_union results_clan_disprot_union/csv --outdir disprot_comparison
```

## Output

For every `<dataset>.fasta`:

- `<dataset>_motif_probabilities.csv`: one row per regular expression with the observed occurrences, the
  number of sequences with an occurrence, and the expected occurrences, fold enrichment, p and q value
  under four null models (global first-order Markov, global composition (IID), position-specific IID and
  position-specific Markov with five relative position bins); the expected number of sequences with an
  occurrence; a chi-square test for positional bias.
- `<dataset>_group_enrichment.csv`: one row per domain type, for the union of its regular expressions,
  under the global Markov and composition models.
- `<dataset>_motif_positional_details.csv`: observed and expected occurrences per position bin.
- `<dataset>_positional_aa_frequencies.csv`: amino-acid frequencies per position bin.
- `<dataset>_k1.csv`, `<dataset>_k2.csv`: amino-acid and dipeptide counts.

`make_results_table.py` adds the comparison of de novo and random sequences (number of sequences
containing a motif, Fisher's exact test) and paired Wilcoxon signed-rank tests between the sequence sets.

## Validation

```bash
python3 validation/test_null_model_calculations.py
```

compares the expected counts, the probabilities of at least one occurrence and the domain-type
expectations with complete enumeration of all sequences of up to five residues, with simulated sequences,
and with a direct position-by-position calculation of the position-specific models.

`validation/reference_implementation/motif_propability.py` evaluates the same null models position by
position. Its results agree with `motif_enrichment.py` (identical observed counts; expected counts within a
relative difference of 2e-10). It is much slower, so run it on a folder with the de novo, random and DisProt
files only (the UniProt set would take days). Its positional-bias test distributes the expected total by
residues per bin rather than by possible start positions, so exclude those columns when comparing:

```bash
python3 validation/reference_implementation/motif_propability.py --fasta_directory fasta_small \
    --distribution_directory reference --motif_directory motifs --max_k 3 --cores 80
python3 validation/compare_with_reference.py --new_dir results --ref_dir reference \
    --datasets aubel_dn aubel_r disprot --out comparison.csv \
    --exclude bin_1_expected bin_2_expected bin_3_expected bin_4_expected bin_5_expected \
              chi2_statistic p_value_positional positional_bias_chi2 positional_bias_pvalue
```
