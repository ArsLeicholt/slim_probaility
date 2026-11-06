#!/usr/bin/env python3
"""DisProt results of the clan analysis for three versions of the DisProt set, side by side.

as_run: the 13,347 region entries used on 2026-11-01; dedup: distinct sequences; union: regions of each
entry merged so that every residue occurs once. Reads the run folders and the csv tables made by
manuscript_numbers.py and make_clan_tables.py for each version; writes one csv and a text summary.
"""
import argparse
import csv
import os

PANEL = ["FERM_M", "E-set", "WW", "Ubiquitin", "Other(eIF4e)", "SH3", "PDZ-like", "PKinase", "PH"]
M = "global_markov"


def rd(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", nargs=3, action="append", required=True, metavar=("NAME", "RUN_DIR", "CSV_DIR"))
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows, summary = [], []
    for name, run, csv_dir in a.variant:
        mp = rd(os.path.join(run, "consensus_clan", "disprot_motif_probabilities.csv"))
        grp = {r["group"]: r for r in rd(os.path.join(run, "consensus_clan", "disprot_group_enrichment.csv"))}
        mom = rd(os.path.join(run, "consensus_momap", "disprot_group_enrichment.csv"))
        no2 = {r["group"]: r for r in rd(os.path.join(run, "consensus_clan_no2mer", "disprot_group_enrichment.csv"))}
        ashi = {r["group"]: r for r in rd(os.path.join(run, "ashi_clan", "disprot_group_enrichment.csv"))}
        rob = {r["clan"]: r for r in rd(os.path.join(run, "clan_robustness.csv")) if r["dataset"] == "disprot"}
        paired = {r["comparison"]: r for r in rd(os.path.join(csv_dir, "Paired_tests.csv"))}
        enr = lambda rs: sum(1 for r in rs if float(r[f"q_value_{M}"]) <= 0.05 and float(r[f"fold_enrichment_{M}"]) > 1)
        summary.append(
            f"{name}: {mp[0]['num_sequences']} sequences ({mp[0]['num_runs']} stretches), {mp[0]['total_length']} residues; "
            f"enriched (Markov, q<=0.05): regexes {sum(1 for r in mp if float(r[f'q_value_{M}']) <= 0.05)}/106, "
            f"clans {enr(grp.values())}/34, names {enr(mom)}/88; "
            f"Wilcoxon DisProt vs random p={float(paired['DisProt vs random']['p']):.2g} "
            f"(median diff {float(paired['DisProt vs random']['median_diff']):.3f}), "
            f"de novo vs DisProt p={float(paired['de novo vs DisProt']['p']):.2g} "
            f"(median diff {float(paired['de novo vs DisProt']['median_diff']):.3f})")
        for c in PANEL:
            g, r = grp[c], rob[c]
            rows.append({
                "variant": name, "clan": c, "observed_sites": g["observed_union_hits"],
                "sequences_with_site": g["observed_sequences_with_hit"], "num_sequences": g["num_sequences"],
                "expected_markov": f"{float(g[f'E_union_hits_{M}']):.2f}",
                "fold_markov": f"{float(g[f'fold_enrichment_{M}']):.3f}", "q_markov": f"{float(g[f'q_value_{M}']):.3g}",
                "fold_iid": f"{float(g['fold_enrichment_global_iid']):.3f}", "q_iid": f"{float(g['q_value_global_iid']):.3g}",
                "fold_no2mer": f"{float(no2[c][f'fold_enrichment_{M}']):.3f}", "q_no2mer": f"{float(no2[c][f'q_value_{M}']):.3g}",
                "fold_ashi": f"{float(ashi[c][f'fold_enrichment_{M}']):.3f}", "q_ashi": f"{float(ashi[c][f'q_value_{M}']):.3g}",
                "boot_fold_95": f"{float(r['boot_fold_lo']):.3f}-{float(r['boot_fold_hi']):.3f}",
                "sim_dispersion": f"{float(r['sim_dispersion']):.3f}", "p_sim_upper": f"{float(r['p_sim_upper']):.3g}",
                "recount_identical": str(r["observed_re"] == r["observed"] and r["seqs_with_hit_re"] == r["seqs_with_hit"]),
            })
    with open(os.path.join(a.outdir, "DisProt_variant_comparison.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    lines = summary + [""]
    for c in PANEL:
        lines.append(c.ljust(13) + "  ".join(
            f"{r['variant']} {r['fold_markov']} (q {r['q_markov']}, sim p {r['p_sim_upper']}, disp {r['sim_dispersion']})"
            for r in rows if r["clan"] == c))
    text = "\n".join(lines) + "\n"
    with open(os.path.join(a.outdir, "DisProt_variant_summary.txt"), "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
