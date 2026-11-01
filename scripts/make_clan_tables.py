#!/usr/bin/env python3
"""Results workbook and csv tables for the clan analysis; prints summary numbers."""
import argparse
import csv
import math
import os

import openpyxl

SETS = [("aubel_dn", "de novo"), ("aubel_r", "random"), ("disprot", "DisProt"),
        ("uniprot_IDPs_removed_low_disorder", "UniProt")]
PANEL = ["FERM_M", "E-set", "WW", "Ubiquitin", "Other(eIF4e)", "SH3", "PDZ-like", "PKinase", "PH"]
M = "global_markov"


def wilcoxon(x, y):
    d = [a - b for a, b in zip(x, y) if a != b]
    order = sorted(d, key=abs)
    ranks, i, tie = {}, 0, 0.0
    while i < len(order):
        j = i
        while j + 1 < len(order) and abs(order[j + 1]) == abs(order[i]):
            j += 1
        ranks[abs(order[i])] = (i + j + 2) / 2
        tie += (j - i + 1) ** 3 - (j - i + 1)
        i = j + 1
    n = len(d)
    w = sum(ranks[abs(v)] for v in d if v > 0)
    sd = math.sqrt(n * (n + 1) * (2 * n + 1) / 24 - tie / 48)
    return w, math.erfc(abs(w - n * (n + 1) / 4) / sd / math.sqrt(2))


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run_dir", required=True)
    ap.add_argument("--motif_dir", required=True)
    ap.add_argument("--old_dir", required=True, help="results of the earlier 176-regex analysis, for the regression check")
    ap.add_argument("--out", required=True)
    ap.add_argument("--csv_dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.csv_dir, exist_ok=True)
    with open(os.path.join(a.motif_dir, "motif_annotation.tsv"), newline="", encoding="utf-8") as fh:
        ann = {r["motif_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    sheets = {}
    motifs, fold = [], {}
    for ds, label in SETS:
        for r in read_csv(os.path.join(a.run_dir, "consensus_clan", ds + "_motif_probabilities.csv")):
            x = ann[r["motif_id"]]
            motifs.append({"regex": r["motif_regex"], "dataset": label, "clans": x["clans"],
                           "momap_names": x["momap_names"], "n_baits": x["n_baits"], "length": r["motif_length"],
                           "observed": r["observed_total_hits"], "sequences_with_hit": r["observed_sequences_with_hit"],
                           "expected_markov": r[f"E_total_hits_{M}"], "fold_markov": r[f"fold_enrichment_{M}"],
                           "q_markov": r[f"q_value_{M}"], "fold_iid": r["fold_enrichment_global_iid"],
                           "q_iid": r["q_value_global_iid"]})
            fold.setdefault(label, {})[r["motif_id"]] = float(r[f"fold_enrichment_{M}"])
    sheets["Motifs"] = motifs
    groups = []
    for name, sub in (("clan", "consensus_clan"), ("momap", "consensus_momap")):
        rows = []
        for ds, label in SETS:
            for r in read_csv(os.path.join(a.run_dir, sub, ds + "_group_enrichment.csv")):
                rows.append({"group": r["group"], "dataset": label, "n_regexes": r["n_motifs"],
                             "observed_sites": r["observed_union_hits"],
                             "sequences_with_hit": r["observed_sequences_with_hit"],
                             "expected_markov": r[f"E_union_hits_{M}"], "fold_markov": r[f"fold_enrichment_{M}"],
                             "p_markov": r[f"p_value_{M}"], "q_markov": r[f"q_value_{M}"],
                             "fold_iid": r["fold_enrichment_global_iid"], "q_iid": r["q_value_global_iid"],
                             "regexes": r["motif_ids"]})
        sheets["Clans" if name == "clan" else "MoMap_names"] = rows
    sens = []
    for clan in PANEL:
        for ds, label in SETS:
            row = {"clan": clan, "dataset": label}
            for tag, sub in (("consensus", "consensus_clan"), ("no2mer", "consensus_clan_no2mer"), ("ashi", "ashi_clan")):
                r = {x["group"]: x for x in read_csv(os.path.join(a.run_dir, sub, ds + "_group_enrichment.csv"))}[clan]
                row[f"fold_{tag}"] = r[f"fold_enrichment_{M}"]
                row[f"q_{tag}"] = r[f"q_value_{M}"]
                row[f"n_regexes_{tag}"] = r["n_motifs"]
            sens.append(row)
    sheets["Sensitivity"] = sens
    sheets["Robustness"] = [{k: ("NA" if v == "-1" else v) for k, v in r.items()}
                            for r in read_csv(os.path.join(a.run_dir, "clan_robustness.csv"))]
    sheets["Direct_test"] = read_csv(os.path.join(a.csv_dir, "Direct_test_de_novo_vs_random.csv"))
    sheets["Met_start_null"] = read_csv(os.path.join(a.csv_dir, "Met_start_null_sensitivity.csv"))
    reg = []
    worst_e = 0.0
    for ds, label in SETS:
        old = {r["motif_regex"]: r for r in read_csv(os.path.join(a.old_dir, ds + "_motif_probabilities.csv"))}
        new = read_csv(os.path.join(a.run_dir, "consensus_clan", ds + "_motif_probabilities.csv"))
        shared = [r for r in new if r["motif_regex"] in old]
        same = sum(r["observed_total_hits"] == old[r["motif_regex"]]["observed_total_hits"] for r in shared)
        de = max(abs(float(r[f"E_total_hits_{M}"]) / float(old[r["motif_regex"]][f"E_total_hits_{M}"]) - 1) for r in shared)
        worst_e = max(worst_e, de)
        reg.append({"dataset": label, "shared_regexes": len(shared), "observed_identical": same,
                    "max_rel_diff_expected": de})
    sheets["Regression_vs_176_regexes"] = reg
    paired = []
    ids = list(fold["de novo"])
    for x, y in (("de novo", "random"), ("DisProt", "random"), ("UniProt", "random"), ("de novo", "DisProt")):
        s, p = wilcoxon([fold[x][i] for i in ids], [fold[y][i] for i in ids])
        d = sorted(fold[x][i] - fold[y][i] for i in ids)
        paired.append({"comparison": f"{x} vs {y}", "n_regexes": len(ids),
                       "n_nonzero": sum(v != 0 for v in d), "w_plus": s, "p": p,
                       "median_diff": (d[len(d) // 2] + d[(len(d) - 1) // 2]) / 2})
    sheets["Paired_tests"] = paired
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for name, rows in sheets.items():
        ws = wb.create_sheet(name)
        head = list(rows[0].keys())
        ws.append(head)
        for r in rows:
            vals = []
            for h in head:
                v = r.get(h)
                try:
                    v = float(v)
                except (TypeError, ValueError):
                    pass
                vals.append(v)
            ws.append(vals)
        with open(os.path.join(a.csv_dir, name + ".csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=head)
            w.writeheader()
            w.writerows(rows)
    wb.save(a.out)
    print("regression", reg)
    print("paired", paired)
    for label in ("de novo", "random", "DisProt", "UniProt"):
        print(label, "enriched regexes q<=.05", sum(1 for r in motifs if r["dataset"] == label and float(r["q_markov"]) <= 0.05), "of", len(ids))
    print("enriched clans (of 34) / MoMap names (of 88):")
    for s in ("Clans", "MoMap_names"):
        print(s, {l: sum(1 for r in sheets[s] if r["dataset"] == l and float(r["q_markov"]) <= 0.05 and float(r["fold_markov"]) > 1) for _, l in SETS})
    print("SENS de novo/random/DisProt")
    for r in sens:
        if r["dataset"] != "UniProt":
            print(r["clan"][:12].ljust(12), r["dataset"].ljust(8), *[f"{float(r['fold_' + t]):.3f}/{float(r['q_' + t]):.1e}/{r['n_regexes_' + t]}" for t in ("consensus", "no2mer", "ashi")])
    print("DRIVERS de novo vs random, per clan")
    fr = {r["regex"]: r for r in motifs if r["dataset"] == "random"}
    for clan in PANEL:
        rows = [r for r in motifs if r["dataset"] == "de novo" and clan in r["clans"].split("; ")]
        rows.sort(key=lambda r: -(float(r["observed"]) - float(r["expected_markov"])))
        print(clan, [(r["regex"], int(r["observed"]), round(float(r["expected_markov"]), 1), round(float(r["fold_markov"]), 2), "q%.0e" % float(r["q_markov"]), "R%.2f" % float(fr[r["regex"]]["fold_markov"])) for r in rows[:4]])


if __name__ == "__main__":
    main()
