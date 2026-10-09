#!/usr/bin/env python3
import argparse
import csv
import math
import os
import sys

COLUMNS = [
    "observed_any", "observed_total_hits", "observed_hits_per_10k", "P_dataset_ge1_markov",
    "E_total_hits_global_markov", "fold_enrichment_global_markov", "p_value_global_markov",
    "q_value_global_markov", "E_total_hits_global_iid", "fold_enrichment_global_iid",
    "p_value_global_iid", "q_value_global_iid", "E_total_hits_position_specific_iid",
    "fold_enrichment_position_specific_iid", "p_value_position_specific_iid",
    "q_value_position_specific_iid", "E_total_hits_position_specific_markov",
    "fold_enrichment_position_specific_markov", "p_value_position_specific_markov",
    "q_value_position_specific_markov", "positional_bias_chi2", "positional_bias_pvalue",
    "num_sequences", "total_length",
]
POSITIONAL = ["bin_%d_observed" % i for i in range(1, 6)] + ["bin_%d_expected" % i for i in range(1, 6)] + [
    "chi2_statistic", "p_value_positional"]


def read(path, key="motif_id"):
    with open(path, newline="", encoding="utf-8") as fh:
        return {row[key]: row for row in csv.DictReader(fh)}


def rel_diff(a, b):
    a = float(a)
    b = float(b)
    if a == b:
        return 0.0
    scale = max(abs(a), abs(b))
    if scale < 1e-300:
        return 0.0
    return abs(a - b) / scale


def compare(new_dir, ref_dir, base, tol, rows_out, exclude=frozenset()):
    worst = 0.0
    n_values = 0
    n_fail = 0
    for suffix, cols in (("_motif_probabilities.csv", COLUMNS), ("_motif_positional_details.csv", POSITIONAL)):
        new = read(os.path.join(new_dir, base + suffix))
        ref = read(os.path.join(ref_dir, base + suffix))
        if set(new) != set(ref):
            print(f"{base}{suffix}: motif sets differ", file=sys.stderr)
            n_fail += 1
        for motif_id in ref:
            if motif_id not in new:
                continue
            if new[motif_id]["motif_regex"] != ref[motif_id]["motif_regex"]:
                n_fail += 1
            for col in cols:
                if col in exclude:
                    continue
                a, b = new[motif_id][col], ref[motif_id][col]
                if col in ("observed_any",):
                    d = 0.0 if int(a) == int(b) else 1.0
                else:
                    d = rel_diff(a, b)
                n_values += 1
                worst = max(worst, d)
                ok = d <= tol
                if not ok:
                    n_fail += 1
                rows_out.append([base, suffix.strip("_").replace(".csv", ""), motif_id, col, a, b, f"{d:.3g}",
                                 "ok" if ok else "DIFF"])
    return n_values, n_fail, worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--new_dir", required=True)
    ap.add_argument("--ref_dir", required=True)
    ap.add_argument("--datasets", nargs="+", required=True)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--exclude", nargs="*", default=[], help="columns not compared")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rows = []
    total_fail = 0
    for base in args.datasets:
        n, f, w = compare(args.new_dir, args.ref_dir, base, args.tol, rows, set(args.exclude))
        total_fail += f
        print(f"{base}: {n} values compared, {f} beyond relative tolerance {args.tol:g}, largest relative difference {w:.3g}")
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["dataset", "file", "motif_id", "column", "new", "reference", "relative_difference", "status"])
        w.writerows(rows)
    sys.exit(1 if total_fail else 0)


if __name__ == "__main__":
    main()
