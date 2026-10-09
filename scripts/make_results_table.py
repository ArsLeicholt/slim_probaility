#!/usr/bin/env python3
import argparse
import csv
import math
import os

import numpy as np
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from scipy import stats

DATASETS = [("aubel_dn", "de novo"), ("aubel_r", "random"), ("disprot", "DisProt"),
            ("uniprot_IDPs_removed_low_disorder", "UniProt")]
MODEL_NAMES = {"global_markov": "first-order Markov", "global_iid": "composition (IID)",
               "position_specific_iid": "position-specific IID",
               "position_specific_markov": "position-specific Markov"}
HEADER_FILL = PatternFill("solid", fgColor="DDE5F0")


def read_csv(path, key):
    with open(path, newline="", encoding="utf-8") as fh:
        return {row[key]: row for row in csv.DictReader(fh)}


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return x
    if math.isfinite(v) and v == int(v) and abs(v) < 1e15 and "." not in str(x) and "e" not in str(x).lower():
        return int(v)
    return v


def bh(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [0.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvals[i] * m / rank)
        q[i] = prev
    return q


def fisher(a_hit, a_n, b_hit, b_n):
    table = [[a_hit, a_n - a_hit], [b_hit, b_n - b_hit]]
    odds, p = stats.fisher_exact(table, alternative="two-sided")
    num_ = (a_hit + 0.5) * (b_n - b_hit + 0.5)
    den = (a_n - a_hit + 0.5) * (b_hit + 0.5)
    return float(odds), num_ / den, float(p)


def stars(q):
    if q <= 1e-4:
        return "****"
    if q <= 1e-3:
        return "***"
    if q <= 1e-2:
        return "**"
    if q <= 0.05:
        return "*"
    return "ns"


def write_sheet(wb, title, header, rows, widths=None, note=None):
    ws = wb.create_sheet(title)
    r0 = 1
    if note:
        ws.cell(row=1, column=1, value=note).font = Font(italic=True)
        r0 = 3
    for j, h in enumerate(header, 1):
        c = ws.cell(row=r0, column=j, value=h)
        c.font = Font(bold=True)
        c.fill = HEADER_FILL
        c.alignment = Alignment(wrap_text=True, vertical="top")
    for i, row in enumerate(rows, r0 + 1):
        for j, v in enumerate(row, 1):
            ws.cell(row=i, column=j, value=v)
    ws.freeze_panes = ws.cell(row=r0 + 1, column=2)
    for j in range(1, len(header) + 1):
        ws.column_dimensions[get_column_letter(j)].width = (widths or {}).get(j, 14)
    return ws


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results_dir", required=True)
    ap.add_argument("--annotation", required=True, help="motif_annotation.tsv")
    ap.add_argument("--baits", required=True, help="bait_motif_table.tsv")
    ap.add_argument("--primary_model", default="global_markov", choices=list(MODEL_NAMES))
    ap.add_argument("--validation", nargs="*", default=[], help="label=path pairs of comparison CSVs")
    ap.add_argument("--run_info", default=None, help="text file with run information for the README sheet")
    ap.add_argument("--out", required=True)
    ap.add_argument("--csv_dir", default=None, help="also write the main sheets as CSV here")
    args = ap.parse_args()

    primary = args.primary_model
    secondary = "global_iid" if primary == "global_markov" else "global_markov"
    ann = {r["motif_id"]: r for r in read_tsv(args.annotation)}
    baits = read_tsv(args.baits)
    motif_ids = list(ann)
    res = {ds: read_csv(os.path.join(args.results_dir, f"{ds}_motif_probabilities.csv"), "motif_id")
           for ds, _ in DATASETS}
    grp = {ds: read_csv(os.path.join(args.results_dir, f"{ds}_group_enrichment.csv"), "group")
           for ds, _ in DATASETS}
    pos = {ds: read_csv(os.path.join(args.results_dir, f"{ds}_motif_positional_details.csv"), "motif_id")
           for ds, _ in DATASETS}
    for ds, _ in DATASETS:
        missing = set(motif_ids) - set(res[ds])
        if missing:
            raise SystemExit(f"{ds}: motifs missing from results: {sorted(missing)[:5]}")
    groups = list(grp["aubel_dn"])
    group_baits = {}
    for b in baits:
        group_baits.setdefault(b["domain_type"], []).append(b)

    def f(ds, mid, col):
        return float(res[ds][mid][col])

    direct = {}
    for mid in motif_ids:
        a = int(res["aubel_dn"][mid]["observed_sequences_with_hit"])
        an = int(res["aubel_dn"][mid]["num_sequences"])
        b = int(res["aubel_r"][mid]["observed_sequences_with_hit"])
        bn = int(res["aubel_r"][mid]["num_sequences"])
        odds, odds_hf, p = fisher(a, an, b, bn)
        direct[mid] = [a, an, b, bn, odds, odds_hf, p]
    dq = bh([direct[m][6] for m in motif_ids])
    for m, q in zip(motif_ids, dq):
        direct[m].append(q)

    gdirect = {}
    for g in groups:
        a = int(grp["aubel_dn"][g]["observed_sequences_with_hit"])
        an = int(grp["aubel_dn"][g]["num_sequences"])
        b = int(grp["aubel_r"][g]["observed_sequences_with_hit"])
        bn = int(grp["aubel_r"][g]["num_sequences"])
        odds, odds_hf, p = fisher(a, an, b, bn)
        gdirect[g] = [a, an, b, bn, odds, odds_hf, p]
    gq = bh([gdirect[g][6] for g in groups])
    for g, q in zip(groups, gq):
        gdirect[g].append(q)

    wb = Workbook()
    wb.remove(wb.active)

    readme = wb.create_sheet("README")
    lines = [
        "Motif enrichment in de novo microproteins, random sequences, DisProt regions and UniProt proteins",
        "",
        f"Primary null model: {MODEL_NAMES[primary]} (global). Sensitivity analyses: {MODEL_NAMES[secondary]}, "
        "position-specific IID and position-specific Markov (5 relative position bins), and the model-free "
        "comparison of de novo with random sequences.",
        "Fold enrichment (FE) = observed / expected occurrences (overlapping matches counted). "
        "p = one-sided Poisson upper tail P(X >= observed | expected), i.e. a test for enrichment only. "
        "q = Benjamini-Hochberg across all 176 unique motifs (or all 68 domain types) within one dataset and null model.",
        "Domain-type values treat all regular expressions of a domain type as one pattern: a position counts once if "
        "any of them starts there; expected counts of this union are computed exactly under the same null models.",
        "Direct test (de novo vs random): number of sequences with at least one match in the 3,750 de novo and the "
        "3,750 random sequences, Fisher's exact test (two-sided), BH across motifs or domain types. "
        "Odds ratio with 0.5 added to every cell is given because some motifs never occur in one set.",
        "Note: under the first-order Markov null, two-residue motifs (e.g. FG, WL, [DE]L) are reproduced by "
        "construction (FE close to 1), because the model is fitted on the dipeptide counts of the same sequences.",
        "Sequences are split at non-standard residues (X, B, Z, U, O); each uninterrupted stretch is analysed "
        "as a separate sequence (affects 4 DisProt and 2,229 UniProt sequences).",
        "",
        "Sheets:",
        "  Motifs: one row per unique regular expression (176) with its domain types, domains and baits; observed "
        "and expected occurrences, FE, p and q in every dataset; the direct de novo vs random test.",
        "  Baits: one row per bait (261), with the results of its regular expression.",
        "  Domain_types: one row per domain type (68), union of its regular expressions.",
        "  Paired_tests: Wilcoxon signed-rank tests of per-motif and per-domain-type FE between datasets.",
        "  Model_summary: enriched motifs per dataset and null model, prediction error of each null model, "
        "positional bias.",
        "  All_output: all columns written by motif_enrichment.py for every dataset.",
        "  Validation: agreement with the reference implementation (motif_propability.py).",
    ]
    if args.run_info and os.path.isfile(args.run_info):
        lines += ["", "Run information:"] + [l.rstrip("\n") for l in open(args.run_info, encoding="utf-8")]
    for i, line in enumerate(lines, 1):
        readme.cell(row=i, column=1, value=line)
    readme.column_dimensions["A"].width = 160

    pm, sm = primary, secondary
    header = ["motif", "regular expression", "length", "domain types", "Pfam domains", "n baits", "baits"]
    for _, label in DATASETS:
        header += [f"{label}: observed", f"{label}: sequences with match",
                   f"{label}: expected ({MODEL_NAMES[pm]})", f"{label}: FE ({MODEL_NAMES[pm]})",
                   f"{label}: p ({MODEL_NAMES[pm]})", f"{label}: q ({MODEL_NAMES[pm]})",
                   f"{label}: expected ({MODEL_NAMES[sm]})", f"{label}: FE ({MODEL_NAMES[sm]})",
                   f"{label}: q ({MODEL_NAMES[sm]})"]
    header += ["de novo vs random: odds ratio (sequences)", "de novo vs random: odds ratio +0.5",
               "de novo vs random: p (Fisher)", "de novo vs random: q (BH)"]
    rows = []
    for mid in motif_ids:
        a = ann[mid]
        row = [mid, a["motif_regex"], int(a["motif_length"]), a["domain_types"], a["domains"], int(a["n_baits"]),
               a["baits"]]
        for ds, _ in DATASETS:
            r = res[ds][mid]
            row += [int(r["observed_total_hits"]), int(r["observed_sequences_with_hit"]),
                    float(r[f"E_total_hits_{pm}"]), float(r[f"fold_enrichment_{pm}"]), float(r[f"p_value_{pm}"]),
                    float(r[f"q_value_{pm}"]), float(r[f"E_total_hits_{sm}"]), float(r[f"fold_enrichment_{sm}"]),
                    float(r[f"q_value_{sm}"])]
        d = direct[mid]
        row += [d[4] if math.isfinite(d[4]) else "inf", d[5], d[6], d[7]]
        rows.append(row)
    write_sheet(wb, "Motifs", header, rows, widths={1: 16, 2: 16, 4: 22, 5: 24, 7: 40})
    motif_rows = (header, rows)

    header_b = ["bait", "UniProt accession", "Pfam domain(s)", "Pfam accession(s)", "domain type",
                "regular expression", "motif"]
    for _, label in DATASETS:
        header_b += [f"{label}: FE ({MODEL_NAMES[pm]})", f"{label}: q ({MODEL_NAMES[pm]})",
                     f"{label}: FE ({MODEL_NAMES[sm]})", f"{label}: q ({MODEL_NAMES[sm]})"]
    header_b += ["de novo vs random: odds ratio +0.5", "de novo vs random: q (BH)"]
    rows_b = []
    for b in baits:
        mid = b["motif_id"]
        row = [b["bait"], b["uniprot_accession"], b["domain"], b["pfam_accession"], b["domain_type"],
               b["motif_regex"], mid]
        for ds, _ in DATASETS:
            row += [f(ds, mid, f"fold_enrichment_{pm}"), f(ds, mid, f"q_value_{pm}"),
                    f(ds, mid, f"fold_enrichment_{sm}"), f(ds, mid, f"q_value_{sm}")]
        row += [direct[mid][5], direct[mid][7]]
        rows_b.append(row)
    write_sheet(wb, "Baits", header_b, rows_b, widths={1: 44, 3: 30, 4: 22, 5: 22})
    bait_rows = (header_b, rows_b)

    header_g = ["domain type", "n baits", "n unique regular expressions", "regular expressions"]
    for _, label in DATASETS:
        header_g += [f"{label}: observed sites", f"{label}: sequences with match",
                     f"{label}: expected ({MODEL_NAMES[pm]})", f"{label}: FE ({MODEL_NAMES[pm]})",
                     f"{label}: p ({MODEL_NAMES[pm]})", f"{label}: q ({MODEL_NAMES[pm]})",
                     f"{label}: expected ({MODEL_NAMES[sm]})", f"{label}: FE ({MODEL_NAMES[sm]})",
                     f"{label}: q ({MODEL_NAMES[sm]})"]
    header_g += ["de novo vs random: odds ratio (sequences)", "de novo vs random: odds ratio +0.5",
                 "de novo vs random: p (Fisher)", "de novo vs random: q (BH)"]
    rows_g = []
    for g in groups:
        r0 = grp["aubel_dn"][g]
        row = [g, len(group_baits.get(g, [])), int(r0["n_motifs"]), r0["motif_ids"].replace(";", "; ")]
        for ds, _ in DATASETS:
            r = grp[ds][g]
            row += [int(r["observed_union_hits"]), int(r["observed_sequences_with_hit"]),
                    float(r[f"E_union_hits_{pm}"]), float(r[f"fold_enrichment_{pm}"]), float(r[f"p_value_{pm}"]),
                    float(r[f"q_value_{pm}"]), float(r[f"E_union_hits_{sm}"]), float(r[f"fold_enrichment_{sm}"]),
                    float(r[f"q_value_{sm}"])]
        d = gdirect[g]
        row += [d[4] if math.isfinite(d[4]) else "inf", d[5], d[6], d[7]]
        rows_g.append(row)
    rows_g.sort(key=lambda r: (-r[1], r[0]))
    write_sheet(wb, "Domain_types", header_g, rows_g, widths={1: 30, 4: 50})
    group_rows = (header_g, rows_g)

    header_w = ["level", "null model", "comparison", "n", "median FE (first)", "median FE (second)",
                "median difference", "mean difference", "Wilcoxon statistic", "p (two-sided)"]
    rows_w = []
    pairs = [("aubel_dn", "aubel_r"), ("aubel_dn", "disprot"), ("aubel_r", "disprot"),
             ("aubel_dn", "uniprot_IDPs_removed_low_disorder"), ("aubel_r", "uniprot_IDPs_removed_low_disorder"),
             ("disprot", "uniprot_IDPs_removed_low_disorder")]
    label = dict(DATASETS)
    for level, keys, src, col in (("motifs", motif_ids, res, "fold_enrichment_{}"),
                                  ("domain types", groups, grp, "fold_enrichment_{}")):
        for model in (pm, sm):
            for a, b in pairs:
                x = np.array([float(src[a][k][col.format(model)]) for k in keys])
                y = np.array([float(src[b][k][col.format(model)]) for k in keys])
                w = stats.wilcoxon(x, y)
                rows_w.append([level, MODEL_NAMES[model], f"{label[a]} vs {label[b]}", len(keys),
                               float(np.median(x)), float(np.median(y)), float(np.median(x - y)),
                               float(np.mean(x - y)), float(w.statistic), float(w.pvalue)])
    write_sheet(wb, "Paired_tests", header_w, rows_w, widths={2: 22, 3: 26},
                note="Paired Wilcoxon signed-rank tests on fold enrichment (scipy.stats.wilcoxon, two-sided).")
    paired_rows = (header_w, rows_w)

    header_s = ["dataset", "null model", "motifs enriched (q <= 0.05)", "motifs", "domain types enriched (q <= 0.05)",
                "domain types", "mean relative error |obs - exp| / exp", "median relative error",
                "motifs with positional bias (chi2 p < 0.05)", "motifs testable for positional bias (expected >= 5 per bin)",
                "testable motifs with positional bias"]
    rows_s = []
    for ds, lab in DATASETS:
        for model in ("global_markov", "global_iid", "position_specific_markov", "position_specific_iid"):
            fe_q = [f(ds, m, f"q_value_{model}") for m in motif_ids]
            rel = [abs(f(ds, m, "observed_total_hits") - f(ds, m, f"E_total_hits_{model}")) / f(ds, m, f"E_total_hits_{model}")
                   for m in motif_ids if f(ds, m, f"E_total_hits_{model}") > 0]
            if model.startswith("global"):
                gq_ = sum(float(grp[ds][g][f"q_value_{model}"]) <= 0.05 for g in groups)
                ng = len(groups)
            else:
                gq_, ng = "", ""
            biased = sum(float(pos[ds][m]["p_value_positional"]) < 0.05 for m in motif_ids)
            testable = [m for m in motif_ids if min(float(pos[ds][m][f"bin_{j}_expected"]) for j in range(1, 6)) >= 5]
            biased_t = sum(float(pos[ds][m]["p_value_positional"]) < 0.05 for m in testable)
            rows_s.append([lab, MODEL_NAMES[model], sum(q <= 0.05 for q in fe_q), len(motif_ids), gq_, ng,
                           float(np.mean(rel)), float(np.median(rel)), biased, len(testable), biased_t])
    write_sheet(wb, "Model_summary", header_s, rows_s, widths={1: 12, 2: 24},
                note="Positional bias: chi-square test of observed matches over five relative position bins "
                     "against the bin lengths (independent of the null model, repeated on every row).")
    summary_rows = (header_s, rows_s)

    full_header = None
    full_rows = []
    for ds, lab in DATASETS:
        with open(os.path.join(args.results_dir, f"{ds}_motif_probabilities.csv"), newline="", encoding="utf-8") as fh:
            reader = csv.reader(fh)
            h = next(reader)
            if full_header is None:
                full_header = ["dataset"] + h
            for row in reader:
                full_rows.append([lab] + [num(v) for v in row])
    write_sheet(wb, "All_output", full_header, full_rows)

    header_v = ["check", "values compared", "values beyond tolerance", "largest relative difference",
                "largest relative difference, observed counts", "largest relative difference, expected counts",
                "columns beyond tolerance", "file"]
    rows_v = []
    for item in args.validation:
        lab, path = item.split("=", 1)
        with open(path, newline="", encoding="utf-8") as fh:
            vr = list(csv.DictReader(fh))
        diffs = [float(r["relative_difference"]) for r in vr]
        obs = [float(r["relative_difference"]) for r in vr if "observed" in r["column"]]
        exp_ = [float(r["relative_difference"]) for r in vr if r["column"].startswith("E_total_hits")
                or r["column"].startswith("fold_enrichment")]
        bad_cols = sorted({r["column"] for r in vr if r["status"] != "ok"})
        rows_v.append([lab, len(vr), sum(r["status"] != "ok" for r in vr), max(diffs) if diffs else "",
                       max(obs) if obs else "", max(exp_) if exp_ else "", "; ".join(bad_cols),
                       os.path.basename(path)])
    write_sheet(wb, "Validation", header_v, rows_v, widths={1: 60, 7: 50, 8: 40},
                note="Relative tolerance 1e-9. Differences beyond it occur only in p and q values far in the tail "
                     "(rounding differences in the expected counts are magnified there) and in P_dataset_ge1_markov "
                     "for probabilities below 1e-5, which the earlier implementation computes as 1 - product(1 - p) "
                     "and therefore with less precision.")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    wb.save(args.out)
    if args.csv_dir:
        os.makedirs(args.csv_dir, exist_ok=True)
        for name, (h, rows_) in (("motifs", motif_rows), ("baits", bait_rows), ("domain_types", group_rows),
                                 ("paired_tests", paired_rows), ("model_summary", summary_rows)):
            with open(os.path.join(args.csv_dir, f"{name}.csv"), "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(h)
                w.writerows(rows_)
    print(f"written {args.out}")


if __name__ == "__main__":
    main()
