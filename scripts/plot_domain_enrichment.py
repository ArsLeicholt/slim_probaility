#!/usr/bin/env python3
import argparse
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm, to_rgba
from matplotlib.patches import Patch

FILL_ALPHA = 0.6
PANEL_DATASETS = [
    ("aubel_dn", "de novo", "#FC8908", "#FB5B08"),
    ("aubel_r", "random", "#9EC5EE", "#2650CC"),
    ("disprot", "DisProt", "#5ED6A8", "#12A06E"),
]
ALL_DATASETS = [("aubel_dn", "de novo"), ("aubel_r", "random"), ("disprot", "DisProt"),
                ("uniprot_IDPs_removed_low_disorder", "UniProt")]
MODEL_TITLES = {"global_markov": "First-order Markov", "global_iid": "Composition (IID)"}
FONT = "Arial"
FONT_SIZE = 7
TITLE_SIZE = 8
EDGE_WIDTH = 0.6
BAR_HEIGHT = 0.27


def style():
    plt.rcParams.update({
        "font.family": FONT, "font.size": FONT_SIZE, "axes.linewidth": 0.8,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 2.5,
        "ytick.major.size": 2.5, "pdf.fonttype": 42, "svg.fonttype": "none",
    })


def read_groups(results_dir, dataset):
    with open(os.path.join(results_dir, f"{dataset}_group_enrichment.csv"), newline="", encoding="utf-8") as fh:
        return {row["group"]: row for row in csv.DictReader(fh)}


def read_baits(path):
    counts = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            counts[row["domain_type"]] = counts.get(row["domain_type"], 0) + 1
    return counts


def stars(q):
    if q <= 1e-4:
        return "****"
    if q <= 1e-3:
        return "***"
    if q <= 1e-2:
        return "**"
    if q <= 0.05:
        return "*"
    return ""


def save(fig, outdir, prefix):
    os.makedirs(outdir, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(os.path.join(outdir, f"{prefix}.{ext}"), dpi=600 if ext == "png" else None, facecolor="white")
    plt.close(fig)


def main_panel(results, types, model, outdir, prefix):
    style()
    n = len(types)
    fig_w, top_in, bottom_in, row_in = 2.9, 0.42, 0.40, 0.36
    fig_h = top_in + bottom_in + n * row_in
    fig = plt.figure(figsize=(fig_w, fig_h))
    left_in, right_in = 0.62, 0.12
    ax = fig.add_axes([left_in / fig_w, bottom_in / fig_h, 1 - (left_in + right_in) / fig_w, (n * row_in) / fig_h])
    offsets = {ds: (i - 1) * BAR_HEIGHT for i, (ds, *_) in enumerate(PANEL_DATASETS)}
    folds = [float(results[ds][t][f"fold_enrichment_{model}"]) for t in types for ds, *_ in PANEL_DATASETS]
    x_max = max(2.0, math.ceil((max(folds) + 0.35) * 2) / 2)
    ax.set_xlim(0, x_max)
    ax.set_ylim(n - 0.45, -0.55)
    rows = []
    for y, t in enumerate(types):
        for ds, label, face, edge in PANEL_DATASETS:
            r = results[ds][t]
            fold = float(r[f"fold_enrichment_{model}"])
            q = float(r[f"q_value_{model}"])
            yy = y + offsets[ds]
            ax.barh(yy, fold, height=BAR_HEIGHT, color=to_rgba(face, FILL_ALPHA), edgecolor=edge,
                    linewidth=EDGE_WIDTH, zorder=2)
            s = stars(q)
            if s:
                ax.text(fold + 0.03, yy + 0.1, s, ha="left", va="center", fontsize=5.5, zorder=4)
            rows.append([t, label, int(r["n_motifs"]), int(r["observed_union_hits"]),
                         float(r[f"E_union_hits_{model}"]), fold, float(r[f"p_value_{model}"]), q, s or "ns"])
    ax.axvline(1.0, color="#4D4D4D", linestyle=(0, (2.5, 2)), linewidth=0.7, zorder=3)
    ax.set_yticks(range(n))
    ax.set_yticklabels(types)
    ticks = [t / 2 for t in range(int(x_max * 2) + 1)]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.set_xlabel("Fold enrichment (observed/expected)", fontsize=FONT_SIZE, labelpad=2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="both", direction="out", length=2.5, pad=2)
    centre = (left_in + (fig_w - left_in - right_in) / 2) / fig_w
    fig.text(centre, 1 - 0.05 / fig_h, "Motif Enrichment", ha="center", va="top", fontsize=TITLE_SIZE,
             fontweight="bold")
    handles = [Patch(facecolor=to_rgba(face, FILL_ALPHA), edgecolor=edge, linewidth=EDGE_WIDTH, label=label)
               for _ds, label, face, edge in PANEL_DATASETS]
    leg = fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
                     bbox_to_anchor=(centre, 1 - 0.20 / fig_h), fontsize=FONT_SIZE, handlelength=1.1,
                     handleheight=0.8, handletextpad=0.4, columnspacing=1.0, borderaxespad=0.0)
    leg.get_texts()[0].set_fontstyle("italic")
    save(fig, outdir, prefix)
    with open(os.path.join(outdir, f"{prefix}_source_data.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["domain_type", "dataset", "n_regular_expressions", "observed_sites", f"expected_sites_{model}",
                    f"fold_enrichment_{model}", f"p_value_{model}", f"q_value_{model}", "significance"])
        w.writerows(rows)


def heatmap(results, bait_counts, outdir, prefix, models, min_baits):
    style()
    types = sorted(results["aubel_dn"], key=lambda t: (-bait_counts.get(t, 0), t.lower()))
    types = [t for t in types if bait_counts.get(t, 0) >= min_baits]
    n = len(types)
    nd = len(ALL_DATASETS)
    labels = [f"{t}  ({bait_counts.get(t, 0)}/{results['aubel_dn'][t]['n_motifs']})" for t in types]
    probe = plt.figure()
    renderer = probe.canvas.get_renderer()
    label_w = max(probe.text(0, 0, lab, fontsize=5.5).get_window_extent(renderer).width for lab in labels) / probe.dpi
    plt.close(probe)
    cell_w, cell_h = 0.36, 0.13
    left_in, right_in, top_in, bottom_in, gap_in = label_w + 0.12, 0.75, 0.62, 0.15, 0.25
    fig_w = left_in + len(models) * nd * cell_w + (len(models) - 1) * gap_in + right_in
    fig_h = top_in + n * cell_h + bottom_in
    fig = plt.figure(figsize=(fig_w, fig_h))
    norm = TwoSlopeNorm(vmin=-2.0, vcenter=0.0, vmax=2.0)
    cmap = plt.get_cmap("RdBu_r")
    rows = []
    im = None
    for k, model in enumerate(models):
        x0 = left_in + k * (nd * cell_w + gap_in)
        ax = fig.add_axes([x0 / fig_w, bottom_in / fig_h, nd * cell_w / fig_w, n * cell_h / fig_h])
        data = np.zeros((n, nd))
        empty = np.zeros((n, nd), dtype=bool)
        for i, t in enumerate(types):
            for j, (ds, label) in enumerate(ALL_DATASETS):
                r = results[ds][t]
                fold = float(r[f"fold_enrichment_{model}"])
                q = float(r[f"q_value_{model}"])
                obs = int(r["observed_union_hits"])
                exp_ = float(r[f"E_union_hits_{model}"])
                empty[i, j] = obs == 0 and exp_ < 3
                data[i, j] = math.log2(fold) if fold > 0 else -2.0
                s = stars(q)
                if s:
                    ax.text(j, i, s, ha="center", va="center", fontsize=4.2,
                            color="white" if abs(data[i, j]) > 1.3 else "black")
                rows.append([t, bait_counts.get(t, 0), int(r["n_motifs"]), model, label,
                             int(r["observed_union_hits"]), float(r[f"E_union_hits_{model}"]), fold,
                             float(r[f"p_value_{model}"]), q, s or "ns"])
        im = ax.imshow(np.ma.masked_array(np.clip(data, -2, 2), mask=empty), cmap=cmap, norm=norm, aspect="auto",
                       interpolation="nearest")
        ax.set_facecolor("#D9D9D9")
        ax.set_xticks(range(nd))
        ax.set_xticklabels([lab for _, lab in ALL_DATASETS], rotation=45, ha="left", rotation_mode="anchor")
        ax.xaxis.tick_top()
        ax.set_yticks(range(n))
        if k == 0:
            ax.set_yticklabels(labels, fontsize=5.5)
        else:
            ax.set_yticklabels([])
        ax.tick_params(length=0, pad=1.5)
        for lab in ax.get_xticklabels():
            if lab.get_text() == "de novo":
                lab.set_fontstyle("italic")
        ax.set_xticks(np.arange(-0.5, nd, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, n, 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.4)
        ax.tick_params(which="minor", length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title(MODEL_TITLES[model], fontsize=TITLE_SIZE - 1, pad=26)
    cax = fig.add_axes([(fig_w - right_in + 0.18) / fig_w, (bottom_in + n * cell_h * 0.62) / fig_h,
                        0.08 / fig_w, n * cell_h * 0.3 / fig_h])
    cb = fig.colorbar(im, cax=cax, ticks=[-2, -1, 0, 1, 2])
    cb.ax.set_yticklabels(["≤0.25", "0.5", "1", "2", "≥4"], fontsize=5.5)
    cb.set_label("Fold enrichment", fontsize=6)
    cb.outline.set_linewidth(0.4)
    save(fig, outdir, prefix)
    with open(os.path.join(outdir, f"{prefix}_source_data.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["domain_type", "n_baits", "n_regular_expressions", "null_model", "dataset", "observed_sites",
                    "expected_sites", "fold_enrichment", "p_value", "q_value", "significance"])
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results_dir", required=True)
    ap.add_argument("--baits", required=True, help="bait_motif_table.tsv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--panel_types", nargs="+", default=["WW", "PDZ", "SH3", "ATG8", "Pkinase"])
    ap.add_argument("--model", default="global_markov", choices=list(MODEL_TITLES))
    ap.add_argument("--heatmap_models", nargs="+", default=["global_markov", "global_iid"])
    ap.add_argument("--min_baits", type=int, default=1)
    ap.add_argument("--panel_prefix", default="Fig4d_domain_motif_enrichment")
    ap.add_argument("--si_prefix", default="FigS_domain_motif_enrichment_all")
    args = ap.parse_args()
    results = {ds: read_groups(args.results_dir, ds) for ds, _ in ALL_DATASETS}
    bait_counts = read_baits(args.baits)
    missing = [t for t in args.panel_types if t not in results["aubel_dn"]]
    if missing:
        raise SystemExit(f"unknown domain types: {missing}")
    main_panel(results, args.panel_types, args.model, args.outdir, args.panel_prefix)
    heatmap(results, bait_counts, args.outdir, args.si_prefix, args.heatmap_models, args.min_baits)
    print(f"written {args.panel_prefix} and {args.si_prefix} to {args.outdir}")


if __name__ == "__main__":
    main()
