#!/usr/bin/env python3
"""Figure 4d by bait clan (bars) and Supplementary Figure (all 34 clans, heatmap)."""
import argparse
import csv
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm, to_rgba
from matplotlib.patches import Patch, Rectangle

DATASETS = [
    ("aubel_dn", "de novo", "#FC8908", "#FB5B08"),
    ("aubel_r", "random", "#9EC5EE", "#2650CC"),
    ("disprot", "DisProt", "#5ED6A8", "#12A06E"),
    ("uniprot_IDPs_removed_low_disorder", "UniProt", "#A98DE8", "#5E35B1"),
]
CLANS = [("FERM_M", "FERM_M", "#F1B176"), ("E-set", "E-set", "#D55F29"), ("WW", "WW", "#A14D4C"),
         ("Ubiquitin", "Ubiquitin", "#AB2E20"), ("Other(eIF4e)", "eIF4e", "#C7686B"), ("SH3", "SH3", "#714470"),
         ("PDZ-like", "PDZ-like", "#D49ED1"), ("PKinase", "PKinase", "#D7679E"), ("PH", "PH", "#C12371")]
MODEL = "global_markov"
BAR_H = 0.2
PANEL_W = 2.44
ROW_IN = 0.18
TOP_IN, BOTTOM_IN, LEFT_IN, RIGHT_IN = 0.20, 0.26, 0.56, 0.06
TICK_PT, LABEL_PT, TITLE_PT, STAR_PT = 5.4, 5.2, 6.3, 4.5
AXIS_LW, EDGE_LW = 0.7, 0.5
FILL_ALPHA = 0.6
BOX_LEFT_IN, BOX_RIGHT_IN, BOX_H = 0.52, 0.04, 0.92


def style():
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none",
                         "axes.linewidth": AXIS_LW, "xtick.major.width": AXIS_LW, "ytick.major.width": AXIS_LW,
                         "xtick.minor.width": AXIS_LW, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                         "xtick.minor.size": 1.5})


def read_groups(results_dir, dataset):
    with open(os.path.join(results_dir, f"{dataset}_group_enrichment.csv"), newline="", encoding="utf-8") as fh:
        return {row["group"]: row for row in csv.DictReader(fh)}


def stars(q):
    for limit, s in ((1e-4, "****"), (1e-3, "***"), (1e-2, "**"), (0.05, "*")):
        if q <= limit:
            return s
    return ""


def save(fig, outdir, prefix):
    for ext in ("pdf", "svg", "png", "tiff"):
        fig.savefig(os.path.join(outdir, f"{prefix}.{ext}"), dpi=None if ext in ("pdf", "svg") else 300,
                    facecolor="white")
    plt.close(fig)


def panel(results, outdir, prefix):
    style()
    n = len(CLANS)
    height = TOP_IN + BOTTOM_IN + n * ROW_IN
    fig = plt.figure(figsize=(PANEL_W, height))
    ax = fig.add_axes([LEFT_IN / PANEL_W, BOTTOM_IN / height, 1 - (LEFT_IN + RIGHT_IN) / PANEL_W,
                       1 - (TOP_IN + BOTTOM_IN) / height])
    nd = len(DATASETS)
    offsets = {ds: (i - (nd - 1) / 2) * BAR_H for i, (ds, *_) in enumerate(DATASETS)}
    folds = [float(results[ds][key][f"fold_enrichment_{MODEL}"]) for key, *_ in CLANS for ds, *_ in DATASETS]
    x_max = max(2.0, math.ceil(max(folds) + 0.4))
    ax.set_xlim(0, x_max)
    ax.set_ylim(n - 0.5 + 0.02, -0.5 - 0.02)
    rows = []
    for y, (key, shown, _colour) in enumerate(CLANS):
        for ds, label, face, edge in DATASETS:
            r = results[ds][key]
            fold = float(r[f"fold_enrichment_{MODEL}"])
            q = float(r[f"q_value_{MODEL}"])
            yy = y + offsets[ds]
            ax.barh(yy, fold, height=BAR_H, color=to_rgba(face, FILL_ALPHA), edgecolor=edge,
                    linewidth=EDGE_LW, zorder=2)
            s_ = stars(q)
            if s_:
                ax.text(fold + 0.04, yy + 0.11, s_, ha="left", va="center", fontsize=STAR_PT, zorder=4)
            rows.append([shown, key, label, int(r["n_motifs"]), int(r["observed_union_hits"]),
                         float(r[f"E_union_hits_{MODEL}"]), fold, float(r[f"p_value_{MODEL}"]), q, s_ or "ns"])
    ax.axvline(1.0, color="#4D4D4D", linestyle=(0, (2.5, 2)), linewidth=0.5, zorder=3)
    ax.set_yticks(range(n))
    ax.set_yticklabels([])
    ax.set_xticks(range(0, int(x_max) + 1))
    ax.set_xticklabels([str(t) for t in range(0, int(x_max) + 1)], fontsize=TICK_PT)
    ax.set_xticks([t + 0.5 for t in range(0, int(x_max))], minor=True)
    ax.tick_params(axis="y", which="major", length=0)
    ax.tick_params(axis="x", which="major", direction="out", pad=2)
    ax.tick_params(axis="x", which="minor", direction="out")
    ax.set_xlabel("Fold enrichment (observed/expected)", fontsize=LABEL_PT, labelpad=4)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    plot_w = PANEL_W - LEFT_IN - RIGHT_IN
    trans = ax.get_yaxis_transform()
    for y, (_key, shown, colour) in enumerate(CLANS):
        x0, x1 = -BOX_LEFT_IN / plot_w, -BOX_RIGHT_IN / plot_w
        ax.add_patch(Rectangle((x0, y - BOX_H / 2), x1 - x0, BOX_H, transform=trans, facecolor=colour,
                               edgecolor="none", clip_on=False))
        ax.text((x0 + x1) / 2, y, shown, transform=trans, ha="center", va="center_baseline", color="white",
                fontsize=TICK_PT, fontweight="bold", clip_on=False)
    centre = (LEFT_IN + (PANEL_W - LEFT_IN - RIGHT_IN) / 2) / PANEL_W
    fig.text(centre, 1 - 0.01 / height, "Motif Enrichment", ha="center", va="top", fontsize=TITLE_PT,
             fontweight="bold")
    handles = [Patch(facecolor=to_rgba(face, FILL_ALPHA), edgecolor=edge, linewidth=EDGE_LW, label=label)
               for _ds, label, face, edge in DATASETS]
    leg = ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=TICK_PT, handlelength=1.1,
                    handleheight=0.75, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.2, borderpad=0.1)
    leg.get_texts()[0].set_fontstyle("italic")
    save(fig, outdir, prefix)
    with open(os.path.join(outdir, f"{prefix}_source_data.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["clan", "clan_in_table", "dataset", "n_regular_expressions", "observed_sites",
                    f"expected_sites_{MODEL}", f"fold_enrichment_{MODEL}", f"p_value_{MODEL}", f"q_value_{MODEL}",
                    "significance"])
        w.writerows(rows)


def heatmap(results, baits, outdir, prefix):
    style()
    models = [("global_markov", "First-order Markov"), ("global_iid", "Composition (IID)")]
    clans = sorted(results["aubel_dn"], key=lambda t: (-baits.get(t, 0), t.lower()))
    labels = [f"{t.replace('Other (', '').replace('Other(', '').rstrip(')')}  ({baits.get(t, 0)}/"
              f"{results['aubel_dn'][t]['n_motifs']})" for t in clans]
    n, nd = len(clans), len(DATASETS)
    cell_w, cell_h, gap, left, right, top, bottom = 0.36, 0.13, 0.25, 1.15, 0.75, 0.62, 0.15
    fig_w = left + 2 * nd * cell_w + gap + right
    fig_h = top + n * cell_h + bottom
    fig = plt.figure(figsize=(fig_w, fig_h))
    norm = TwoSlopeNorm(vmin=-2.0, vcenter=0.0, vmax=2.0)
    rows = []
    im = None
    for k, (model, title) in enumerate(models):
        ax = fig.add_axes([(left + k * (nd * cell_w + gap)) / fig_w, bottom / fig_h, nd * cell_w / fig_w,
                           n * cell_h / fig_h])
        data = np.zeros((n, nd))
        empty = np.zeros((n, nd), dtype=bool)
        for i, t in enumerate(clans):
            for j, (ds, label, *_c) in enumerate(DATASETS):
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
                rows.append([t, baits.get(t, 0), int(r["n_motifs"]), model, label, obs, exp_, fold,
                             float(r[f"p_value_{model}"]), q, s or "ns"])
        im = ax.imshow(np.ma.masked_array(np.clip(data, -2, 2), mask=empty), cmap="RdBu_r", norm=norm, aspect="auto",
                       interpolation="nearest")
        ax.set_facecolor("#D9D9D9")
        ax.set_xticks(range(nd))
        ax.set_xticklabels([d[1] for d in DATASETS], rotation=45, ha="left", rotation_mode="anchor", fontsize=6.5)
        ax.xaxis.tick_top()
        ax.set_yticks(range(n))
        ax.set_yticklabels(labels if k == 0 else [], fontsize=5.5)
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
        ax.set_title(title, fontsize=7, pad=26)
    cax = fig.add_axes([(fig_w - right + 0.18) / fig_w, (bottom + n * cell_h * 0.62) / fig_h, 0.08 / fig_w,
                        n * cell_h * 0.3 / fig_h])
    cb = fig.colorbar(im, cax=cax, ticks=[-2, -1, 0, 1, 2])
    cb.ax.set_yticklabels(["≤0.25", "0.5", "1", "2", "≥4"], fontsize=5.5)
    cb.set_label("Fold enrichment", fontsize=6)
    cb.outline.set_linewidth(0.4)
    save(fig, outdir, prefix)
    with open(os.path.join(outdir, f"{prefix}_source_data.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["clan", "n_baits", "n_regular_expressions", "null_model", "dataset", "observed_sites",
                    "expected_sites", "fold_enrichment", "p_value", "q_value", "significance"])
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results_dir", required=True)
    ap.add_argument("--baits", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--no2mer_dir", default=None, help="results without 2-mers: extra panel in outdir/alternative_no2mer")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    results = {ds: read_groups(args.results_dir, ds) for ds, *_ in DATASETS}
    baits = {}
    with open(args.baits, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            baits[row["bait_clan"]] = baits.get(row["bait_clan"], 0) + 1
    panel(results, args.outdir, "Fig4d_clan_motif_enrichment")
    heatmap(results, baits, args.outdir, "FigS_clan_motif_enrichment_all")
    if args.no2mer_dir:
        alt = os.path.join(args.outdir, "alternative_no2mer")
        os.makedirs(alt, exist_ok=True)
        panel({ds: read_groups(args.no2mer_dir, ds) for ds, *_ in DATASETS}, alt, "Fig4d_clan_motif_enrichment_no2mer")


if __name__ == "__main__":
    main()
