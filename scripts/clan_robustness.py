#!/usr/bin/env python3
"""Checks of the clan union counts: independent recount, Markov-null simulation, sequence bootstrap."""
import argparse
import csv
import multiprocessing as mp
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.environ["ENGINE_DIR"])
import motif_enrichment as me

G = {}


def recount(raw_regexes, fasta):
    pattern = re.compile("(?=(?:" + "|".join(raw_regexes) + "))")
    hits = 0
    seqs = 0
    for s in me.read_fasta(fasta):
        n = sum(sum(1 for _ in pattern.finditer(run)) for run in re.split("[^" + me.ALPHABET + "]+", s))
        hits += n
        seqs += n > 0
    return hits, seqs


def simulate(seed):
    rng = np.random.default_rng(seed)
    lengths, offsets, cum_pi, cum_T = G["lengths"], G["offsets"], G["cum_pi"], G["cum_T"]
    codes = np.full(G["size"], me.INVALID, dtype=np.uint8)
    state = np.minimum(np.searchsorted(cum_pi, rng.random(lengths.size)), me.NA - 1)
    codes[offsets] = state
    for t in range(1, int(lengths[0])):
        k = int(np.searchsorted(-lengths, -t, side="left"))
        u = rng.random(k)
        state = np.minimum((u[:, None] > cum_T[state[:k]]).sum(axis=1), me.NA - 1)
        codes[offsets[:k] + t] = state
    return [np.unique(np.concatenate([me.match_starts(m, codes, G["run_index"]) for m in members])).size
            for members in G["clans"]]


def boot(seed):
    rng = np.random.default_rng(seed)
    n = G["seq_len"].size
    w = np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
    return (G["hits"] @ w) / (w @ G["seq_len"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta_directory", required=True)
    ap.add_argument("--motifs", required=True)
    ap.add_argument("--groups", required=True)
    ap.add_argument("--bait_table", required=True)
    ap.add_argument("--results_dir", required=True)
    ap.add_argument("--cache_directory", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--clans", nargs="+", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--sims", type=int, default=10000)
    ap.add_argument("--boots", type=int, default=10000)
    ap.add_argument("--cores", type=int, default=1)
    args = ap.parse_args()
    motifs = {m.motif_id: m for m in me.read_motifs(args.motifs)}
    groups = me.read_groups(args.groups, set(motifs))
    with open(args.bait_table, newline="", encoding="utf-8") as fh:
        baits = list(csv.DictReader(fh, delimiter="\t"))
    rows = []
    root = np.random.SeedSequence(args.seed)
    datasets = [("aubel_dn", True), ("aubel_r", True), ("disprot", True),
                ("uniprot_IDPs_removed_low_disorder", False)]
    seqs = root.spawn(len(datasets))
    for (ds, do_sim), ss in zip(datasets, seqs):
        fasta = os.path.join(args.fasta_directory, ds + ".fasta")
        bg, _ = me.load_background(fasta, args.cache_directory)
        pi, T = me.markov_parameters(bg["k1"], bg["k2"])
        with open(os.path.join(args.results_dir, ds + "_group_enrichment.csv"), newline="", encoding="utf-8") as fh:
            res = {r["group"]: r for r in csv.DictReader(fh)}
        valid = bg["codes"] != me.INVALID
        nseq = int(bg["num_sequences"])
        seq_len = np.bincount(bg["seq_index"][valid], minlength=nseq).astype(float)
        hits = np.zeros((len(args.clans), nseq))
        for i, clan in enumerate(args.clans):
            starts = np.unique(np.concatenate([me.match_starts(motifs[m], bg["codes"], bg["run_index"])
                                               for m in groups[clan]]))
            hits[i] = np.bincount(bg["seq_index"][starts], minlength=nseq)
        E = np.array([float(res[c]["E_union_hits_global_markov"]) for c in args.clans])
        G.clear()
        G.update({"hits": hits, "seq_len": seq_len})
        sim_keys = ss.spawn(args.sims + args.boots)
        n_boot = args.boots if do_sim else min(args.boots, 2000)
        with mp.get_context("fork").Pool(args.cores) as pool:
            b = np.array(pool.map(boot, sim_keys[args.sims:args.sims + n_boot], chunksize=20))
        fe_boot = b * seq_len.sum() / E
        ci = np.percentile(fe_boot, [2.5, 97.5], axis=0)
        sim = None
        if do_sim:
            lengths = np.sort(bg["run_len_values"].repeat(bg["run_len_counts"]))[::-1]
            offsets = np.concatenate(([0], np.cumsum(lengths + 1)[:-1]))
            run_index = np.repeat(np.arange(lengths.size, dtype=np.int32), lengths + 1)
            G.clear()
            G.update({"lengths": lengths, "offsets": offsets, "size": int((lengths + 1).sum()),
                      "run_index": run_index, "cum_pi": np.cumsum(pi), "cum_T": np.cumsum(T, axis=1),
                      "clans": [[motifs[m] for m in groups[c]] for c in args.clans]})
            with mp.get_context("fork").Pool(args.cores) as pool:
                sim = np.array(pool.map(simulate, sim_keys[:args.sims], chunksize=5), dtype=float)
        for i, clan in enumerate(args.clans):
            obs = int(res[clan]["observed_union_hits"])
            raw = sorted({b_["subclass_consensus"] for b_ in baits if b_["bait_clan"] == clan})
            re_hits, re_seqs = recount(raw, fasta) if do_sim else (-1, -1)
            per_seq = np.sort(hits[i])[::-1]
            top = max(1, int(np.ceil(0.01 * nseq)))
            row = {"clan": clan, "dataset": ds, "observed": obs, "observed_from_starts": int(hits[i].sum()),
                   "observed_re": re_hits, "seqs_with_hit": int((hits[i] > 0).sum()), "seqs_with_hit_re": re_seqs,
                   "num_sequences": nseq, "E_markov": E[i], "fold": obs / E[i],
                   "p_poisson": float(res[clan]["p_value_global_markov"]),
                   "q_poisson": float(res[clan]["q_value_global_markov"]),
                   "boot_fold_lo": ci[0, i], "boot_fold_hi": ci[1, i],
                   "frac_hits_top1pct_seqs": per_seq[:top].sum() / max(per_seq.sum(), 1)}
            if sim is not None:
                s = sim[:, i]
                row.update({"sim_mean": s.mean(), "sim_var": s.var(ddof=1), "sim_dispersion": s.var(ddof=1) / s.mean(),
                            "sim_mean_over_E": s.mean() / E[i], "sim_z": (obs - s.mean()) / s.std(ddof=1),
                            "p_sim_upper": (1 + (s >= obs).sum()) / (1 + s.size)})
            rows.append(row)
        print("done", ds, flush=True)
    header = list(rows[0].keys())
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=header, restval="NA")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
