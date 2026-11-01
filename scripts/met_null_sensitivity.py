#!/usr/bin/env python3
"""Clan enrichment with residue 1 fixed to Met in the Markov null (de novo and random sets only)."""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import motif_enrichment as me

run, motif_dir, cache, out = sys.argv[2:6]
motifs = {m.motif_id: m for m in me.read_motifs(os.path.join(motif_dir, "motifs_consensus.txt"))}
groups = me.read_groups(os.path.join(motif_dir, "groups_clan.tsv"), set(motifs))
rows = []
for ds, label in (("aubel_dn", "de novo"), ("aubel_r", "random")):
    res = {r["group"]: r for r in csv.DictReader(open(os.path.join(run, ds + "_group_enrichment.csv")))}
    with np.load(os.path.join(cache, ds + ".background.npz")) as bg:
        values, counts, k1, k2 = bg["run_len_values"], bg["run_len_counts"], bg["k1"], bg["k2"]
    L = int(values.max())
    pi, T = me.markov_parameters(k1, k2)
    met = np.zeros(me.NA)
    met[me.ALPHABET.index("M")] = 1.0
    mu0, cum0 = me.marginals(pi, T, L)
    mu1, cum1 = me.marginals(met, T, L)
    e0, e1, obs = [], [], []
    names = list(groups)
    for g in names:
        s, _ = me.first_success([motifs[m] for m in groups[g]], T)
        e0.append(me.union_expected(s, mu0, cum0, values, counts))
        e1.append(me.union_expected(s, mu1, cum1, values, counts))
        obs.append(int(res[g]["observed_union_hits"]))
    p = [me.poisson_sf(o, e) for o, e in zip(obs, e1)]
    q = me.bh_qvalues(p)
    for i, g in enumerate(names):
        r = res[g]
        rows.append({"clan": g, "dataset": label, "mean_length": float((values * counts).sum() / counts.sum()), "observed": obs[i],
                     "E_reproduced": e0[i], "E_run": float(r["E_union_hits_global_markov"]), "E_met_start": e1[i],
                     "fold_run": float(r["fold_enrichment_global_markov"]), "fold_met_start": obs[i] / e1[i],
                     "q_run": float(r["q_value_global_markov"]), "q_met_start": q[i]})
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
