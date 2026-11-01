#!/usr/bin/env python3
"""Direct de novo vs random test (Fisher, BH) and the numbers quoted in the manuscript texts."""
import csv
import math
import os
import sys

run, motif_dir, out_dir = sys.argv[1:4]
S = {"dn": "aubel_dn", "r": "aubel_r", "d": "disprot", "u": "uniprot_IDPs_removed_low_disorder"}
NSEQ = 3750
Q = "q_value_global_markov"
FE = "fold_enrichment_global_markov"


def lf(k):
    return math.lgamma(k + 1)


def fisher(a, b, c, d):
    n, r1, c1 = a + b + c + d, a + b, a + c

    def lp(x):
        return (lf(r1) - lf(x) - lf(r1 - x) + lf(n - r1) - lf(c1 - x) - lf(n - r1 - c1 + x) - lf(n) + lf(c1) + lf(n - c1))

    o = lp(a)
    return min(1.0, sum(math.exp(lp(x)) for x in range(max(0, c1 - (n - r1)), min(r1, c1) + 1) if lp(x) <= o + 1e-7))


def bh(p):
    m = len(p)
    order = sorted(range(m), key=lambda i: p[i])
    q, prev = [0.0] * m, 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, p[i] * m / rank)
        q[i] = prev
    return q


def table(sub, kind):
    return {k: {r["motif_regex" if kind == "motif" else "group"]: r for r in csv.DictReader(
        open(os.path.join(run, sub, f"{v}_{'motif_probabilities' if kind == 'motif' else 'group_enrichment'}.csv")))}
        for k, v in S.items()}


M = table("consensus_clan", "motif")
G = table("consensus_clan", "group")
ids = list(M["dn"])
seq = lambda t, k, x: int(t[k][x]["observed_sequences_with_hit"])
rows = []
for kind, t, keys in (("regex", M, ids), ("clan", G, list(G["dn"]))):
    p = [fisher(seq(t, "dn", x), NSEQ - seq(t, "dn", x), seq(t, "r", x), NSEQ - seq(t, "r", x)) for x in keys]
    for x, pv, qv in zip(keys, p, bh(p)):
        rows.append({"level": kind, "name": x, "seqs_de_novo": seq(t, "dn", x), "seqs_random": seq(t, "r", x),
                     "p_fisher": pv, "q_fisher": qv})
with open(os.path.join(out_dir, "Direct_test_de_novo_vs_random.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
fq = {r["name"]: r["q_fisher"] for r in rows if r["level"] == "regex"}
en = {k: {x for x in ids if float(M[k][x][Q]) <= 0.05} for k in S}
iid = {x for x in ids if float(M["dn"][x]["q_value_global_iid"]) <= 0.05}
direct = {x for x in en["dn"] if fq[x] <= 0.05 and seq(M, "dn", x) > seq(M, "r", x)}
two = [x for x in ids if int(M["dn"][x]["motif_length"]) == 2]
PANEL = ["FERM_M", "E-set", "WW", "Ubiquitin", "Other(eIF4e)", "SH3", "PDZ-like", "PKinase", "PH"]
out = [f"enriched regexes (Markov): { {k: len(v) for k, v in en.items()} } of {len(ids)}",
       f"de novo enriched also IID: {len(en['dn'] & iid)}; direct test more de novo sequences: {len(direct)}",
       f"regex enriched in random: {sorted(en['r'])}",
       f"two-residue: {two}, fold {min(float(M[k][x][FE]) for k in S for x in two):.3f}-{max(float(M[k][x][FE]) for k in S for x in two):.3f}",
       f"UniProt fold range, panel clans: {min(float(G['u'][c][FE]) for c in PANEL):.3f}-{max(float(G['u'][c][FE]) for c in PANEL):.3f}",
       "PPP sites/sequences: " + str({k: (M[k]['PPP']['observed_total_hits'], seq(M, k, 'PPP')) for k in S})]
for c in PANEL:
    out.append(c + ": " + " ".join(f"{k} {float(G[k][c][FE]):.3f} q{float(G[k][c][Q]):.2g} seqs {seq(G, k, c)}" for k in S))
text = "\n".join(out) + "\n"
open(os.path.join(out_dir, "Manuscript_numbers.txt"), "w").write(text)
print(text)
