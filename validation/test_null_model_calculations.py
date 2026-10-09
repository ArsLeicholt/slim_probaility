#!/usr/bin/env python3
import argparse
import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "scripts")]
import motif_enrichment as me


def random_chain(rng, concentration=0.7):
    pi = rng.dirichlet(np.full(me.NA, concentration))
    T = rng.dirichlet(np.full(me.NA, concentration), size=me.NA)
    return pi, T


def make(pattern):
    return me.Motif(pattern, pattern, me.parse_pattern(pattern))


def enumerate_sequences(n):
    grid = np.array(list(itertools.product(range(me.NA), repeat=n)), dtype=np.int64)
    return grid


def sequence_probabilities(grid, pi, T):
    p = pi[grid[:, 0]].copy()
    for i in range(1, grid.shape[1]):
        p *= T[grid[:, i - 1], grid[:, i]]
    return p


def match_matrix(motif, grid):
    n = grid.shape[1]
    L = motif.length
    out = np.zeros((grid.shape[0], max(n - L + 1, 0)), dtype=bool)
    for t in range(n - L + 1):
        ok = np.ones(grid.shape[0], dtype=bool)
        for i in range(L):
            ok &= motif.masks[i][grid[:, t + i]] > 0
        out[:, t] = ok
    return out


def exact_checks(rng, members, max_n):
    pi, T = random_chain(rng)
    T_iid = np.tile(pi, (me.NA, 1))
    worst = 0.0
    for chain_T in (T, T_iid):
        mu, cum = me.marginals(pi, chain_T, max_n)
        success, _ = me.first_success(members, chain_T)
        for n in range(1, max_n + 1):
            grid = enumerate_sequences(n)
            prob = sequence_probabilities(grid, pi, chain_T)
            union = np.zeros((grid.shape[0], n), dtype=bool)
            for m in members:
                mm = match_matrix(m, grid)
                union[:, :mm.shape[1]] |= mm
                exact_e = float((prob * mm.sum(axis=1)).sum())
                calc_e = float(me.window_mass(cum, np.array([n]), np.array([1]), m.length) @ me.backward_match(m.masks, chain_T))
                worst = max(worst, abs(exact_e - calc_e) / max(exact_e, 1e-300) if exact_e > 0 else abs(calc_e))
                trans, absorb = me.search_automaton(m)
                p = me.presence_probabilities(trans, absorb, pi, chain_T, n)
                exact_p = float((prob * (mm.sum(axis=1) > 0)).sum())
                worst = max(worst, abs(exact_p - p[n]) / max(exact_p, 1e-300) if exact_p > 0 else abs(p[n]))
            exact_u = float((prob * union.sum(axis=1)).sum())
            calc_u = me.union_expected(success, mu, cum, np.array([n]), np.array([1]))
            worst = max(worst, abs(exact_u - calc_u) / max(exact_u, 1e-300) if exact_u > 0 else abs(calc_u))
    return worst


def simulate(rng, pi, T, lengths):
    seqs = []
    for n in lengths:
        x = np.empty(n, dtype=np.int64)
        x[0] = rng.choice(me.NA, p=pi)
        u = rng.random(n)
        cdf = np.cumsum(T, axis=1)
        for i in range(1, n):
            x[i] = min(np.searchsorted(cdf[x[i - 1]], u[i]), me.NA - 1)
        seqs.append(x)
    return seqs


def monte_carlo_check(rng, members, n_rep, lengths):
    pi, T = random_chain(rng, concentration=2.0)
    values, counts = np.unique(lengths, return_counts=True)
    mu, cum = me.marginals(pi, T, int(values.max()))
    success, _ = me.first_success(members, T)
    expected = me.union_expected(success, mu, cum, values, counts)
    totals = []
    for _ in range(n_rep):
        seqs = simulate(rng, pi, T, lengths)
        codes = np.concatenate([np.append(s, me.INVALID) for s in seqs]).astype(np.uint8)
        run_index = np.repeat(np.arange(len(seqs), dtype=np.int32), [len(s) + 1 for s in seqs])
        starts = np.unique(np.concatenate([me.match_starts(m, codes, run_index) for m in members]))
        totals.append(starts.size)
    totals = np.array(totals, dtype=float)
    se = totals.std(ddof=1) / np.sqrt(n_rep)
    return expected, totals.mean(), se


def positional_check(rng, motif, lengths):
    k1_bin = rng.integers(50, 500, size=(me.NBINS, me.NA))
    k2_bin = rng.integers(5, 60, size=(me.NBINS, me.NA, me.NA))
    pi_bin = np.empty((me.NBINS, me.NA))
    T_bin = np.empty((me.NBINS, me.NA, me.NA))
    for j in range(me.NBINS):
        pi_bin[j], T_bin[j] = me.markov_parameters(k1_bin[j], k2_bin[j])
    values, counts = np.unique(lengths, return_counts=True)
    patterns = me.bin_pattern_weights(values, counts, motif.length)
    e_iid, e_markov = me.positional_expectations(motif, patterns, pi_bin, T_bin)
    d_iid = 0.0
    d_markov = 0.0
    for n, c in zip(values.tolist(), counts.tolist()):
        for start in range(n - motif.length + 1):
            bins = [min(int((start + i) / n * me.NBINS), me.NBINS - 1) for i in range(motif.length)]
            p = 1.0
            for i, b in enumerate(bins):
                p *= float(pi_bin[b] @ motif.masks[i])
            d_iid += c * p
            dp = pi_bin[bins[0]] * motif.masks[0]
            for i in range(1, motif.length):
                dp = (dp @ T_bin[bins[i]]) * motif.masks[i]
            d_markov += c * float(dp.sum())
    return max(abs(e_iid - d_iid) / d_iid, abs(e_markov - d_markov) / d_markov)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261009)
    ap.add_argument("--replicates", type=int, default=300)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    failures = 0

    groups = [
        [make("AC"), make("A.D"), make("[AC]C.E")],
        [make("A.A"), make("AA"), make("[ACD].A.")],
        [make("W..[ILV]"), make("[FW]..[LV]")],
        [make("P..P"), make("PP.Y"), make("[LP]P.Y")],
    ]
    for members in groups:
        worst = exact_checks(rng, members, max_n=5)
        ok = worst < 1e-10
        failures += not ok
        print(f"exact enumeration, group {[m.regex for m in members]}: largest relative error {worst:.2e} {'ok' if ok else 'FAIL'}")

    lengths = rng.integers(20, 60, size=400)
    for members in ([make("A..C"), make("[AC]D"), make("C.....A")],
                    [make("S..........S"), make("P....R"), make("R.LP"), make("PP.Y")]):
        expected, mean, se = monte_carlo_check(rng, members, args.replicates, lengths)
        z = (mean - expected) / se
        ok = abs(z) < 4
        failures += not ok
        print(f"simulation, group {[m.regex for m in members]}: expected {expected:.3f}, simulated mean {mean:.3f} (SE {se:.3f}, z {z:+.2f}) {'ok' if ok else 'FAIL'}")

    for pattern in ("[FW]..[LV]", "PP.Y", "F...W..L", "LDL"):
        err = positional_check(rng, make(pattern), rng.integers(4, 40, size=60))
        ok = err < 1e-10
        failures += not ok
        print(f"position-specific models, {pattern}: largest relative error {err:.2e} {'ok' if ok else 'FAIL'}")

    for k, lam in ((1, 0.5), (5, 2.0), (30, 10.0), (200, 150.0), (1000, 1200.0), (60, 5.0)):
        a = me.regularized_lower_gamma(float(k), lam)
        if me.poisson_dist is not None:
            b = float(me.poisson_dist.sf(k - 1, lam))
            ok = abs(a - b) <= 1e-9 * max(b, 1e-300) or abs(a - b) < 1e-15
            failures += not ok
            print(f"Poisson upper tail fallback k={k} lambda={lam}: {a:.6e} vs scipy {b:.6e} {'ok' if ok else 'FAIL'}")
    print("all checks passed" if failures == 0 else f"{failures} checks FAILED")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
