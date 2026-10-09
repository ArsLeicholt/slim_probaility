#!/usr/bin/env python3
import argparse
import csv
import hashlib
import logging
import math
import multiprocessing as mp
import os
import sys
import time

import numpy as np

try:
    from scipy.stats import chi2 as chi2_dist
    from scipy.stats import poisson as poisson_dist
except Exception:
    chi2_dist = None
    poisson_dist = None

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
NA = len(ALPHABET)
ALPHA = 1.0
NBINS = 5
INVALID = 255
CACHE_VERSION = 1

LUT = np.full(256, INVALID, dtype=np.uint8)
for _i, _a in enumerate(ALPHABET):
    LUT[ord(_a)] = _i

MODELS = ("global_markov", "global_iid", "position_specific_iid", "position_specific_markov")

G = {}


class Motif:
    def __init__(self, motif_id, regex, positions):
        self.motif_id = motif_id
        self.regex = regex
        self.positions = positions
        self.length = len(positions)
        self.masks = np.array([[a in s for a in ALPHABET] for s in positions], dtype=float)
        self.luts = np.zeros((self.length, 256), dtype=bool)
        for i, s in enumerate(positions):
            for a in s:
                self.luts[i, ALPHABET.index(a)] = True


def setup_logging():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                        datefmt="%H:%M:%S")


def parse_pattern(pattern):
    positions = []
    i = 0
    while i < len(pattern):
        ch = pattern[i]
        if ch == "[":
            j = pattern.find("]", i + 1)
            if j == -1:
                raise ValueError(f"unclosed '[' in motif {pattern!r}")
            content = pattern[i + 1:j]
            if not content or any(c not in ALPHABET for c in content):
                raise ValueError(f"invalid bracket class in motif {pattern!r}")
            positions.append(frozenset(content))
            i = j + 1
        elif ch == ".":
            positions.append(frozenset(ALPHABET))
            i += 1
        elif ch in ALPHABET:
            positions.append(frozenset(ch))
            i += 1
        else:
            raise ValueError(f"unsupported character {ch!r} in motif {pattern!r}")
    if not positions:
        raise ValueError("empty motif")
    return positions


def read_motifs(path):
    motifs = []
    current = None
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                current = line[1:].strip() or None
                continue
            pattern = line.upper().replace(" ", "").replace("\t", "")
            motif_id = current if current is not None else pattern
            motifs.append(Motif(motif_id, pattern, parse_pattern(pattern)))
            current = None
    ids = [m.motif_id for m in motifs]
    if len(set(ids)) != len(ids):
        raise ValueError("motif identifiers must be unique")
    return motifs


def read_groups(path, motif_ids):
    groups = {}
    with open(path, encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            group = (row.get("group") or "").strip()
            motif_id = (row.get("motif_id") or "").strip()
            if not group or not motif_id:
                continue
            if motif_id not in motif_ids:
                raise ValueError(f"group {group!r} lists unknown motif {motif_id!r}")
            groups.setdefault(group, [])
            if motif_id not in groups[group]:
                groups[group].append(motif_id)
    return groups


def read_fasta(path):
    seqs = []
    header = None
    parts = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    seqs.append("".join(parts))
                header = line[1:].strip()
                parts = []
            else:
                parts.append(line)
    if header is not None:
        seqs.append("".join(parts))
    return [s.strip().upper().replace(" ", "").replace("\t", "") for s in seqs]


def file_md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def position_bins(rank, length):
    return np.minimum(np.floor((rank / length) * NBINS), NBINS - 1).astype(np.uint8)


def build_background(fasta_path):
    seqs = read_fasta(fasta_path)
    seq_lens = np.fromiter((len(s) for s in seqs), dtype=np.int64, count=len(seqs))
    text = "\n".join(seqs) + "\n"
    del seqs
    codes = LUT[np.frombuffer(text.encode("ascii", errors="replace"), dtype=np.uint8)]
    del text
    seq_index = np.repeat(np.arange(seq_lens.size, dtype=np.int32), seq_lens + 1)
    valid = codes != INVALID
    cum_valid = np.cumsum(valid, dtype=np.int64)
    starts = np.concatenate(([0], np.cumsum(seq_lens + 1)[:-1]))
    before = np.where(starts > 0, cum_valid[np.maximum(starts - 1, 0)], 0)
    vpos = np.flatnonzero(valid)
    rank = cum_valid[vpos] - 1 - before[seq_index[vpos]]
    bins = np.full(codes.shape, INVALID, dtype=np.uint8)
    bins[vpos] = position_bins(rank, seq_lens[seq_index[vpos]])
    del cum_valid, rank
    edges = np.diff(np.concatenate(([0], valid.astype(np.int8), [0])))
    run_starts = np.flatnonzero(edges == 1)
    run_lens = np.flatnonzero(edges == -1) - run_starts
    start_flag = np.zeros(codes.size, dtype=np.int32)
    start_flag[run_starts] = 1
    run_index = np.cumsum(start_flag, dtype=np.int32) - 1
    del start_flag, edges
    c = codes[vpos].astype(np.int64)
    b = bins[vpos].astype(np.int64)
    k1 = np.bincount(c, minlength=NA)
    k1_bin = np.bincount(b * NA + c, minlength=NBINS * NA).reshape(NBINS, NA)
    bin_lengths = np.bincount(b, minlength=NBINS)
    del c, b
    pair = np.flatnonzero(valid[:-1] & valid[1:])
    pc = codes[pair].astype(np.int64) * NA + codes[pair + 1]
    k2 = np.bincount(pc, minlength=NA * NA).reshape(NA, NA)
    k2_bin = np.bincount(bins[pair].astype(np.int64) * NA * NA + pc,
                         minlength=NBINS * NA * NA).reshape(NBINS, NA, NA)
    del pair, pc, vpos
    values, counts = np.unique(run_lens, return_counts=True)
    return {
        "codes": codes, "bins": bins, "seq_index": seq_index, "run_index": run_index,
        "k1": k1, "k2": k2, "k1_bin": k1_bin, "k2_bin": k2_bin, "bin_lengths": bin_lengths,
        "run_len_values": values, "run_len_counts": counts,
        "num_sequences": np.int64(seq_lens.size), "num_runs": np.int64(run_lens.size),
        "total_length": np.int64(valid.sum()),
    }


def load_background(fasta_path, cache_dir):
    base = os.path.splitext(os.path.basename(fasta_path))[0]
    md5 = file_md5(fasta_path)
    cache_path = os.path.join(cache_dir, f"{base}.background.npz") if cache_dir else None
    if cache_path and os.path.isfile(cache_path):
        with np.load(cache_path) as data:
            if str(data["fasta_md5"]) == md5 and int(data["cache_version"]) == CACHE_VERSION:
                logging.info("Background for %s loaded from %s", base, cache_path)
                return {k: data[k] for k in data.files}, md5
        logging.info("Cached background for %s is outdated; rebuilding", base)
    t0 = time.time()
    bg = build_background(fasta_path)
    logging.info("Background for %s built in %.1f s", base, time.time() - t0)
    if cache_path:
        os.makedirs(cache_dir, exist_ok=True)
        tmp = cache_path + ".tmp.npz"
        np.savez(tmp, fasta_md5=np.array(md5), cache_version=np.int64(CACHE_VERSION), **bg)
        os.replace(tmp, cache_path)
        logging.info("Background for %s cached in %s", base, cache_path)
    bg["fasta_md5"] = np.array(md5)
    return bg, md5


def markov_parameters(k1, k2):
    k1 = np.asarray(k1, dtype=float)
    k2 = np.asarray(k2, dtype=float)
    pi = (k1 + ALPHA) / (k1.sum() + ALPHA * NA)
    T = (k2 + ALPHA) / (k2.sum(axis=1)[:, None] + ALPHA * NA)
    T = T / T.sum(axis=1)[:, None]
    return pi, T


def marginals(pi, T, max_len):
    mu = np.empty((max_len, NA))
    mu[0] = pi
    for t in range(1, max_len):
        mu[t] = mu[t - 1] @ T
    cum = np.zeros((max_len + 1, NA))
    np.cumsum(mu, axis=0, out=cum[1:])
    return mu, cum


def window_mass(cum, values, counts, L):
    sel = values >= L
    return (counts[sel, None] * cum[values[sel] - L + 1]).sum(axis=0)


def bin_pattern_weights(values, counts, L):
    weights = {}
    powers = NBINS ** np.arange(L, dtype=np.int64)
    for n, c in zip(values.tolist(), counts.tolist()):
        if n < L:
            continue
        b = position_bins(np.arange(n), n).astype(np.int64)
        codes = np.lib.stride_tricks.sliding_window_view(b, L) @ powers
        uniq, cnt = np.unique(codes, return_counts=True)
        for code, k in zip(uniq.tolist(), cnt.tolist()):
            weights[code] = weights.get(code, 0) + k * c
    return [([(code // NBINS ** i) % NBINS for i in range(L)], w) for code, w in sorted(weights.items())]


def backward_match(masks, T):
    h = masks[-1].copy()
    for i in range(masks.shape[0] - 2, -1, -1):
        h = masks[i] * (T @ h)
    return h


def positional_expectations(motif, patterns, pi_bin, T_bin):
    e_iid = 0.0
    e_markov = 0.0
    masks = motif.masks
    for bseq, w in patterns:
        p_iid = 1.0
        for i, b in enumerate(bseq):
            p_iid *= float(pi_bin[b] @ masks[i])
        dp = pi_bin[bseq[0]] * masks[0]
        for i in range(1, len(bseq)):
            dp = (dp @ T_bin[bseq[i]]) * masks[i]
        e_iid += w * p_iid
        e_markov += w * float(dp.sum())
    return e_iid, e_markov


def search_automaton(motif):
    L = motif.length
    allowed = [{ALPHABET.index(a) for a in s} for s in motif.positions]
    index = {frozenset(): 0}
    order = [frozenset()]
    rows = []
    accept = []
    q = 0
    while q < len(order):
        cur = order[q]
        q += 1
        active = set(cur) | {0}
        accept.append(L in active)
        row = []
        for a in range(NA):
            dest = frozenset(s + 1 for s in active if s < L and a in allowed[s])
            if dest not in index:
                index[dest] = len(order)
                order.append(dest)
            row.append(index[dest])
        rows.append(row)
    trans = np.array(rows, dtype=np.int64)
    acc = np.array(accept, dtype=bool)
    absorb = trans.shape[0]
    trans = np.where(acc[:, None] | acc[trans], absorb, trans)
    trans = np.vstack([trans, np.full(NA, absorb, dtype=np.int64)])
    return trans, absorb


def presence_probabilities(trans, absorb, pi, T, max_len):
    S = trans.shape[0]
    target = (trans * NA + np.arange(NA)[None, :]).ravel()
    dp = np.zeros((S, NA))
    np.add.at(dp, (trans[0], np.arange(NA)), pi)
    p = np.zeros(max_len + 1)
    p[1] = min(max(dp[absorb].sum(), 0.0), 1.0)
    for pos in range(2, max_len + 1):
        dp = np.bincount(target, weights=(dp @ T).ravel(), minlength=S * NA).reshape(S, NA)
        p[pos] = min(max(dp[absorb].sum(), 0.0), 1.0)
    return p


def first_success(members, T):
    Lmax = max(m.length for m in members)
    alive_mask = [[0] * NA for _ in range(Lmax)]
    complete = [0] * (Lmax + 1)
    for j, m in enumerate(members):
        complete[m.length] |= 1 << j
        for d in range(m.length):
            for b in range(NA):
                if m.masks[d, b]:
                    alive_mask[d][b] |= 1 << j
    success = np.zeros((Lmax + 1, NA))
    states = {}
    for a in range(NA):
        alive = alive_mask[0][a]
        if alive & complete[1]:
            success[1, a] += 1.0
        elif alive:
            states.setdefault(alive, np.zeros((NA, NA)))[a, a] += 1.0
    max_states = len(states)
    for d in range(1, Lmax):
        nxt_states = {}
        for alive, M in states.items():
            X = M @ T
            for b in range(NA):
                nxt = alive & alive_mask[d][b]
                if not nxt:
                    continue
                if nxt & complete[d + 1]:
                    success[d + 1] += X[:, b]
                else:
                    acc = nxt_states.get(nxt)
                    if acc is None:
                        acc = nxt_states[nxt] = np.zeros((NA, NA))
                    acc[:, b] += X[:, b]
        states = nxt_states
        max_states = max(max_states, len(states))
    return success, max_states


def union_expected(success, mu, cum, values, counts):
    Lmax = success.shape[0] - 1
    U = np.cumsum(success[1:], axis=0)
    total = 0.0
    for n, c in zip(values.tolist(), counts.tolist()):
        e = 0.0
        first = n - Lmax + 1
        if first > 0:
            e += float(cum[first] @ U[Lmax - 1])
        for m in range(1, min(n, Lmax - 1) + 1):
            e += float(mu[n - m] @ U[m - 1])
        total += c * e
    return total


def match_starts(motif, codes, run_index):
    L = motif.length
    n = codes.size - L + 1
    if n <= 0:
        return np.zeros(0, dtype=np.int64)
    sizes = motif.masks.sum(axis=1)
    order = np.argsort(sizes, kind="stable")
    first = int(order[0])
    cand = np.flatnonzero(motif.luts[first][codes[first:first + n]])
    for i in order[1:]:
        if sizes[i] < NA:
            cand = cand[motif.luts[i][codes[cand + i]]]
    last = cand + L - 1
    keep = (codes[cand] != INVALID) & (codes[last] != INVALID) & (run_index[cand] == run_index[last])
    return cand[keep]


def window_starts_per_bin(bg, L):
    codes, bins, run_index = bg["codes"], bg["bins"], bg["run_index"]
    n = codes.size - L + 1
    if n <= 0:
        return np.zeros(NBINS, dtype=np.int64)
    ok = (codes[:n] != INVALID) & (codes[L - 1:L - 1 + n] != INVALID) & (run_index[:n] == run_index[L - 1:L - 1 + n])
    return np.bincount(bins[:n][ok], minlength=NBINS)[:NBINS]


def poisson_sf(k, lam):
    if k <= 0:
        return 1.0
    if lam <= 0.0:
        return 0.0
    if poisson_dist is not None:
        return float(poisson_dist.sf(k - 1, lam))
    return regularized_lower_gamma(float(k), lam)


def regularized_lower_gamma(a, x):
    if x <= 0:
        return 0.0
    log_front = a * math.log(x) - x - math.lgamma(a)
    if x < a + 1.0:
        term = 1.0 / a
        total = term
        ap = a
        for _ in range(100000):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-16:
                break
        return min(1.0, math.exp(log_front + math.log(total)))
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 100000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-16:
            break
    return max(0.0, 1.0 - math.exp(log_front + math.log(h)))


def chi2_sf(x, df):
    if chi2_dist is not None:
        return float(chi2_dist.sf(x, df))
    return 1.0 - regularized_lower_gamma(df / 2.0, x / 2.0)


def chi_square_test(observed, expected):
    stat = 0.0
    for o, e in zip(observed, expected):
        if e > 0:
            stat += (o - e) ** 2 / e
    return stat, chi2_sf(stat, len(observed) - 1)


def bh_qvalues(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [0.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvals[i] * m / rank)
        q[i] = prev
    return q


def motif_worker(idx):
    motif = G["motifs"][idx]
    bg = G["bg"]
    L = motif.length
    out = {"motif_id": motif.motif_id}
    starts = match_starts(motif, bg["codes"], bg["run_index"])
    out["observed_total_hits"] = int(starts.size)
    out["observed_by_bin"] = np.bincount(bg["bins"][starts], minlength=NBINS)[:NBINS].tolist()
    out["observed_runs_with_hit"] = int(np.unique(bg["run_index"][starts]).size)
    out["observed_sequences_with_hit"] = int(np.unique(bg["seq_index"][starts]).size)
    values, counts = bg["run_len_values"], bg["run_len_counts"]
    v = backward_match(motif.masks, G["T"])
    out["E_global_markov"] = float(G["window_mass"][L] @ v)
    p_iid = float(np.prod(motif.masks @ G["pi"]))
    out["E_global_iid"] = p_iid * G["iid_windows"][L]
    out["E_position_specific_iid"], out["E_position_specific_markov"] = positional_expectations(
        motif, G["patterns"][L], G["pi_bin"], G["T_bin"])
    trans, absorb = search_automaton(motif)
    out["search_states"] = int(trans.shape[0])
    max_len = int(values.max())
    for name, T in (("markov", G["T"]), ("iid", G["T_iid"])):
        p = presence_probabilities(trans, absorb, G["pi"], T, max_len)
        pn = p[values]
        out[f"E_runs_with_hit_global_{name}"] = float((counts * pn).sum())
        if name == "markov":
            with np.errstate(divide="ignore"):
                log_none = float((counts * np.log1p(-np.minimum(pn, 1.0))).sum())
            out["P_dataset_ge1_markov"] = -math.expm1(log_none) if math.isfinite(log_none) else 1.0
    return out


def group_worker(item):
    name, member_ids = item
    bg = G["bg"]
    members = [G["motif_by_id"][m] for m in member_ids]
    starts = np.unique(np.concatenate([match_starts(m, bg["codes"], bg["run_index"]) for m in members]))
    out = {"group": name, "n_motifs": len(members), "motif_ids": ";".join(member_ids),
           "observed_union_hits": int(starts.size),
           "observed_runs_with_hit": int(np.unique(bg["run_index"][starts]).size),
           "observed_sequences_with_hit": int(np.unique(bg["seq_index"][starts]).size)}
    values, counts = bg["run_len_values"], bg["run_len_counts"]
    for model, T, mu, cum in (("global_markov", G["T"], G["mu"], G["cum"]),
                              ("global_iid", G["T_iid"], G["mu_iid"], G["cum_iid"])):
        success, n_states = first_success(members, T)
        out[f"E_union_hits_{model}"] = union_expected(success, mu, cum, values, counts)
        out["automaton_states"] = n_states
    return out


def write_kmer_csv(path, counts, words):
    total = int(counts.sum())
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["kmer", "count", "frequency", "total_windows"])
        for word, count in sorted(zip(words, counts.ravel().tolist())):
            if count:
                writer.writerow([word, count, f"{count / total:.12g}", total])


def write_positional_aa_frequencies(path, k1_bin, bin_lengths):
    total_length = int(bin_lengths.sum())
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        header = ["amino_acid"]
        for j in range(NBINS):
            header += [f"bin_{j + 1}_count", f"bin_{j + 1}_freq"]
        writer.writerow(header + ["global_freq", "chi2_statistic", "p_value"])
        for a_idx, aa in enumerate(ALPHABET):
            row = [aa]
            counts = [int(k1_bin[j, a_idx]) for j in range(NBINS)]
            for j in range(NBINS):
                freq = counts[j] / bin_lengths[j] if bin_lengths[j] > 0 else 0.0
                row += [counts[j], f"{freq:.6g}"]
            global_freq = sum(counts) / total_length if total_length > 0 else 0.0
            row.append(f"{global_freq:.6g}")
            stat, p = chi_square_test(counts, [bin_lengths[j] * global_freq for j in range(NBINS)])
            row += [f"{stat:.6g}", f"{p:.6g}"]
            writer.writerow(row)


def per_10k(x, total):
    return x / total * 10000 if total > 0 else 0.0


def fold(obs, exp):
    if exp > 0:
        return obs / exp
    return obs / 1e-12 if obs > 0 else 0.0


def analyse_dataset(fasta_path, motifs, groups, out_dir, cache_dir, cores):
    base = os.path.splitext(os.path.basename(fasta_path))[0]
    logging.info("Dataset %s", base)
    bg, md5 = load_background(fasta_path, cache_dir)
    values, counts = bg["run_len_values"], bg["run_len_counts"]
    max_len = int(values.max())
    total_length = int(bg["total_length"])
    pi, T = markov_parameters(bg["k1"], bg["k2"])
    T_iid = np.tile(pi, (NA, 1))
    pi_bin = np.empty((NBINS, NA))
    T_bin = np.empty((NBINS, NA, NA))
    for j in range(NBINS):
        pi_bin[j], T_bin[j] = markov_parameters(bg["k1_bin"][j], bg["k2_bin"][j])
    mu, cum = marginals(pi, T, max_len)
    mu_iid, cum_iid = marginals(pi, T_iid, max_len)
    lengths = sorted({m.length for m in motifs})
    t0 = time.time()
    G.clear()
    G.update({
        "bg": bg, "motifs": motifs, "motif_by_id": {m.motif_id: m for m in motifs},
        "pi": pi, "T": T, "T_iid": T_iid, "pi_bin": pi_bin, "T_bin": T_bin,
        "mu": mu, "cum": cum, "mu_iid": mu_iid, "cum_iid": cum_iid,
        "window_mass": {L: window_mass(cum, values, counts, L) for L in lengths},
        "iid_windows": {L: float(sum(c * (n - L + 1) for n, c in zip(values.tolist(), counts.tolist()) if n >= L))
                        for L in lengths},
        "patterns": {L: bin_pattern_weights(values, counts, L) for L in lengths},
        "window_bins": {L: window_starts_per_bin(bg, L) for L in lengths},
    })
    logging.info("Null-model parameters ready in %.1f s", time.time() - t0)
    t0 = time.time()
    order = sorted(range(len(motifs)), key=lambda i: -motifs[i].length)
    if cores > 1:
        with mp.get_context("fork").Pool(processes=cores) as pool:
            res = pool.map(motif_worker, order, chunksize=1)
            group_items = list(groups.items())
            group_res = pool.map(group_worker, group_items, chunksize=1) if group_items else []
    else:
        res = [motif_worker(i) for i in order]
        group_res = [group_worker(item) for item in groups.items()]
    results = {r["motif_id"]: r for r in res}
    logging.info("Motif statistics computed in %.1f s", time.time() - t0)

    write_kmer_csv(os.path.join(out_dir, f"{base}_k1.csv"), bg["k1"], list(ALPHABET))
    write_kmer_csv(os.path.join(out_dir, f"{base}_k2.csv"), bg["k2"],
                   [a + b for a in ALPHABET for b in ALPHABET])
    write_positional_aa_frequencies(os.path.join(out_dir, f"{base}_positional_aa_frequencies.csv"),
                                    bg["k1_bin"], bg["bin_lengths"])

    pvals = {model: [] for model in MODELS}
    positional = {}
    for m in motifs:
        r = results[m.motif_id]
        obs = r["observed_total_hits"]
        for model in MODELS:
            pvals[model].append(poisson_sf(obs, r[f"E_{model}"]))
        wb = G["window_bins"][m.length]
        exp_bins = (obs * (wb / wb.sum())).tolist() if wb.sum() > 0 else [0.0] * NBINS
        positional[m.motif_id] = (exp_bins, chi_square_test(r["observed_by_bin"], exp_bins))
    qvals = {model: bh_qvalues(pvals[model]) for model in MODELS}

    with open(os.path.join(out_dir, f"{base}_motif_positional_details.csv"), "w", newline="",
              encoding="utf-8") as fh:
        writer = csv.writer(fh)
        header = ["motif_id", "motif_regex"]
        for j in range(NBINS):
            header += [f"bin_{j + 1}_observed", f"bin_{j + 1}_expected", f"bin_{j + 1}_enrichment"]
        writer.writerow(header + ["chi2_statistic", "p_value_positional"])
        for m in motifs:
            r = results[m.motif_id]
            exp_bins, (stat, p) = positional[m.motif_id]
            row = [m.motif_id, m.regex]
            for j in range(NBINS):
                o = r["observed_by_bin"][j]
                e = exp_bins[j]
                row += [o, f"{e:.6g}", f"{(o / e if e > 0 else 0.0):.6g}"]
            writer.writerow(row + [f"{stat:.6g}", f"{p:.6g}"])

    header = ["motif_id", "motif_regex", "motif_length", "alpha", "P_dataset_ge1_markov",
              "observed_any", "observed_total_hits", "observed_hits_per_10k"]
    for model in MODELS:
        header += [f"E_total_hits_{model}", f"expected_hits_per_10k_{model}",
                   f"fold_enrichment_{model}", f"p_value_{model}", f"q_value_{model}"]
    header += ["positional_bias_chi2", "positional_bias_pvalue",
               "observed_sequences_with_hit", "observed_runs_with_hit",
               "E_runs_with_hit_global_markov", "E_runs_with_hit_global_iid",
               "num_sequences", "num_runs", "total_length", "search_automaton_states", "fasta_md5"]
    with open(os.path.join(out_dir, f"{base}_motif_probabilities.csv"), "w", newline="",
              encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        for idx, m in enumerate(motifs):
            r = results[m.motif_id]
            obs = r["observed_total_hits"]
            row = [m.motif_id, m.regex, m.length, f"{ALPHA:.6g}", f"{r['P_dataset_ge1_markov']:.12g}",
                   int(obs > 0), obs, f"{per_10k(obs, total_length):.12g}"]
            for model in MODELS:
                e = r[f"E_{model}"]
                row += [f"{e:.12g}", f"{per_10k(e, total_length):.12g}", f"{fold(obs, e):.12g}",
                        f"{pvals[model][idx]:.12g}", f"{qvals[model][idx]:.12g}"]
            stat, p = positional[m.motif_id][1]
            row += [f"{stat:.12g}", f"{p:.12g}", r["observed_sequences_with_hit"],
                    r["observed_runs_with_hit"], f"{r['E_runs_with_hit_global_markov']:.12g}",
                    f"{r['E_runs_with_hit_global_iid']:.12g}", int(bg["num_sequences"]),
                    int(bg["num_runs"]), total_length, r["search_states"], md5]
            writer.writerow(row)
            if r["E_global_markov"] + 1e-9 < r["E_runs_with_hit_global_markov"] - 1e-9:
                logging.warning("Consistency check failed for %s in %s: expected hits < expected "
                                "sequences with a hit", m.motif_id, base)

    if group_res:
        names = [g["group"] for g in group_res]
        gp = {model: [poisson_sf(g["observed_union_hits"], g[f"E_union_hits_{model}"]) for g in group_res]
              for model in ("global_markov", "global_iid")}
        gq = {model: bh_qvalues(gp[model]) for model in gp}
        with open(os.path.join(out_dir, f"{base}_group_enrichment.csv"), "w", newline="",
                  encoding="utf-8") as fh:
            writer = csv.writer(fh)
            gheader = ["group", "n_motifs", "observed_union_hits", "observed_hits_per_10k"]
            for model in ("global_markov", "global_iid"):
                gheader += [f"E_union_hits_{model}", f"fold_enrichment_{model}", f"p_value_{model}",
                            f"q_value_{model}"]
            gheader += ["observed_sequences_with_hit", "observed_runs_with_hit", "num_sequences",
                        "num_runs", "total_length", "automaton_states", "motif_ids"]
            writer.writerow(gheader)
            for i, g in enumerate(group_res):
                obs = g["observed_union_hits"]
                row = [names[i], g["n_motifs"], obs, f"{per_10k(obs, total_length):.12g}"]
                for model in ("global_markov", "global_iid"):
                    e = g[f"E_union_hits_{model}"]
                    row += [f"{e:.12g}", f"{fold(obs, e):.12g}", f"{gp[model][i]:.12g}",
                            f"{gq[model][i]:.12g}"]
                row += [g["observed_sequences_with_hit"], g["observed_runs_with_hit"],
                        int(bg["num_sequences"]), int(bg["num_runs"]), total_length,
                        g["automaton_states"], g["motif_ids"]]
                writer.writerow(row)
    logging.info("Completed %s", base)


def main():
    parser = argparse.ArgumentParser(description="Motif enrichment under IID and Markov null models.")
    parser.add_argument("--fasta_directory", required=True)
    parser.add_argument("--motifs", required=True, help="motif file (>id / pattern)")
    parser.add_argument("--output_directory", required=True)
    parser.add_argument("--groups", default=None, help="TSV with columns group and motif_id")
    parser.add_argument("--cache_directory", default=None, help="folder for cached backgrounds")
    parser.add_argument("--datasets", nargs="*", default=None, help="restrict to these FASTA base names")
    parser.add_argument("--cores", type=int, default=1)
    args = parser.parse_args()
    setup_logging()
    motifs = read_motifs(args.motifs)
    logging.info("%d motifs read from %s", len(motifs), args.motifs)
    groups = read_groups(args.groups, {m.motif_id for m in motifs}) if args.groups else {}
    if groups:
        logging.info("%d motif groups read from %s", len(groups), args.groups)
    os.makedirs(args.output_directory, exist_ok=True)
    fastas = []
    for f in sorted(os.listdir(args.fasta_directory)):
        path = os.path.join(args.fasta_directory, f)
        if f.startswith(".") or not os.path.isfile(path) or not f.endswith((".fasta", ".fa", ".faa")):
            continue
        if args.datasets and os.path.splitext(f)[0] not in args.datasets:
            continue
        fastas.append(path)
    if not fastas:
        logging.error("No FASTA files found in %s", args.fasta_directory)
        sys.exit(1)
    for path in fastas:
        analyse_dataset(path, motifs, groups, args.output_directory, args.cache_directory,
                        max(1, args.cores))


if __name__ == "__main__":
    main()
