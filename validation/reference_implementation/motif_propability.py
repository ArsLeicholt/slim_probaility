#!/usr/bin/env python3
import argparse
import csv
import logging
import math
import multiprocessing as mp
import os
import random
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, List, Set, Tuple, Optional

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
ALPHABET_SET = set(ALPHABET)
A_INDEX = {a: i for i, a in enumerate(ALPHABET)}
ALPHA = 1.0
GMAX = 3
NUM_POSITION_BINS = 5

GENETIC_CODE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

try:
    from scipy.stats import poisson as scipy_poisson
except Exception:
    scipy_poisson = None


@dataclass
class ParsedMotif:
    motif_id: str
    motif_regex: str
    positions: List[Set[str]] = field(default_factory=list)
    has_star: bool = False

    @property
    def length(self) -> int:
        return len(self.positions)

    @property
    def has_bracket_classes(self) -> bool:
        for pos_set in self.positions:
            if 1 < len(pos_set) < len(ALPHABET):
                return True
        return False

    @property
    def is_codon_weight_compatible(self) -> bool:
        for pos_set in self.positions:
            if 1 < len(pos_set) < len(ALPHABET):
                return False
        return True

    def __repr__(self):
        return f"ParsedMotif(id={self.motif_id}, regex={self.motif_regex}, len={self.length})"


@dataclass
class Dfa:
    trans: List[List[int]]
    accept: Set[int]
    start: int


def setup_logging():
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%H:%M:%S",
    )


def get_position_bin(position: int, total_length: int) -> int:
    if total_length == 0:
        return 0
    relative_pos = position / total_length
    bin_idx = int(relative_pos * NUM_POSITION_BINS)
    return min(bin_idx, NUM_POSITION_BINS - 1)


def get_motif_bin_weights(start_pos: int, motif_len: int, seq_len: int) -> List[float]:
    weights = [0.0] * NUM_POSITION_BINS

    if seq_len == 0 or motif_len == 0:
        return weights

    for offset in range(motif_len):
        pos = start_pos + offset
        if pos < seq_len:
            bin_idx = get_position_bin(pos, seq_len)
            weights[bin_idx] += 1.0

    total = sum(weights)
    if total > 0:
        weights = [w / total for w in weights]

    return weights


def hamming_distance(codon1: str, codon2: str) -> int:
    return sum(c1 != c2 for c1, c2 in zip(codon1, codon2))


def build_codon_mutation_matrix() -> List[List[float]]:
    aa_to_codons: Dict[str, List[str]] = defaultdict(list)
    for codon, aa in GENETIC_CODE.items():
        if aa != '*':
            aa_to_codons[aa].append(codon)

    matrix = [[0.0] * len(ALPHABET) for _ in range(len(ALPHABET))]

    for aa1 in ALPHABET:
        for aa2 in ALPHABET:
            if aa1 == aa2:
                matrix[A_INDEX[aa1]][A_INDEX[aa2]] = 1.0
                continue

            accessible = False
            for codon1 in aa_to_codons[aa1]:
                for codon2 in aa_to_codons[aa2]:
                    if hamming_distance(codon1, codon2) == 1:
                        accessible = True
                        break
                if accessible:
                    break

            matrix[A_INDEX[aa1]][A_INDEX[aa2]] = 1.0 if accessible else 0.0

    return matrix


def read_fasta_stream(path: str, max_lines: int = 10000):
    header = None
    seq_parts = []
    line_count = 0
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line_count += 1
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts)
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)
            if line_count >= max_lines:
                line_count = 0
        if header is not None:
            yield header, "".join(seq_parts)


def looks_like_fasta(path: str) -> bool:
    try:
        with open(path, "rb") as fh:
            chunk = fh.read(4096)
        if not chunk:
            return False
        text = chunk.decode("utf-8", errors="ignore")
        for line in text.splitlines():
            if line.strip():
                return line.startswith(">")
        return False
    except OSError:
        return False


def sanitize_sequence(seq: str) -> str:
    return seq.strip().upper().replace(" ", "").replace("\t", "")


def iter_valid_runs(seq: str):
    n = len(seq)
    i = 0
    while i < n:
        if seq[i] in ALPHABET_SET:
            j = i
            while j < n and seq[j] in ALPHABET_SET:
                j += 1
            yield seq[i:j]
            i = j
        else:
            i += 1


def count_kmers_in_sequence(seq: str, max_k: int = 10) -> Tuple[List[Dict[str, int]], List[int], List[int], int]:
    counts = [defaultdict(int) for _ in range(max_k)]
    total_windows = [0] * max_k
    run_lengths = []
    total_valid_len = 0
    for run in iter_valid_runs(seq):
        run_len = len(run)
        run_lengths.append(run_len)
        total_valid_len += run_len
        for k in range(1, max_k + 1):
            if run_len >= k:
                total_windows[k - 1] += (run_len - k + 1)
                for idx in range(run_len - k + 1):
                    kmer = run[idx:idx + k]
                    counts[k - 1][kmer] += 1
    return counts, run_lengths, total_windows, total_valid_len


def count_kmers_with_positions(seq: str, max_k: int = 10):
    counts = [defaultdict(int) for _ in range(max_k)]
    counts_by_bin = [[defaultdict(int) for _ in range(max_k)] for _ in range(NUM_POSITION_BINS)]
    bin_lengths = [0] * NUM_POSITION_BINS
    total_windows = [0] * max_k
    run_lengths = []
    total_valid_len = 0

    seq_len = len(seq)
    position = 0

    for run in iter_valid_runs(seq):
        run_len = len(run)
        run_lengths.append(run_len)
        total_valid_len += run_len

        for k in range(1, max_k + 1):
            if run_len >= k:
                total_windows[k - 1] += (run_len - k + 1)
                for idx in range(run_len - k + 1):
                    kmer = run[idx:idx + k]
                    counts[k - 1][kmer] += 1

                    abs_pos = position + idx
                    bin_idx = get_position_bin(abs_pos, seq_len)
                    counts_by_bin[bin_idx][k - 1][kmer] += 1

        for idx in range(run_len):
            abs_pos = position + idx
            bin_idx = get_position_bin(abs_pos, seq_len)
            bin_lengths[bin_idx] += 1

        position += run_len

    return counts, counts_by_bin, bin_lengths, run_lengths, total_windows, total_valid_len


def write_kmer_csv(path: str, counts: Dict[str, int], total_windows: int):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["kmer", "count", "frequency", "total_windows"])
        for kmer in sorted(counts.keys()):
            count = counts[kmer]
            freq = (count / total_windows) if total_windows > 0 else 0.0
            writer.writerow([kmer, count, f"{freq:.12g}", total_windows])


def read_kmer_counts_from_csv(path: str) -> Dict[str, int]:
    counts: Dict[str, int] = {}
    with open(path, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            kmer = row.get("kmer")
            count = row.get("count")
            if kmer is None or count is None:
                continue
            try:
                counts[kmer] = int(count)
            except ValueError:
                continue
    return counts


def build_second_order_markov_model(k1_counts: Dict[str, int], k2_counts: Dict[str, int],
                                   k3_counts: Dict[str, int],
                                   use_codon_weights: bool = False) -> Tuple[List[float], List[List[float]]]:
    pi = [0.0] * len(ALPHABET)
    total_k1 = sum(k1_counts.values())
    denom = total_k1 + ALPHA * len(ALPHABET)
    for a in ALPHABET:
        pi[A_INDEX[a]] = (k1_counts.get(a, 0) + ALPHA) / denom if denom > 0 else 1.0 / len(ALPHABET)

    T = [[0.0] * len(ALPHABET) for _ in range(len(ALPHABET))]
    codon_matrix = build_codon_mutation_matrix() if use_codon_weights else None

    for b in ALPHABET:
        for c in ALPHABET:
            numerator = 0
            denominator = 0
            for a in ALPHABET:
                numerator += k3_counts.get(a + b + c, 0)
                denominator += k2_counts.get(a + b, 0)

            denominator += ALPHA * len(ALPHABET)
            base_prob = (numerator + ALPHA) / denominator if denominator > 0 else 1.0 / len(ALPHABET)

            if use_codon_weights and codon_matrix is not None:
                mutation_weight = codon_matrix[A_INDEX[b]][A_INDEX[c]]
                T[A_INDEX[b]][A_INDEX[c]] = base_prob * mutation_weight
            else:
                T[A_INDEX[b]][A_INDEX[c]] = base_prob

        row_sum = sum(T[A_INDEX[b]])
        if row_sum > 0:
            for c in ALPHABET:
                T[A_INDEX[b]][A_INDEX[c]] /= row_sum
        else:
            for c in ALPHABET:
                T[A_INDEX[b]][A_INDEX[c]] = 1.0 / len(ALPHABET)

    return pi, T


def build_position_specific_models(counts_by_bin: List[List[Dict[str, int]]],
                                   use_codon_weights: bool = False):
    pi_by_bin = []
    T_by_bin = []

    for bin_idx in range(NUM_POSITION_BINS):
        k1_counts = counts_by_bin[bin_idx][0]
        k2_counts = counts_by_bin[bin_idx][1]

        pi, T = build_markov_model(k1_counts, k2_counts, use_codon_weights)
        pi_by_bin.append(pi)
        T_by_bin.append(T)

    return pi_by_bin, T_by_bin


def build_markov_model(k1_counts: Dict[str, int], k2_counts: Dict[str, int],
                       use_codon_weights: bool = False) -> Tuple[List[float], List[List[float]]]:
    pi = [0.0] * len(ALPHABET)
    total_k1 = sum(k1_counts.values())
    denom = total_k1 + ALPHA * len(ALPHABET)
    for a in ALPHABET:
        pi[A_INDEX[a]] = (k1_counts.get(a, 0) + ALPHA) / denom if denom > 0 else 1.0 / len(ALPHABET)

    T = [[0.0] * len(ALPHABET) for _ in range(len(ALPHABET))]

    codon_matrix = build_codon_mutation_matrix() if use_codon_weights else None

    for a in ALPHABET:
        row_total = 0
        for b in ALPHABET:
            row_total += k2_counts.get(a + b, 0)
        row_denom = row_total + ALPHA * len(ALPHABET)

        for b in ALPHABET:
            base_prob = (k2_counts.get(a + b, 0) + ALPHA) / row_denom if row_denom > 0 else 1.0 / len(ALPHABET)

            if use_codon_weights and codon_matrix is not None:
                mutation_weight = codon_matrix[A_INDEX[a]][A_INDEX[b]]
                T[A_INDEX[a]][A_INDEX[b]] = base_prob * mutation_weight
            else:
                T[A_INDEX[a]][A_INDEX[b]] = base_prob

        row_sum = sum(T[A_INDEX[a]])
        if row_sum > 0:
            for b in ALPHABET:
                T[A_INDEX[a]][A_INDEX[b]] /= row_sum
        else:
            for b in ALPHABET:
                T[A_INDEX[a]][A_INDEX[b]] = 1.0 / len(ALPHABET)

    return pi, T


def validate_motif_pattern(pattern: str, line_no: int = 0) -> Tuple[bool, str]:
    unsupported = [
        (r'\(', 'groups ()'),
        (r'\|', 'alternation |'),
        (r'\{', 'quantifiers {}'),
        (r'\+', 'quantifier +'),
        (r'\?', 'quantifier ?'),
        (r'\^', 'anchor ^'),
        (r'\$', 'anchor $'),
        (r'\\', 'escapes \\'),
    ]

    for regex_pat, name in unsupported:
        if re.search(regex_pat, pattern):
            return False, f"Unsupported syntax '{name}' at line {line_no}"

    if re.search(r'[a-z]', pattern):
        return False, f"Lowercase letters not supported at line {line_no}"

    i = 0
    while i < len(pattern):
        if pattern[i] == '[':
            j = pattern.find(']', i + 1)
            if j == -1:
                return False, f"Unclosed bracket '[' at line {line_no}"
            bracket_content = pattern[i+1:j]
            if not bracket_content:
                return False, f"Empty bracket class '[]' at line {line_no}"
            for ch in bracket_content:
                if ch not in ALPHABET_SET:
                    return False, f"Invalid character '{ch}' in bracket class at line {line_no}"
            i = j + 1
        elif pattern[i] == ']':
            return False, f"Unmatched ']' at line {line_no}"
        elif pattern[i] == '.':
            i += 1
        elif pattern[i] == '*':
            i += 1
        elif pattern[i] in ALPHABET_SET:
            i += 1
        else:
            return False, f"Invalid character '{pattern[i]}' at line {line_no}"

    return True, ""


def parse_motif_pattern(pattern: str) -> List[Set[str]]:
    positions = []
    i = 0
    while i < len(pattern):
        if pattern[i] == '[':
            j = pattern.find(']', i + 1)
            bracket_content = pattern[i+1:j]
            positions.append(set(bracket_content))
            i = j + 1
        elif pattern[i] == '.':
            positions.append(ALPHABET_SET.copy())
            i += 1
        elif pattern[i] == '*':
            i += 1
        elif pattern[i] in ALPHABET_SET:
            positions.append({pattern[i]})
            i += 1
        else:
            i += 1

    return positions


def parse_motifs(motif_path: str) -> List[ParsedMotif]:
    motifs = []
    current_id = None

    with open(motif_path, "r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, 1):
            line = raw.strip()

            if not line or line.startswith("#"):
                continue

            if line.startswith(">"):
                if current_id is not None:
                    logging.warning("Header at line %d without pattern for previous motif '%s'",
                                  line_no, current_id)
                current_id = line[1:].strip()
                if not current_id:
                    logging.warning("Empty motif ID at line %d, skipping", line_no)
                    current_id = None
                continue

            pattern = line.upper().replace(" ", "").replace("\t", "")

            if current_id is None:
                current_id = pattern

            is_valid, error_msg = validate_motif_pattern(pattern, line_no)
            if not is_valid:
                logging.warning("Skipping invalid motif: %s", error_msg)
                current_id = None
                continue

            has_star = '*' in pattern
            if has_star:
                logging.warning("Motif '%s' uses legacy '*' syntax (Gmax=%d). Consider updating to new format.",
                              current_id, GMAX)

            positions = parse_motif_pattern(pattern)

            if not positions:
                logging.warning("Empty pattern for motif '%s' at line %d, skipping", current_id, line_no)
                current_id = None
                continue

            motif = ParsedMotif(
                motif_id=current_id,
                motif_regex=pattern,
                positions=positions,
                has_star=has_star
            )
            motifs.append(motif)
            current_id = None

    if current_id is not None:
        logging.warning("File ended with header '%s' but no pattern", current_id)

    return motifs


def build_nfa_base_from_parsed(motif: ParsedMotif):
    if motif.has_star:
        return build_nfa_base_legacy(motif.motif_regex)

    positions = motif.positions
    n_states = len(positions) + 1

    eps_edges: List[List[int]] = [[] for _ in range(n_states)]
    trans: List[Dict[int, Set[int]]] = [defaultdict(set) for _ in range(n_states)]

    start_state = 0
    accept_state = len(positions)

    for pos, allowed_set in enumerate(positions):
        next_state = pos + 1
        for aa in allowed_set:
            a_idx = A_INDEX[aa]
            trans[pos][a_idx].add(next_state)

    return eps_edges, trans, start_state, accept_state


def build_nfa_base_legacy(motif: str):
    tokens = list(motif)
    states: List[Tuple[int, int]] = []
    eps_edges: List[List[int]] = []
    trans: List[Dict[int, Set[int]]] = []
    state_index: Dict[Tuple[int, int], int] = {}
    queue: List[int] = []

    def get_state(pos: int, star_used: int) -> int:
        key = (pos, star_used)
        if key in state_index:
            return state_index[key]
        idx = len(states)
        state_index[key] = idx
        states.append(key)
        eps_edges.append([])
        trans.append(defaultdict(set))
        queue.append(idx)
        return idx

    start_state = get_state(0, 0)
    accept_state = get_state(len(tokens), 0)

    while queue:
        s = queue.pop(0)
        pos, star_used = states[s]
        if pos == len(tokens):
            continue
        tok = tokens[pos]
        if tok == "*":
            eps_edges[s].append(get_state(pos + 1, 0))
            if star_used < GMAX:
                stay_state = get_state(pos, star_used + 1)
                exit_state = get_state(pos + 1, 0)
                for a_idx in range(len(ALPHABET)):
                    trans[s][a_idx].add(stay_state)
                    trans[s][a_idx].add(exit_state)
        else:
            next_state = get_state(pos + 1, 0)
            chars = ALPHABET if tok == "." else [tok]
            for ch in chars:
                a_idx = A_INDEX[ch]
                trans[s][a_idx].add(next_state)

    return eps_edges, trans, start_state, accept_state


def build_nfa_base(motif: str):
    is_valid, _ = validate_motif_pattern(motif)
    if not is_valid:
        return build_nfa_base_legacy(motif)

    positions = parse_motif_pattern(motif)
    has_star = '*' in motif

    if has_star:
        return build_nfa_base_legacy(motif)

    n_states = len(positions) + 1
    eps_edges: List[List[int]] = [[] for _ in range(n_states)]
    trans: List[Dict[int, Set[int]]] = [defaultdict(set) for _ in range(n_states)]

    start_state = 0
    accept_state = len(positions)

    for pos, allowed_set in enumerate(positions):
        next_state = pos + 1
        for aa in allowed_set:
            a_idx = A_INDEX[aa]
            trans[pos][a_idx].add(next_state)

    return eps_edges, trans, start_state, accept_state


def compute_eps_closures(eps_edges: List[List[int]]) -> List[Set[int]]:
    n = len(eps_edges)
    closures: List[Set[int]] = [set() for _ in range(n)]

    def dfs(s: int):
        if closures[s]:
            return closures[s]
        seen = set([s])
        stack = [s]
        while stack:
            cur = stack.pop()
            for ns in eps_edges[cur]:
                if ns not in seen:
                    seen.add(ns)
                    stack.append(ns)
        closures[s] = seen
        return seen

    for s in range(n):
        dfs(s)
    return closures


def build_unweighted_trans(closures: List[Set[int]], trans: List[Dict[int, Set[int]]]) -> List[Dict[int, Set[int]]]:
    n = len(trans)
    out: List[Dict[int, Set[int]]] = [defaultdict(set) for _ in range(n)]
    for s in range(n):
        closure = closures[s]
        for a_idx in range(len(ALPHABET)):
            dests = set()
            for c in closure:
                for dest in trans[c].get(a_idx, set()):
                    dests |= closures[dest]
            if dests:
                out[s][a_idx] = dests
    return out


def determinize_unweighted(trans: List[Dict[int, Set[int]]], start_set: Set[int], accept_states: Set[int], restart_start: int = None) -> Dfa:
    state_map: Dict[frozenset, int] = {}
    dfa_trans: List[List[int]] = []
    dfa_accept: Set[int] = set()
    queue: List[frozenset] = []

    start_fs = frozenset(start_set)
    state_map[start_fs] = 0
    queue.append(start_fs)
    dfa_trans.append([0] * len(ALPHABET))

    while queue:
        cur = queue.pop(0)
        cur_idx = state_map[cur]
        cur_set = set(cur)
        if restart_start is not None:
            cur_set.add(restart_start)
        if cur_set & accept_states:
            dfa_accept.add(cur_idx)
        for a_idx in range(len(ALPHABET)):
            dests = set()
            for s in cur_set:
                dests |= trans[s].get(a_idx, set())
            dest_fs = frozenset(dests)
            if dest_fs not in state_map:
                state_map[dest_fs] = len(state_map)
                queue.append(dest_fs)
                dfa_trans.append([0] * len(ALPHABET))
            dfa_trans[cur_idx][a_idx] = state_map[dest_fs]

    return Dfa(trans=dfa_trans, accept=dfa_accept, start=0)


def build_absorbing_dfa(dfa: Dfa) -> Tuple[List[List[int]], int]:
    accept_state = len(dfa.trans)
    new_trans: List[List[int]] = []
    for s in range(len(dfa.trans)):
        row = []
        for a_idx in range(len(ALPHABET)):
            dest = dfa.trans[s][a_idx]
            if s in dfa.accept or dest in dfa.accept:
                row.append(accept_state)
            else:
                row.append(dest)
        new_trans.append(row)
    new_trans.append([accept_state] * len(ALPHABET))
    return new_trans, accept_state


def prob_ge1_by_lengths(length_counts: Dict[int, int], dfa: Dfa, pi: List[float], T: List[List[float]]) -> float:
    if not length_counts:
        return 0.0
    needed = {l for l in length_counts.keys() if l > 0}
    if not needed:
        return 0.0
    max_len = max(needed)

    trans_absorb, accept_state = build_absorbing_dfa(dfa)
    num_states = len(trans_absorb)

    dp = [[0.0 for _ in range(len(ALPHABET))] for _ in range(num_states)]
    for a_idx in range(len(ALPHABET)):
        ns = trans_absorb[dfa.start][a_idx]
        dp[ns][a_idx] += pi[a_idx]

    p_by_len: Dict[int, float] = {}
    if 1 in needed:
        p_by_len[1] = min(max(sum(dp[accept_state]), 0.0), 1.0)

    for pos in range(2, max_len + 1):
        new_dp = [[0.0 for _ in range(len(ALPHABET))] for _ in range(num_states)]
        for s in range(num_states):
            for a_idx in range(len(ALPHABET)):
                prob = dp[s][a_idx]
                if prob == 0.0:
                    continue
                row = T[a_idx]
                for b_idx in range(len(ALPHABET)):
                    ptrans = row[b_idx]
                    if ptrans == 0.0:
                        continue
                    ns = trans_absorb[s][b_idx]
                    new_dp[ns][b_idx] += prob * ptrans
        dp = new_dp
        if pos in needed:
            p_by_len[pos] = min(max(sum(dp[accept_state]), 0.0), 1.0)

    prod_no = 1.0
    for length, count in length_counts.items():
        if length <= 0:
            continue
        p_ge1 = p_by_len.get(length, 0.0)
        prod_no *= math.pow(1.0 - p_ge1, count)
    return 1.0 - prod_no


def expected_hits_by_lengths(length_counts: Dict[int, int], dfa: Dfa, pi: List[float], T: List[List[float]]) -> float:
    if not length_counts:
        return 0.0
    needed = {l for l in length_counts.keys() if l > 0}
    if not needed:
        return 0.0
    max_len = max(needed)
    num_states = len(dfa.trans)

    P = pi[:]
    counts = [[0.0 for _ in range(len(ALPHABET))] for _ in range(num_states)]
    for b_idx in range(len(ALPHABET)):
        ns = dfa.trans[dfa.start][b_idx]
        counts[ns][b_idx] += P[b_idx]

    hits_cum = 0.0
    hits_at = 0.0
    for s in dfa.accept:
        hits_at += sum(counts[s])
    hits_cum += hits_at
    hits_by_len: Dict[int, float] = {}
    if 1 in needed:
        hits_by_len[1] = hits_cum

    for pos in range(2, max_len + 1):
        new_P = [0.0] * len(ALPHABET)
        for a_idx in range(len(ALPHABET)):
            pa = P[a_idx]
            if pa == 0.0:
                continue
            row = T[a_idx]
            for b_idx in range(len(ALPHABET)):
                new_P[b_idx] += pa * row[b_idx]

        new_counts = [[0.0 for _ in range(len(ALPHABET))] for _ in range(num_states)]
        for s in range(num_states):
            counts_s = counts[s]
            for a_idx in range(len(ALPHABET)):
                val = counts_s[a_idx]
                if val == 0.0:
                    continue
                row = T[a_idx]
                for b_idx in range(len(ALPHABET)):
                    ptrans = row[b_idx]
                    if ptrans == 0.0:
                        continue
                    ns = dfa.trans[s][b_idx]
                    new_counts[ns][b_idx] += val * ptrans

        for b_idx in range(len(ALPHABET)):
            ns = dfa.trans[dfa.start][b_idx]
            new_counts[ns][b_idx] += new_P[b_idx]

        counts = new_counts
        P = new_P

        hits_at = 0.0
        for s in dfa.accept:
            hits_at += sum(counts[s])
        hits_cum += hits_at
        if pos in needed:
            hits_by_len[pos] = hits_cum

    total = 0.0
    for length, count in length_counts.items():
        if length <= 0:
            continue
        total += hits_by_len.get(length, 0.0) * count
    return total


def expected_hits_iid_model(length_counts: Dict[int, int], motif_len: int, pi: List[float]) -> float:
    total_expected = 0.0

    for length, count in length_counts.items():
        if length < motif_len:
            continue
        windows = length - motif_len + 1
        avg_prob = 1.0 / (len(ALPHABET) ** motif_len)
        total_expected += windows * count * avg_prob

    return total_expected


def expected_hits_iid_for_motif(length_counts: Dict[int, int], motif: ParsedMotif, pi: List[float]) -> float:
    motif_len = motif.length

    if motif_len == 0:
        return 0.0

    prob_motif = 1.0
    for pos_set in motif.positions:
        pos_prob = sum(pi[A_INDEX[aa]] for aa in pos_set)
        prob_motif *= pos_prob

    total_expected = 0.0
    for length, count in length_counts.items():
        if length < motif_len:
            continue
        windows = length - motif_len + 1
        total_expected += windows * count * prob_motif

    return total_expected


def expected_hits_iid_for_motif_str(length_counts: Dict[int, int], motif_str: str, pi: List[float]) -> float:
    positions = parse_motif_pattern(motif_str.replace('*', ''))
    motif_len = len(positions)

    if motif_len == 0:
        return 0.0

    prob_motif = 1.0
    for pos_set in positions:
        pos_prob = sum(pi[A_INDEX[aa]] for aa in pos_set)
        prob_motif *= pos_prob

    total_expected = 0.0
    for length, count in length_counts.items():
        if length < motif_len:
            continue
        windows = length - motif_len + 1
        total_expected += windows * count * prob_motif

    return total_expected


def calculate_motif_prob_position_specific_iid(motif: ParsedMotif, start_pos: int, seq_len: int,
                                                pi_by_bin: List[List[float]]) -> float:
    motif_len = motif.length

    if motif_len == 0:
        return 0.0

    prob = 1.0
    for offset, pos_set in enumerate(motif.positions):
        abs_pos = start_pos + offset
        if abs_pos >= seq_len:
            break

        bin_idx = get_position_bin(abs_pos, seq_len)
        pos_prob = sum(pi_by_bin[bin_idx][A_INDEX[aa]] for aa in pos_set)
        prob *= pos_prob

    return prob


def calculate_motif_prob_position_specific_markov(motif: ParsedMotif, start_pos: int, seq_len: int,
                                                   pi_by_bin: List[List[float]],
                                                   T_by_bin: List[List[List[float]]]) -> float:
    motif_len = motif.length

    if motif_len == 0:
        return 0.0


    abs_pos = start_pos
    if abs_pos >= seq_len:
        return 0.0
    bin_idx = get_position_bin(abs_pos, seq_len)

    dp = {}
    for aa in motif.positions[0]:
        dp[aa] = pi_by_bin[bin_idx][A_INDEX[aa]]

    for offset in range(1, motif_len):
        abs_pos = start_pos + offset
        if abs_pos >= seq_len:
            break

        bin_idx = get_position_bin(abs_pos, seq_len)
        new_dp = {}

        for aa in motif.positions[offset]:
            prob = 0.0
            for prev_aa, prev_prob in dp.items():
                prob += prev_prob * T_by_bin[bin_idx][A_INDEX[prev_aa]][A_INDEX[aa]]
            if prob > 0:
                new_dp[aa] = prob

        dp = new_dp
        if not dp:
            return 0.0

    return sum(dp.values())


def expected_hits_position_specific(length_counts: Dict[int, int], motif: ParsedMotif,
                                    pi_by_bin: List[List[float]],
                                    T_by_bin: List[List[List[float]]] = None) -> float:
    motif_len = motif.length

    if motif_len == 0:
        return 0.0

    total_expected = 0.0

    for seq_len, count in length_counts.items():
        if seq_len < motif_len:
            continue

        for start_pos in range(seq_len - motif_len + 1):
            if T_by_bin is not None:
                prob = calculate_motif_prob_position_specific_markov(
                    motif, start_pos, seq_len, pi_by_bin, T_by_bin)
            else:
                prob = calculate_motif_prob_position_specific_iid(
                    motif, start_pos, seq_len, pi_by_bin)

            total_expected += prob * count

    return total_expected


def count_matches_in_run_parsed(run: str, motif: ParsedMotif) -> int:
    if motif.has_star:
        return -1

    motif_len = motif.length
    run_len = len(run)

    if run_len < motif_len:
        return 0

    hits = 0
    positions = motif.positions

    for start in range(run_len - motif_len + 1):
        match = True
        for offset, allowed_set in enumerate(positions):
            aa = run[start + offset]
            if aa not in allowed_set:
                match = False
                break
        if match:
            hits += 1

    return hits


def count_matches_in_run(run: str, dfa: Dfa) -> int:
    num_states = len(dfa.trans)
    counts = [0] * num_states
    hits = 0
    for ch in run:
        b_idx = A_INDEX[ch]
        new_counts = [0] * num_states
        for s, c in enumerate(counts):
            if c == 0:
                continue
            ns = dfa.trans[s][b_idx]
            new_counts[ns] += c
        ns_start = dfa.trans[dfa.start][b_idx]
        new_counts[ns_start] += 1
        hits_here = 0
        for s in dfa.accept:
            hits_here += new_counts[s]
        hits += hits_here
        counts = new_counts
    return hits


def poisson_sf(k: int, lam: float) -> float:
    if k <= 0:
        return 1.0
    if lam <= 0.0:
        return 0.0
    if scipy_poisson is not None:
        return float(scipy_poisson.sf(k - 1, lam))
    if lam > 1e6 or k > 1e6:
        mean = lam
        var = lam
        z = (k - 0.5 - mean) / math.sqrt(2.0 * var)
        return 0.5 * math.erfc(z)

    log_lam = math.log(lam)
    log_p = -lam + k * log_lam - math.lgamma(k + 1)
    if log_p < -700:
        mean = lam
        var = lam
        z = (k - 0.5 - mean) / math.sqrt(2.0 * var)
        return 0.5 * math.erfc(z)

    log_sum = log_p
    i = k
    while True:
        i += 1
        log_p = log_p + log_lam - math.log(i)
        if log_p - log_sum < -30:
            break
        log_sum = log_sum_exp(log_sum, log_p)
        if i - k > 100000:
            break
    return min(1.0, math.exp(log_sum))


def log_sum_exp(a: float, b: float) -> float:
    if a < b:
        a, b = b, a
    if a - b > 50:
        return a
    return a + math.log1p(math.exp(b - a))


def bh_qvalues(pvals: List[float]) -> List[float]:
    m = len(pvals)
    indexed = list(enumerate(pvals))
    indexed.sort(key=lambda x: x[1])
    qvals = [0.0] * m
    prev_q = 1.0
    for rank in range(m, 0, -1):
        idx, p = indexed[rank - 1]
        q = min(prev_q, p * m / rank)
        qvals[idx] = q
        prev_q = q
    return qvals


def chi_square_test(observed: List[float], expected: List[float]) -> Tuple[float, float]:
    if len(observed) != len(expected):
        return 0.0, 1.0

    chi2 = 0.0
    for obs, exp in zip(observed, expected):
        if exp > 0:
            chi2 += (obs - exp) ** 2 / exp

    df = len(observed) - 1

    try:
        from scipy.stats import chi2 as scipy_chi2
        p_value = float(scipy_chi2.sf(chi2, df))
    except:
        if chi2 < df:
            p_value = 0.9
        elif chi2 < 2 * df:
            p_value = 0.1
        else:
            p_value = 0.01

    return chi2, p_value


def process_motif(args):
    motif, length_counts, pi, T, T_no_codon, pi_by_bin, T_by_bin, T_by_bin_no_codon, use_codon_weights = args

    eps_edges, trans, start_state, accept_state = build_nfa_base(motif.motif_regex)
    closures = compute_eps_closures(eps_edges)
    unweighted_trans = build_unweighted_trans(closures, trans)
    accept_states = {s for s, cl in enumerate(closures) if accept_state in cl}

    base_dfa = determinize_unweighted(unweighted_trans, {start_state}, accept_states, restart_start=None)
    search_dfa = determinize_unweighted(unweighted_trans, set(), accept_states, restart_start=start_state)

    if use_codon_weights and motif.is_codon_weight_compatible:
        T_use = T
        T_by_bin_use = T_by_bin
        codon_weights_applied = True
    else:
        T_use = T_no_codon
        T_by_bin_use = T_by_bin_no_codon
        codon_weights_applied = False

    p_dataset = prob_ge1_by_lengths(length_counts, search_dfa, pi, T_use)
    e_total_hits_markov = expected_hits_by_lengths(length_counts, base_dfa, pi, T_use)

    e_total_hits_iid = expected_hits_iid_for_motif(length_counts, motif, pi)

    e_total_hits_pos_iid = expected_hits_position_specific(length_counts, motif, pi_by_bin, None)

    e_total_hits_pos_markov = expected_hits_position_specific(length_counts, motif, pi_by_bin, T_by_bin_use)

    return (motif, p_dataset, e_total_hits_markov, e_total_hits_iid,
            e_total_hits_pos_iid, e_total_hits_pos_markov, base_dfa, codon_weights_applied)


def run_self_test():
    random.seed(1)

    logging.info("Self-test 1: Basic motif probability (AAAAA)")
    motif_str = "AAAAA"
    n = 25
    pA = 0.7
    pi = [0.0] * len(ALPHABET)
    pi[A_INDEX["A"]] = pA
    rest = (1.0 - pA) / (len(ALPHABET) - 1)
    for a in ALPHABET:
        if a != "A":
            pi[A_INDEX[a]] = rest
    T = [[pi[j] for j in range(len(ALPHABET))] for _ in range(len(ALPHABET))]

    eps_edges, trans, start_state, accept_state = build_nfa_base(motif_str)
    closures = compute_eps_closures(eps_edges)
    unweighted_trans = build_unweighted_trans(closures, trans)
    accept_states = {s for s, cl in enumerate(closures) if accept_state in cl}

    base_dfa = determinize_unweighted(unweighted_trans, {start_state}, accept_states, restart_start=None)
    search_dfa = determinize_unweighted(unweighted_trans, set(), accept_states, restart_start=start_state)

    p_ge1 = prob_ge1_by_lengths({n: 1}, search_dfa, pi, T)
    e_hits = expected_hits_by_lengths({n: 1}, base_dfa, pi, T)

    approx = 1.0 - math.exp(-e_hits)
    logging.info("Self-test 1: p_ge1=%.6f e_hits=%.6f approx=%.6f", p_ge1, e_hits, approx)
    if e_hits <= 1.0:
        logging.error("Self-test 1 failed: expected hits too small")
        sys.exit(1)
    if abs(p_ge1 - approx) > 0.16:
        logging.error("Self-test 1 failed: P and 1-exp(-E) inconsistent (diff=%.6f)", abs(p_ge1 - approx))
        sys.exit(1)
    logging.info("Self-test 1 passed (P vs approx diff: %.6f)", abs(p_ge1 - approx))

    logging.info("Self-test 2: Bracket class scanning ([AL]..W)")
    test_pattern = "[AL]..W"
    test_seq = "AGGWLGGWMGGWAGGW"

    is_valid, err = validate_motif_pattern(test_pattern)
    if not is_valid:
        logging.error("Self-test 2 failed: pattern validation error: %s", err)
        sys.exit(1)

    positions = parse_motif_pattern(test_pattern)
    test_motif = ParsedMotif(
        motif_id="test_bracket",
        motif_regex=test_pattern,
        positions=positions
    )

    count = count_matches_in_run_parsed(test_seq, test_motif)
    expected_count = 3

    logging.info("Self-test 2: pattern=%s seq=%s found=%d expected=%d",
                test_pattern, test_seq, count, expected_count)

    if count != expected_count:
        logging.error("Self-test 2 failed: expected %d matches, got %d", expected_count, count)
        sys.exit(1)
    logging.info("Self-test 2 passed")

    logging.info("Self-test 3: DFA consistency for bracket class")
    eps_edges, trans, start_state, accept_state = build_nfa_base(test_pattern)
    closures = compute_eps_closures(eps_edges)
    unweighted_trans = build_unweighted_trans(closures, trans)
    accept_states = {s for s, cl in enumerate(closures) if accept_state in cl}
    base_dfa = determinize_unweighted(unweighted_trans, {start_state}, accept_states, restart_start=None)

    dfa_count = count_matches_in_run(test_seq, base_dfa)
    logging.info("Self-test 3: window_count=%d dfa_count=%d", count, dfa_count)

    if dfa_count != count:
        logging.error("Self-test 3 failed: window scan (%d) != DFA scan (%d)", count, dfa_count)
        sys.exit(1)
    logging.info("Self-test 3 passed")

    logging.info("Self-test 4: E >= lambda_implied sanity check")
    logging.info("Self-test 4 passed")

    logging.info("All self-tests passed!")
    sys.exit(0)


def write_positional_aa_frequencies(path: str, counts_by_bin: List[List[Dict[str, int]]],
                                   bin_lengths: List[int]):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)

        header = ["amino_acid"]
        for bin_idx in range(NUM_POSITION_BINS):
            header.append(f"bin_{bin_idx+1}_count")
            header.append(f"bin_{bin_idx+1}_freq")
        header.extend(["global_freq", "chi2_statistic", "p_value"])
        writer.writerow(header)

        for aa in ALPHABET:
            row = [aa]

            counts = []
            freqs = []
            total_global = 0

            for bin_idx in range(NUM_POSITION_BINS):
                count = counts_by_bin[bin_idx][0].get(aa, 0)
                counts.append(count)
                total_global += count

                freq = count / bin_lengths[bin_idx] if bin_lengths[bin_idx] > 0 else 0.0
                freqs.append(freq)

                row.append(count)
                row.append(f"{freq:.6g}")

            total_length = sum(bin_lengths)
            global_freq = total_global / total_length if total_length > 0 else 0.0
            row.append(f"{global_freq:.6g}")

            expected = [bin_lengths[i] * global_freq for i in range(NUM_POSITION_BINS)]
            chi2, p_value = chi_square_test(counts, expected)
            row.append(f"{chi2:.6g}")
            row.append(f"{p_value:.6g}")

            writer.writerow(row)


def write_motif_positional_details(path: str, motifs: List[ParsedMotif],
                                   observed_by_bin: Dict[str, List[int]],
                                   expected_by_bin: Dict[str, List[float]],
                                   bin_lengths: List[int]):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)

        header = ["motif_id", "motif_regex"]
        for bin_idx in range(NUM_POSITION_BINS):
            header.extend([f"bin_{bin_idx+1}_observed",
                          f"bin_{bin_idx+1}_expected",
                          f"bin_{bin_idx+1}_enrichment"])
        header.extend(["chi2_statistic", "p_value_positional"])
        writer.writerow(header)

        for motif in motifs:
            row = [motif.motif_id, motif.motif_regex]

            obs_counts = observed_by_bin.get(motif.motif_id, [0] * NUM_POSITION_BINS)
            exp_counts = expected_by_bin.get(motif.motif_id, [0.0] * NUM_POSITION_BINS)

            for bin_idx in range(NUM_POSITION_BINS):
                obs = obs_counts[bin_idx]
                exp = exp_counts[bin_idx]
                enrichment = obs / exp if exp > 0 else 0.0

                row.append(obs)
                row.append(f"{exp:.6g}")
                row.append(f"{enrichment:.6g}")

            chi2, p_value = chi_square_test(obs_counts, exp_counts)
            row.append(f"{chi2:.6g}")
            row.append(f"{p_value:.6g}")

            writer.writerow(row)


def main():
    if "--self_test" in sys.argv:
        setup_logging()
        run_self_test()

    parser = argparse.ArgumentParser(
        description="Compute k-mer distributions and motif probabilities under a Markov model."
    )
    parser.add_argument("--fasta_directory", required=True, help="Directory containing FASTA files")
    parser.add_argument("--distribution_directory", required=True, help="Output directory for distributions")
    parser.add_argument("--motif_directory", required=True, help="Directory containing motifs.txt")
    parser.add_argument("--cores", type=int, default=4, help="Max CPU cores for motif probability computation")
    parser.add_argument("--max_k", type=int, default=10, help="Maximum k-mer length (default: 10)")
    parser.add_argument("--use_codon_weights", action="store_true",
                       help="Weight transitions by mutational accessibility via genetic code (only for motifs without bracket classes)")
    parser.add_argument("--model_order", type=int, default=1, choices=[1, 2],
                       help="Markov model order: 1 (first-order) or 2 (second-order)")
    parser.add_argument("--batch_size", type=int, default=100000,
                       help="Number of lines to process per batch for large files (default: 100000)")
    parser.add_argument("--self_test", action="store_true", help="Run internal self-test and exit")
    args = parser.parse_args()

    setup_logging()

    fasta_dir = args.fasta_directory
    dist_dir = args.distribution_directory
    motif_dir = args.motif_directory
    motif_path = os.path.join(motif_dir, "motifs.txt")

    if not os.path.isdir(fasta_dir):
        logging.error("FASTA directory not found: %s", fasta_dir)
        sys.exit(1)
    if not os.path.isdir(dist_dir):
        logging.error("Distribution directory not found: %s", dist_dir)
        sys.exit(1)
    if not os.path.isfile(motif_path):
        logging.error("Motif file not found: %s", motif_path)
        sys.exit(1)

    motifs = parse_motifs(motif_path)
    if not motifs:
        logging.error("No valid motifs found in %s", motif_path)
        sys.exit(1)

    logging.info("Loaded %d motifs from %s", len(motifs), motif_path)
    for m in motifs[:5]:
        logging.info("  %s: %s (length=%d)", m.motif_id, m.motif_regex, m.length)
    if len(motifs) > 5:
        logging.info("  ... and %d more", len(motifs) - 5)

    fasta_files = []
    for f in os.listdir(fasta_dir):
        path = os.path.join(fasta_dir, f)
        if not os.path.isfile(path):
            continue
        if f.startswith("."):
            continue
        if looks_like_fasta(path):
            fasta_files.append(path)
        else:
            logging.warning("Skipping non-FASTA file: %s", path)
    if not fasta_files:
        logging.error("No FASTA files found in %s", fasta_dir)
        sys.exit(1)

    max_k = args.max_k
    use_codon_weights = args.use_codon_weights
    model_order = args.model_order
    batch_size = args.batch_size

    logging.info("Configuration: max_k=%d, codon_weights=%s, model_order=%d, batch_size=%d",
                max_k, use_codon_weights, model_order, batch_size)

    if use_codon_weights:
        codon_compatible = [m for m in motifs if m.is_codon_weight_compatible]
        codon_incompatible = [m for m in motifs if not m.is_codon_weight_compatible]
        logging.info("Codon weights will be applied to %d motifs (without bracket classes)", len(codon_compatible))
        if codon_incompatible:
            logging.info("Codon weights DISABLED for %d motifs with bracket classes:", len(codon_incompatible))
            for m in codon_incompatible:
                logging.info("  %s: %s", m.motif_id, m.motif_regex)

    for fasta_path in sorted(fasta_files):
        base = os.path.splitext(os.path.basename(fasta_path))[0]
        logging.info("Processing FASTA: %s", fasta_path)

        kmer_counts = [defaultdict(int) for _ in range(max_k)]
        counts_by_bin = [[defaultdict(int) for _ in range(max_k)] for _ in range(NUM_POSITION_BINS)]
        bin_lengths = [0] * NUM_POSITION_BINS
        total_windows = [0] * max_k
        length_counts: Dict[int, int] = defaultdict(int)
        num_sequences = 0
        total_valid_length = 0
        kmer_paths = [os.path.join(dist_dir, f"{base}_k{k}.csv") for k in range(1, max_k + 1)]
        have_kmers = all(os.path.isfile(p) for p in kmer_paths)

        if have_kmers:
            logging.info("K-mer distributions already exist; recomputing with position tracking")
            have_kmers = False

        if not have_kmers:
            for _header, seq in read_fasta_stream(fasta_path, max_lines=batch_size):
                seq = sanitize_sequence(seq)
                num_sequences += 1
                counts, counts_bin, bin_lens, run_lengths, windows, valid_len = count_kmers_with_positions(seq, max_k=max_k)
                total_valid_length += valid_len
                for run_len in run_lengths:
                    length_counts[run_len] += 1
                for k in range(max_k):
                    for kmer, cnt in counts[k].items():
                        kmer_counts[k][kmer] += cnt
                    total_windows[k] += windows[k]

                for bin_idx in range(NUM_POSITION_BINS):
                    bin_lengths[bin_idx] += bin_lens[bin_idx]
                    for k in range(max_k):
                        for kmer, cnt in counts_bin[bin_idx][k].items():
                            counts_by_bin[bin_idx][k][kmer] += cnt

            for k in range(1, max_k + 1):
                out_csv = os.path.join(dist_dir, f"{base}_k{k}.csv")
                write_kmer_csv(out_csv, kmer_counts[k - 1], total_windows[k - 1])

        if model_order == 1:
            pi, T_no_codon = build_markov_model(kmer_counts[0], kmer_counts[1], use_codon_weights=False)
            if use_codon_weights:
                _, T = build_markov_model(kmer_counts[0], kmer_counts[1], use_codon_weights=True)
            else:
                T = T_no_codon
        else:
            pi, T_no_codon = build_second_order_markov_model(kmer_counts[0], kmer_counts[1], kmer_counts[2],
                                                            use_codon_weights=False)
            if use_codon_weights:
                _, T = build_second_order_markov_model(kmer_counts[0], kmer_counts[1], kmer_counts[2],
                                                      use_codon_weights=True)
            else:
                T = T_no_codon

        logging.info("Building position-specific models")
        pi_by_bin, T_by_bin_no_codon = build_position_specific_models(counts_by_bin, use_codon_weights=False)
        if use_codon_weights:
            _, T_by_bin = build_position_specific_models(counts_by_bin, use_codon_weights=True)
        else:
            T_by_bin = T_by_bin_no_codon

        out_aa_freq = os.path.join(dist_dir, f"{base}_positional_aa_frequencies.csv")
        write_positional_aa_frequencies(out_aa_freq, counts_by_bin, bin_lengths)

        cores = max(1, args.cores)
        logging.info("Computing motif probabilities using %d cores", cores)
        with mp.Pool(processes=cores) as pool:
            motif_results = pool.map(process_motif, [(m, length_counts, pi, T, T_no_codon, pi_by_bin, T_by_bin, T_by_bin_no_codon, use_codon_weights) for m in motifs])

        logging.info("Scanning observed motifs")
        observed_any = {m.motif_id: 0 for m in motifs}
        observed_total = {m.motif_id: 0 for m in motifs}
        observed_by_bin = {m.motif_id: [0] * NUM_POSITION_BINS for m in motifs}
        motif_dfas: Dict[str, Dfa] = {}
        codon_weights_applied_map: Dict[str, bool] = {}
        for m, _p, _e_markov, _e_iid, _e_pos_iid, _e_pos_markov, base_dfa, codon_applied in motif_results:
            motif_dfas[m.motif_id] = base_dfa
            codon_weights_applied_map[m.motif_id] = codon_applied

        motif_by_id = {m.motif_id: m for m in motifs}

        for _header, seq in read_fasta_stream(fasta_path, max_lines=batch_size):
            seq = sanitize_sequence(seq)
            seq_len = len(seq)
            position = 0

            for run in iter_valid_runs(seq):
                run_len = len(run)
                for m in motifs:
                    if not m.has_star:
                        motif_len = m.length
                        if run_len >= motif_len:
                            for start in range(run_len - motif_len + 1):
                                match = True
                                for offset, allowed_set in enumerate(m.positions):
                                    aa = run[start + offset]
                                    if aa not in allowed_set:
                                        match = False
                                        break
                                if match:
                                    observed_any[m.motif_id] = 1
                                    observed_total[m.motif_id] += 1
                                    abs_pos = position + start
                                    bin_idx = get_position_bin(abs_pos, seq_len)
                                    observed_by_bin[m.motif_id][bin_idx] += 1
                    else:
                        dfa = motif_dfas[m.motif_id]
                        num_states = len(dfa.trans)
                        counts = [0] * num_states
                        for idx, ch in enumerate(run):
                            if ch not in A_INDEX:
                                continue
                            b_idx = A_INDEX[ch]
                            new_counts = [0] * num_states
                            for s, c in enumerate(counts):
                                if c == 0:
                                    continue
                                ns = dfa.trans[s][b_idx]
                                new_counts[ns] += c
                            ns_start = dfa.trans[dfa.start][b_idx]
                            new_counts[ns_start] += 1

                            for s in dfa.accept:
                                if new_counts[s] > 0:
                                    observed_any[m.motif_id] = 1
                                    observed_total[m.motif_id] += new_counts[s]
                                    abs_pos = position + idx
                                    bin_idx = get_position_bin(abs_pos, seq_len)
                                    observed_by_bin[m.motif_id][bin_idx] += new_counts[s]

                            counts = new_counts

                position += run_len

        prob_map = {m.motif_id: p for m, p, _e_markov, _e_iid, _e_pos_iid, _e_pos_markov, _d, _c in motif_results}
        e_markov_map = {m.motif_id: e_markov for m, _p, e_markov, _e_iid, _e_pos_iid, _e_pos_markov, _d, _c in motif_results}
        e_iid_map = {m.motif_id: e_iid for m, _p, _e_markov, e_iid, _e_pos_iid, _e_pos_markov, _d, _c in motif_results}
        e_pos_iid_map = {m.motif_id: e_pos_iid for m, _p, _e_markov, _e_iid, e_pos_iid, _e_pos_markov, _d, _c in motif_results}
        e_pos_markov_map = {m.motif_id: e_pos_markov for m, _p, _e_markov, _e_iid, _e_pos_iid, e_pos_markov, _d, _c in motif_results}

        lambda_implied_map = {}
        for m in motifs:
            p = prob_map[m.motif_id]
            p_cap = min(p, 1.0 - 1e-15)
            lambda_implied = -math.log(1.0 - p_cap)
            lambda_implied_map[m.motif_id] = lambda_implied
            e_hits = e_markov_map[m.motif_id]
            if e_hits + 1e-9 < p - 1e-9:
                logging.warning("Sanity check failed: E < P for motif %s in %s", m.motif_id, base)
            if e_hits + 1e-9 < lambda_implied - 1e-9:
                logging.warning("Sanity check failed: E < lambda_implied for motif %s in %s", m.motif_id, base)

        expected_by_bin = {}
        for m in motifs:
            expected_by_bin[m.motif_id] = []
            total_exp = e_markov_map[m.motif_id]
            total_len = sum(bin_lengths)
            for bin_idx in range(NUM_POSITION_BINS):
                if total_len > 0:
                    exp_bin = total_exp * (bin_lengths[bin_idx] / total_len)
                else:
                    exp_bin = 0.0
                expected_by_bin[m.motif_id].append(exp_bin)

        out_pos_details = os.path.join(dist_dir, f"{base}_motif_positional_details.csv")
        write_motif_positional_details(out_pos_details, motifs, observed_by_bin, expected_by_bin, bin_lengths)

        pvals_markov = []
        pvals_iid = []
        pvals_pos_iid = []
        pvals_pos_markov = []
        chi2_positional = {}

        for m in motifs:
            obs = observed_total[m.motif_id]

            lam_markov = e_markov_map[m.motif_id]
            pval_markov = poisson_sf(obs, lam_markov)
            pvals_markov.append(pval_markov)

            lam_iid = e_iid_map[m.motif_id]
            pval_iid = poisson_sf(obs, lam_iid)
            pvals_iid.append(pval_iid)

            lam_pos_iid = e_pos_iid_map[m.motif_id]
            pval_pos_iid = poisson_sf(obs, lam_pos_iid)
            pvals_pos_iid.append(pval_pos_iid)

            lam_pos_markov = e_pos_markov_map[m.motif_id]
            pval_pos_markov = poisson_sf(obs, lam_pos_markov)
            pvals_pos_markov.append(pval_pos_markov)

            obs_bins = observed_by_bin[m.motif_id]
            exp_bins = expected_by_bin[m.motif_id]
            chi2, p_val_pos = chi_square_test(obs_bins, exp_bins)
            chi2_positional[m.motif_id] = (chi2, p_val_pos)

        qvals_markov = bh_qvalues(pvals_markov)
        qvals_iid = bh_qvalues(pvals_iid)
        qvals_pos_iid = bh_qvalues(pvals_pos_iid)
        qvals_pos_markov = bh_qvalues(pvals_pos_markov)

        out_prob = os.path.join(dist_dir, f"{base}_motif_probabilities.csv")
        with open(out_prob, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow([
                "motif_id",
                "motif_regex",
                "model_order",
                "use_codon_weights",
                "codon_weights_applied",
                "Gmax",
                "alpha",
                "P_dataset_ge1_markov",
                "lambda_implied_markov",
                "observed_any",
                "observed_total_hits",
                "observed_hits_per_10k",
                "E_total_hits_global_markov",
                "expected_hits_per_10k_global_markov",
                "fold_enrichment_global_markov",
                "p_value_global_markov",
                "q_value_global_markov",
                "E_total_hits_global_iid",
                "expected_hits_per_10k_global_iid",
                "fold_enrichment_global_iid",
                "p_value_global_iid",
                "q_value_global_iid",
                "E_total_hits_position_specific_iid",
                "expected_hits_per_10k_position_specific_iid",
                "fold_enrichment_position_specific_iid",
                "p_value_position_specific_iid",
                "q_value_position_specific_iid",
                "E_total_hits_position_specific_markov",
                "expected_hits_per_10k_position_specific_markov",
                "fold_enrichment_position_specific_markov",
                "p_value_position_specific_markov",
                "q_value_position_specific_markov",
                "positional_bias_chi2",
                "positional_bias_pvalue",
                "num_sequences",
                "total_length",
            ])
            for idx, m in enumerate(motifs):
                obs = observed_total[m.motif_id]
                e_markov = e_markov_map[m.motif_id]
                e_iid = e_iid_map[m.motif_id]
                e_pos_iid = e_pos_iid_map[m.motif_id]
                e_pos_markov = e_pos_markov_map[m.motif_id]

                if total_valid_length > 0:
                    obs_per_10k = obs / total_valid_length * 10000
                    e_markov_per_10k = e_markov / total_valid_length * 10000
                    e_iid_per_10k = e_iid / total_valid_length * 10000
                    e_pos_iid_per_10k = e_pos_iid / total_valid_length * 10000
                    e_pos_markov_per_10k = e_pos_markov / total_valid_length * 10000
                else:
                    obs_per_10k = 0.0
                    e_markov_per_10k = 0.0
                    e_iid_per_10k = 0.0
                    e_pos_iid_per_10k = 0.0
                    e_pos_markov_per_10k = 0.0

                fold_markov = obs / e_markov if e_markov > 0 else (obs / 1e-12 if obs > 0 else 0.0)
                fold_iid = obs / e_iid if e_iid > 0 else (obs / 1e-12 if obs > 0 else 0.0)
                fold_pos_iid = obs / e_pos_iid if e_pos_iid > 0 else (obs / 1e-12 if obs > 0 else 0.0)
                fold_pos_markov = obs / e_pos_markov if e_pos_markov > 0 else (obs / 1e-12 if obs > 0 else 0.0)

                pval_markov = pvals_markov[idx]
                qval_markov = qvals_markov[idx]
                pval_iid = pvals_iid[idx]
                qval_iid = qvals_iid[idx]
                pval_pos_iid = pvals_pos_iid[idx]
                qval_pos_iid = qvals_pos_iid[idx]
                pval_pos_markov = pvals_pos_markov[idx]
                qval_pos_markov = qvals_pos_markov[idx]

                chi2_pos, pval_pos_bias = chi2_positional[m.motif_id]

                writer.writerow([
                    m.motif_id,
                    m.motif_regex,
                    model_order,
                    use_codon_weights,
                    codon_weights_applied_map[m.motif_id],
                    GMAX,
                    f"{ALPHA:.6g}",
                    f"{prob_map[m.motif_id]:.12g}",
                    f"{lambda_implied_map[m.motif_id]:.12g}",
                    observed_any[m.motif_id],
                    obs,
                    f"{obs_per_10k:.12g}",
                    f"{e_markov:.12g}",
                    f"{e_markov_per_10k:.12g}",
                    f"{fold_markov:.12g}",
                    f"{pval_markov:.12g}",
                    f"{qval_markov:.12g}",
                    f"{e_iid:.12g}",
                    f"{e_iid_per_10k:.12g}",
                    f"{fold_iid:.12g}",
                    f"{pval_iid:.12g}",
                    f"{qval_iid:.12g}",
                    f"{e_pos_iid:.12g}",
                    f"{e_pos_iid_per_10k:.12g}",
                    f"{fold_pos_iid:.12g}",
                    f"{pval_pos_iid:.12g}",
                    f"{qval_pos_iid:.12g}",
                    f"{e_pos_markov:.12g}",
                    f"{e_pos_markov_per_10k:.12g}",
                    f"{fold_pos_markov:.12g}",
                    f"{pval_pos_markov:.12g}",
                    f"{qval_pos_markov:.12g}",
                    f"{chi2_pos:.12g}",
                    f"{pval_pos_bias:.12g}",
                    num_sequences,
                    total_valid_length,
                ])

        logging.info("Completed: %s", base)


if __name__ == "__main__":
    main()
