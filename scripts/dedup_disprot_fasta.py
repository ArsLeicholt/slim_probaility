#!/usr/bin/env python3
"""Remove repeated sequences from the DisProt region FASTA.

The DisProt file lists a region once per annotation term, so the same region sequence can appear many
times. The first entry of every distinct sequence (file order) is kept. The report gives the counts before
and after, and the overlap that remains between different regions of the same DisProt entry.
"""
import argparse
import collections


def records(path):
    header, parts = None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)
                header, parts = line, []
            else:
                parts.append(line)
    if header is not None:
        yield header, "".join(parts)


def region(header):
    fields = header[1:].split()
    entry = fields[0].split("|")[-1].rsplit("r", 1)[0]
    pos = next((f[4:] for f in fields if f.startswith("pos=")), None)
    if pos is None:
        return entry, None
    start, end = pos.split("-")
    return entry, (int(start), int(end))


def union_length(intervals):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s + 1
    return total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()
    copies = collections.Counter()
    kept = []
    n_in = res_in = 0
    regions_in = set()
    for header, seq in records(a.fasta):
        n_in += 1
        res_in += len(seq)
        regions_in.add(region(header))
        key = seq.upper()
        copies[key] += 1
        if copies[key] == 1:
            kept.append((header, seq))
    with open(a.out, "w", encoding="utf-8") as fh:
        for header, seq in kept:
            fh.write(f"{header}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    by_entry = collections.defaultdict(list)
    for header, seq in kept:
        entry, iv = region(header)
        if iv is not None:
            by_entry[entry].append(iv)
    covered = sum(e - s + 1 for ivs in by_entry.values() for s, e in ivs)
    union = sum(union_length(ivs) for ivs in by_entry.values())
    hist = collections.Counter(copies.values())
    lines = [
        f"input entries: {n_in}",
        f"input residues: {res_in}",
        f"distinct (entry, position) regions in input: {len(regions_in)}",
        f"output sequences (distinct sequences): {len(kept)}",
        f"output residues: {sum(len(s) for _, s in kept)}",
        f"entries removed: {n_in - len(kept)}",
        "copies per distinct sequence (copies: sequences): "
        + ", ".join(f"{k}: {hist[k]}" for k in sorted(hist)),
        f"output: DisProt entries: {len(by_entry)}; residues in kept regions by position: {covered}; "
        f"residues in the union of kept regions per entry: {union}; "
        f"residues in overlapping parts counted more than once: {covered - union}",
    ]
    with open(a.report, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
