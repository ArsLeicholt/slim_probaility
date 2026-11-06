#!/usr/bin/env python3
"""Merge the DisProt regions of each DisProt entry into non-overlapping stretches.

The DisProt file lists a region once per annotation term, and different regions of one entry can overlap.
For every entry, the residues of all its regions are placed at their positions (pos=start-end, 1-based,
inclusive) and overlapping or adjacent regions are joined, so every annotated residue occurs once.
Identical merged sequences of different entries are then kept once. Regions without a usable position or
whose length does not match their position are kept unchanged and counted in the report.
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


def parse(header):
    fields = header[1:].split()
    entry = fields[0].split("|")[-1].rsplit("r", 1)[0]
    pos = next((f[4:] for f in fields if f.startswith("pos=")), None)
    if pos is None or "-" not in pos:
        return entry, None
    start, end = pos.split("-", 1)
    if not (start.isdigit() and end.isdigit()):
        return entry, None
    return entry, (int(start), int(end))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()
    residues = collections.defaultdict(dict)
    order = []
    unplaced = []
    n_in = res_in = conflicts = 0
    for header, seq in records(a.fasta):
        n_in += 1
        res_in += len(seq)
        seq = seq.upper()
        entry, iv = parse(header)
        if iv is None or iv[1] - iv[0] + 1 != len(seq):
            unplaced.append((header, seq))
            continue
        if entry not in residues:
            order.append(entry)
        site = residues[entry]
        for k, aa in enumerate(seq):
            p = iv[0] + k
            if p in site and site[p] != aa:
                conflicts += 1
            site.setdefault(p, aa)
    merged = []
    for entry in order:
        site = residues[entry]
        pos = sorted(site)
        start = prev = pos[0]
        for p in pos[1:] + [None]:
            if p is not None and p == prev + 1:
                prev = p
                continue
            merged.append((f">disprot|{entry} pos={start}-{prev} merged", "".join(site[q] for q in range(start, prev + 1))))
            if p is not None:
                start = prev = p
    merged.extend(unplaced)
    seen = set()
    kept = []
    for header, seq in merged:
        if seq in seen:
            continue
        seen.add(seq)
        kept.append((header, seq))
    with open(a.out, "w", encoding="utf-8") as fh:
        for header, seq in kept:
            fh.write(f"{header}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    lines = [
        f"input entries: {n_in}",
        f"input residues: {res_in}",
        f"DisProt entries with placed regions: {len(order)}",
        f"regions kept unchanged (no position or length mismatch): {len(unplaced)}",
        f"positions with conflicting residues between regions (first residue kept): {conflicts}",
        f"merged stretches: {len(merged)}",
        f"output sequences after removing identical stretches: {len(kept)}",
        f"output residues: {sum(len(s) for _, s in kept)}",
    ]
    with open(a.report, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
