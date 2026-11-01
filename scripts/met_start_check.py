#!/usr/bin/env python3
"""Number of clan sites that start at residue 1 in the de novo and random sets."""
import csv
import re
import sys

clans = {}
with open(sys.argv[1], newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        clans.setdefault(r["bait_clan"], set()).add(r["regex_tested"])
for ds in ("aubel_dn", "aubel_r"):
    seqs = [l.strip() for l in open(f"{sys.argv[2]}/{ds}.fasta") if not l.startswith(">")]
    print(ds, len(seqs), "start with M:", sum(s.startswith("M") for s in seqs))
    for name, ex in (("FERM_M", set()), ("WW", set()), ("Ubiquitin", set()), ("SH3", set()), ("PDZ-like", set()),
                     ("PKinase", set()), ("PKinase_no2mer", {"WL", "[ILPV]W"}), ("PH", set())):
        base = name.split("_no2mer")[0]
        rx = re.compile("(?=(?:" + "|".join(sorted(clans[base] - ex)) + "))")
        total = at1 = 0
        for s in seqs:
            for m in rx.finditer(s):
                total += 1
                at1 += m.start() == 0
        print(f"  {name}: sites {total}, at residue 1 {at1}")
