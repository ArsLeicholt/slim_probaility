#!/usr/bin/env python3
"""Motif files from the cleaned bait table (one row per bait; bait_clan, subclass_consensus, MoMap name)."""
import argparse
import csv
import itertools
import os
import re
from collections import OrderedDict

import openpyxl

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
TOKEN = re.compile(r"\[[A-Z]+\]|[A-Z.]")


def positions(pattern):
    tokens = TOKEN.findall(pattern)
    if "".join(tokens) != pattern:
        raise SystemExit(f"unsupported regex: {pattern!r}")
    return [set(ALPHABET) if t == "." else set(t.strip("[]")) for t in tokens]


def contained(a, b):
    pa, pb = positions(a), positions(b)
    return len(pa) == len(pb) and all(x <= y for x, y in zip(pa, pb))


def reduce_alternation(regex):
    alts = regex.split("|")
    kept = [a for a in alts if not any(a != b and contained(a, b) for b in alts)]
    if len(kept) != 1:
        raise SystemExit(f"alternation is not reducible to one pattern: {regex!r}")
    return kept[0]


def label(regex):
    return regex.replace(".", "x")


def write_tsv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def write_motifs(path, ids):
    with open(path, "w", encoding="utf-8") as fh:
        for regex in ids:
            fh.write(f">{label(regex)}\n{regex}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    ws = openpyxl.load_workbook(args.table, read_only=True, data_only=True).worksheets[0]
    rows = list(ws.iter_rows(values_only=True))
    header = [str(h).strip() for h in rows[0]]
    baits = [{h: str(v).strip() for h, v in zip(header, r)} for r in rows[1:] if any(v is not None for v in r)]
    for b in baits:
        b["regex"] = reduce_alternation(b["subclass_consensus"].upper())
        b["ashi"] = reduce_alternation(b["ASHI_regex"].upper())
    consensus = list(OrderedDict.fromkeys(b["regex"] for b in baits))
    ashi = list(OrderedDict.fromkeys(b["ashi"] for b in baits))
    os.makedirs(args.outdir, exist_ok=True)
    write_motifs(os.path.join(args.outdir, "motifs_consensus.txt"), consensus)
    write_motifs(os.path.join(args.outdir, "motifs_ashi.txt"), ashi)
    pairs = {
        "groups_clan.tsv": [(b["bait_clan"], label(b["regex"])) for b in baits],
        "groups_momap.tsv": [(b["recognition_subclass_MoMap"], label(b["regex"])) for b in baits],
        "groups_clan_ashi.tsv": [(b["bait_clan"], label(b["ashi"])) for b in baits],
        "groups_clan_no2mer.tsv": [(b["bait_clan"], label(b["regex"])) for b in baits
                                   if len(positions(b["regex"])) > 2],
    }
    for name, items in pairs.items():
        write_tsv(os.path.join(args.outdir, name), ["group", "motif_id"], OrderedDict.fromkeys(items))
    write_tsv(os.path.join(args.outdir, "bait_motif_table.tsv"),
              ["bait_id", "bait_accession", "bait_gene_name", "bait_domain", "bait_clan", "recognition_subclass",
               "recognition_subclass_MoMap", "ASHI_regex", "subclass_consensus", "regex_tested", "motif_id"],
              [[b[k] for k in ("bait_id", "bait_accession", "bait_gene_name", "bait_domain", "bait_clan",
                               "recognition_subclass", "recognition_subclass_MoMap", "ASHI_regex",
                               "subclass_consensus", "regex", )] + [label(b["regex"])] for b in baits])
    annotation = []
    for regex in consensus:
        sel = [b for b in baits if b["regex"] == regex]
        annotation.append([label(regex), regex, len(positions(regex)), len(sel),
                           "; ".join(OrderedDict.fromkeys(b["bait_clan"] for b in sel)),
                           " | ".join(OrderedDict.fromkeys(b["recognition_subclass_MoMap"] for b in sel)),
                           " | ".join(OrderedDict.fromkeys(b["bait_domain"] for b in sel)),
                           "; ".join(b["bait_id"] for b in sel)])
    write_tsv(os.path.join(args.outdir, "motif_annotation.tsv"),
              ["motif_id", "motif_regex", "motif_length", "n_baits", "clans", "momap_names", "domains", "baits"],
              annotation)
    groups = {n: len({g for g, _ in p}) for n, p in pairs.items()}
    print(f"{len(baits)} baits, {len(consensus)} consensus regexes, {len(ashi)} ASHI regexes, groups {groups}")
    for r in itertools.chain(consensus, ashi):
        positions(r)


if __name__ == "__main__":
    main()
