#!/usr/bin/env python3
import argparse
import csv
import os
import re
from collections import OrderedDict

import openpyxl

ACCESSION = re.compile(r"(?<![A-Z0-9])([OPQ][0-9][A-Z0-9]{3}[0-9](?:-\d+)?|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}(?:-\d+)?)(?![A-Z0-9])")


def motif_label(regex):
    return regex.replace(".", "x")


def pfam_family(name):
    return re.sub(r"_\d+$", "", name.strip())


def domain_type(domain):
    names = [n.strip() for n in domain.split(";") if n.strip()]
    families = {pfam_family(n) for n in names}
    if len(families) == 1:
        return families.pop()
    return "; ".join(names)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True, help="bait table (xlsx) with bait, domain, pfam_accession, motif_regex")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    ws = openpyxl.load_workbook(args.table, read_only=True, data_only=True).worksheets[0]
    rows = [r for r in ws.iter_rows(values_only=True)]
    header = [str(h).strip() for h in rows[0]]
    need = ["bait", "domain", "pfam_accession", "motif_regex"]
    idx = {h: header.index(h) for h in need}
    baits = []
    for r in rows[1:]:
        if r is None or all(v is None for v in r):
            continue
        rec = {h: ("" if r[idx[h]] is None else str(r[idx[h]]).strip()) for h in need}
        if not rec["bait"] or not rec["motif_regex"]:
            continue
        rec["motif_regex"] = rec["motif_regex"].upper().replace(" ", "")
        rec["motif_id"] = motif_label(rec["motif_regex"])
        rec["domain_type"] = domain_type(rec["domain"])
        m = ACCESSION.search(rec["bait"])
        rec["uniprot_accession"] = m.group(1) if m else ""
        baits.append(rec)

    motifs = OrderedDict()
    for rec in baits:
        motifs.setdefault(rec["motif_id"], {"regex": rec["motif_regex"], "baits": [], "domains": [], "types": []})
        entry = motifs[rec["motif_id"]]
        entry["baits"].append(rec["bait"])
        if rec["domain"] not in entry["domains"]:
            entry["domains"].append(rec["domain"])
        if rec["domain_type"] not in entry["types"]:
            entry["types"].append(rec["domain_type"])

    groups = OrderedDict()
    for rec in baits:
        groups.setdefault(rec["domain_type"], [])
        if rec["motif_id"] not in groups[rec["domain_type"]]:
            groups[rec["domain_type"]].append(rec["motif_id"])

    os.makedirs(args.outdir, exist_ok=True)
    with open(os.path.join(args.outdir, "motifs.txt"), "w", encoding="utf-8") as fh:
        for motif_id, entry in motifs.items():
            fh.write(f">{motif_id}\n{entry['regex']}\n")
    with open(os.path.join(args.outdir, "motif_groups.tsv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["group", "motif_id"])
        for group, ids in groups.items():
            for motif_id in ids:
                w.writerow([group, motif_id])
    with open(os.path.join(args.outdir, "bait_motif_table.tsv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["bait", "uniprot_accession", "domain", "pfam_accession", "domain_type", "motif_regex", "motif_id"])
        for rec in baits:
            w.writerow([rec["bait"], rec["uniprot_accession"], rec["domain"], rec["pfam_accession"],
                        rec["domain_type"], rec["motif_regex"], rec["motif_id"]])
    with open(os.path.join(args.outdir, "motif_annotation.tsv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["motif_id", "motif_regex", "motif_length", "n_baits", "domain_types", "domains", "baits"])
        for motif_id, entry in motifs.items():
            length = len(re.findall(r"\[[A-Z]+\]|[A-Z.]", entry["regex"]))
            w.writerow([motif_id, entry["regex"], length, len(entry["baits"]), "; ".join(entry["types"]),
                        " | ".join(entry["domains"]), "; ".join(entry["baits"])])
    print(f"{len(baits)} baits, {len(motifs)} unique motifs, {len(groups)} domain types")


if __name__ == "__main__":
    main()
