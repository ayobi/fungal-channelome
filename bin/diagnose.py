#!/usr/bin/env python3
"""Audit the pore counts for proteome inflation and fragmented gene models.

A raw count of pore candidates is not comparable across species with very
different proteome sizes and annotation quality. Two artifacts in particular
can manufacture a big number:

  1. Proteome inflation - more predicted proteins, so more of everything.
     Caught by normalising per 1000 proteins.

  2. Fragmented gene models - one real four-repeat Cch1 split across four
     gene models shows up as FOUR separate "single 6TM" pore candidates
     instead of one Cav-fold channel. This is the dangerous one, because it
     inflates the count AND shifts composition toward single-domain calls.
     Caught by two signatures together: a high share of single-6TM calls, and
     short median length for those calls. A real tetramerising Kv subunit runs
     several hundred residues; a fragment is much shorter than its neighbours.

Neither test proves anything on its own. Together they tell you whether a
headline number deserves a closer look before it goes in a figure.

Usage:
  diagnose.py --proteins results/proteins.tsv --proteomes work/proteomes \
      [--hits work/hits.tsv] [--out results/diagnosis.tsv]
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import os
import statistics
import sys
from collections import Counter, defaultdict


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def species_from_filename(path):
    base = os.path.basename(path)
    for ext in (".faa.gz", ".fa.gz", ".fasta.gz", ".faa", ".fa", ".fasta"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    return base.replace("_", " ")


def read_lengths(proteome_dir):
    """species -> {protein_id: length}. Streams; never holds a sequence."""
    lengths = {}
    files = []
    for pat in ("*.faa", "*.faa.gz", "*.fa", "*.fa.gz", "*.fasta", "*.fasta.gz"):
        files.extend(glob.glob(os.path.join(proteome_dir, pat)))
    for path in sorted(set(files)):
        species = species_from_filename(path)
        per = {}
        pid, n = None, 0
        with open_maybe_gz(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    if pid is not None:
                        per[pid] = n
                    pid = line[1:].split()[0]
                    n = 0
                else:
                    n += len(line.strip())
            if pid is not None:
                per[pid] = n
        lengths[species] = per
    return lengths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteins", default="results/proteins.tsv")
    ap.add_argument("--proteomes", default="work/proteomes")
    ap.add_argument("--out", default="results/diagnosis.tsv")
    args = ap.parse_args()

    lengths = read_lengths(args.proteomes)
    if not lengths:
        sys.exit(f"no proteome FASTA found in {args.proteomes}")

    pore_rows = defaultdict(list)       # species -> [(protein, architecture)]
    arch_counts = defaultdict(Counter)
    with open(args.proteins) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["pore_forming"] != "1":
                continue
            pore_rows[row["species"]].append((row["protein"], row["architecture"]))
            arch_counts[row["species"]][row["architecture"]] += 1

    out_rows = []
    for species in sorted(pore_rows):
        per_len = lengths.get(species, {})
        n_proteins = len(per_len)
        entries = pore_rows[species]
        n_pore = len(entries)

        single = [p for p, a in entries if a.startswith("single 6TM")]
        multi = [p for p, a in entries
                 if "Cch1" in a or a.startswith("two 6TM") or a.startswith("tandem pore")]

        single_len = [per_len[p] for p in single if p in per_len]
        all_len = [l for l in per_len.values() if l > 0]

        med_single = statistics.median(single_len) if single_len else 0
        med_all = statistics.median(all_len) if all_len else 0

        pct_single = 100.0 * len(single) / n_pore if n_pore else 0.0
        per_1k = 1000.0 * n_pore / n_proteins if n_proteins else 0.0

        # Fragmentation signature: mostly single-domain calls AND those calls
        # are short relative to the proteome's own median.
        short = med_all > 0 and med_single > 0 and (med_single / med_all) < 0.8
        flag = "FRAGMENTATION?" if (pct_single >= 60 and short) else ""
        if pct_single >= 75 and not multi:
            flag = "FRAGMENTATION? (no multi-repeat calls at all)"

        out_rows.append({
            "species": species,
            "n_proteins": n_proteins,
            "n_pore": n_pore,
            "pore_per_1k": f"{per_1k:.2f}",
            "n_single_6TM": len(single),
            "pct_single_6TM": f"{pct_single:.0f}",
            "n_multi_repeat": len(multi),
            "median_len_single": int(med_single),
            "median_len_proteome": int(med_all),
            "len_ratio": f"{(med_single / med_all):.2f}" if med_all else "-",
            "flag": flag,
        })

    cols = list(out_rows[0].keys())
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    # Console view, sorted by normalised rate
    out_rows.sort(key=lambda r: -float(r["pore_per_1k"]))
    w = max(len(r["species"]) for r in out_rows)
    print(f"{'species':<{w}}  {'prot':>6} {'pore':>5} {'per1k':>6} "
          f"{'%1x6TM':>7} {'multi':>6} {'len1x':>6} {'lenAll':>7} {'ratio':>6}  flag")
    print("-" * (w + 66))
    for r in out_rows:
        print(f"{r['species']:<{w}}  {r['n_proteins']:>6} {r['n_pore']:>5} "
              f"{r['pore_per_1k']:>6} {r['pct_single_6TM']:>7} {r['n_multi_repeat']:>6} "
              f"{r['median_len_single']:>6} {r['median_len_proteome']:>7} "
              f"{r['len_ratio']:>6}  {r['flag']}")

    print()
    print("Reading this table:")
    print("  per1k   - pore candidates per 1000 predicted proteins. Compare THIS,")
    print("            not the raw count, across species.")
    print("  %1x6TM  - share of pore candidates called as a lone 6TM domain.")
    print("  multi   - Cch1-like, two-repeat and tandem-pore calls. A genome with")
    print("            a real channel complement should have some.")
    print("  ratio   - median length of the single-6TM candidates over the median")
    print("            protein length of that proteome. Well under 1 means those")
    print("            candidates are short for their own genome, which is what")
    print("            fragmented models look like.")
    print()
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
