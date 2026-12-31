#!/usr/bin/env python3
"""Does the end of the C-terminal domain look like a coiled coil?

InterProScan predicts a coiled coil in the last 21 residues of one member of
the domain family. This script asks whether the other members agree.

A coiled coil is a helix with one hydrophobic side, so its hydrophobic
residues come back every 3.5 residues. For a window of 21 residues:

  1. Measure how strong that 3.5-residue rhythm is, on the Kyte-Doolittle
     hydrophobicity scale.
  2. Shuffle the same residues many times and measure again. The p-value is
     the share of shuffles with a rhythm at least as strong.

Shuffling keeps the composition, so a window cannot score well just because
it is hydrophobic. The first and the middle 21 residues of every member are
tested in the same way, for comparison.

A small p-value means a helix with one hydrophobic side is likely. It does
not prove a coiled coil.

Usage:
  coiled_coil.py [--fasta results/dark_cluster_1.faa]
  coiled_coil.py --self-test
"""
from __future__ import annotations

import argparse
import cmath
import math
import os
import random
import statistics
import sys

WINDOW = 21
PERIOD = 3.5
SEARCHED = "KAF0541196.1"      # the member that was run through InterProScan

KYTE_DOOLITTLE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
    "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
    "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
    "Y": -1.3, "V": 4.2,
}


def read_fasta(path):
    """[(name, sequence)]"""
    seqs = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                seqs.append([line[1:], ""])
            elif line:
                seqs[-1][1] += line.upper()
    return seqs


def rhythm(seq):
    """Fourier power of the hydrophobicity at a period of 3.5 residues."""
    values = [KYTE_DOOLITTLE[c] for c in seq if c in KYTE_DOOLITTLE]
    mean = statistics.fmean(values)
    turn = 2.0 * math.pi / PERIOD
    total = sum((v - mean) * cmath.exp(-1j * turn * i)
                for i, v in enumerate(values))
    return abs(total) ** 2 / len(values)


def p_value(seq, shuffles, seed=0):
    residues = [c for c in seq if c in KYTE_DOOLITTLE]
    observed = rhythm(residues)
    rng = random.Random(seed)
    as_strong = 0
    for _ in range(shuffles):
        rng.shuffle(residues)
        as_strong += rhythm(residues) >= observed
    return (as_strong + 1) / (shuffles + 1)


def windows(seq):
    middle = len(seq) // 2 - WINDOW // 2
    return {"last": seq[-WINDOW:], "middle": seq[middle:middle + WINDOW],
            "first": seq[:WINDOW]}


def self_test():
    print("self-test (invented sequences only):")
    ok_all = True

    def check(ok, text):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(f"  {'PASS' if ok else 'FAIL'}  {text}")

    coil = "LEELLKKLEELLKKLEELLKK"
    p = p_value(coil, 2000)
    check(p < 0.01, f"an ideal coiled coil is recognised (p = {p:.4f})")
    strand = "LKLKLKLKLKLKLKLKLKLKL"
    p = p_value(strand, 2000)
    check(p > 0.5, f"a residue-by-residue alternation is not (p = {p:.2f})")
    rng = random.Random(2)
    hits = 0
    for i in range(200):
        s = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(WINDOW))
        hits += p_value(s, 200, seed=i) < 0.05
    check(2 <= hits <= 20, f"random windows give p < 0.05 about 5% of the time "
                           f"({hits / 200:.1%})")
    w = windows("A" * 21 + "C" * 21 + "D" * 21)
    check(set(w["first"]) == {"A"} and set(w["middle"]) == {"C"}
          and set(w["last"]) == {"D"}, "the three windows are the right ones")

    print("\nself-test passed" if ok_all else "\nSELF-TEST FAILED")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", default="results/dark_cluster_1.faa")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    if not os.path.exists(args.fasta):
        sys.exit(f"missing {args.fasta} - run `make dark` first")

    seqs = read_fasta(args.fasta)
    print(f"{len(seqs)} members, windows of {WINDOW} residues\n")
    for name, seq in seqs:
        if SEARCHED in name:
            tail = seq[-WINDOW:]
            print(f"  the member searched with InterProScan, {SEARCHED}")
            print(f"  last {WINDOW} of its {len(seq)} residues: {tail}, "
                  f"p = {p_value(tail, 40000):.4f}\n")
            break
    print("  window    members with p < 0.05")
    for which in ("last", "middle", "first"):
        n = sum(p_value(windows(s)[which], 4000) < 0.05 for _, s in seqs)
        print(f"  {which:<8}  {n} of {len(seqs)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
