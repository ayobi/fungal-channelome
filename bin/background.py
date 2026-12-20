#!/usr/bin/env python3
"""Correct the channel counts for genome-wide gene-family expansion.

The control. A species can look channel-rich because its entire gene
complement is expanded, not because anything happened to channels. Scanning a
matched set of ancient, unrelated families through the same pipeline gives a
background rate; the ratio of the two cancels proteome inflation AND
genome-wide expansion at once.

  expansion index = (channel proteins per 1k) / (control proteins per 1k)

expressed relative to the median index across all species. An index near 1.0
means a species' channels track its background - no channel-specific signal,
whatever the raw count. An index well above 1.0 means channels are expanded
beyond what the rest of that genome is doing, which is the only version of
this result worth writing up.

Usage:
  background.py --channel-hits work/hits.tsv --control-hits work/control_hits.tsv \
      [--proteins results/proteins.tsv] [--out results/expansion.tsv]

--proteins restricts the channel side to pore-forming candidates (recommended,
and what the rest of the pipeline reports). Without it, every channel-config
family counts, pumps and accessory domains included.
"""
from __future__ import annotations

import argparse
import csv
import os
import statistics
import sys
from collections import defaultdict


def distinct_proteins(hits_path, keep=None):
    """species -> number of distinct proteins hit (optionally restricted)."""
    per = defaultdict(set)
    with open(hits_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sp, p = row["species"], row["protein"]
            if keep is not None and (sp, p) not in keep:
                continue
            per[sp].add(p)
    return {s: len(v) for s, v in per.items()}


def read_sizes(path):
    sizes = {}
    if not os.path.exists(path):
        return sizes
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = "n_proteins" if "n_proteins" in row else None
            if key:
                sizes[row["species"]] = int(row[key])
    return sizes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--channel-hits", default="work/hits.tsv")
    ap.add_argument("--control-hits", default="work/control_hits.tsv")
    ap.add_argument("--proteins", default="results/proteins.tsv")
    ap.add_argument("--sizes", default="work/hits.tsv.proteome_sizes.tsv")
    ap.add_argument("--out", default="results/expansion.tsv")
    args = ap.parse_args()

    for p in (args.channel_hits, args.control_hits):
        if not os.path.exists(p):
            sys.exit(f"missing {p} - run `make control` first")

    keep = None
    if os.path.exists(args.proteins):
        keep = set()
        with open(args.proteins) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["pore_forming"] == "1":
                    keep.add((row["species"], row["protein"]))
        print(f"[background] restricting channel side to {len(keep)} pore candidates",
              file=sys.stderr)

    chan = distinct_proteins(args.channel_hits, keep)
    ctrl = distinct_proteins(args.control_hits)
    sizes = read_sizes(args.sizes)

    rows = []
    for species in sorted(set(chan) | set(ctrl)):
        n = sizes.get(species)
        c, k = chan.get(species, 0), ctrl.get(species, 0)
        if not n or not k:
            print(f"[skip] {species}: missing proteome size or control hits", file=sys.stderr)
            continue
        c_rate, k_rate = 1000.0 * c / n, 1000.0 * k / n
        rows.append({
            "species": species, "n_proteins": n,
            "channel": c, "control": k,
            "channel_per_1k": c_rate, "control_per_1k": k_rate,
            "index_raw": c_rate / k_rate,
        })
    if not rows:
        sys.exit("nothing to compare")

    med = statistics.median(r["index_raw"] for r in rows)
    for r in rows:
        r["expansion_index"] = r["index_raw"] / med
    rows.sort(key=lambda r: -r["expansion_index"])

    cols = ["species", "n_proteins", "channel", "control",
            "channel_per_1k", "control_per_1k", "expansion_index"]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(
                f"{r[c]:.3f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")

    w = max(len(r["species"]) for r in rows)
    print(f"\n{'species':<{w}}  {'chan':>5} {'ctrl':>6} {'ch/1k':>7} {'ct/1k':>7} {'index':>7}")
    print("-" * (w + 38))
    for r in rows:
        print(f"{r['species']:<{w}}  {r['channel']:>5} {r['control']:>6} "
              f"{r['channel_per_1k']:>7.2f} {r['control_per_1k']:>7.2f} "
              f"{r['expansion_index']:>7.2f}")
    print()
    print("expansion_index = (channel per 1k / control per 1k), divided by the")
    print("median of that ratio across these species.")
    print("  ~1.0  channels track the rest of the genome. No channel-specific")
    print("        signal, however large the raw count.")
    print("  >1.5  channels expanded beyond background - the real claim.")
    print("  <0.7  channels depleted relative to background.")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
