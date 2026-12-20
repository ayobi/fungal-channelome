#!/usr/bin/env python3
"""Collapse domain hits into per-protein architectures and a species matrix.

Outputs:
  proteins.tsv    one row per protein with a channel/pump domain, with its
                  architecture call and the domain evidence behind it
  matrix.tsv      species x architecture counts, joined to the manifest so the
                  electrophysiology status sits next to the parts list
  summary.txt     the headline comparison, printed in plain language

Usage:
  summarize.py --hits work/hits.tsv --manifest config/species_manifest.tsv \
      --out-dir results
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from architecture import classify, is_pore_forming  # noqa: E402


def read_manifest(path):
    rows = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            p = [c.strip() for c in line.rstrip("\n").split("\t")]
            if len(p) < 6:
                continue
            rows[p[0]] = {
                "strain": p[1],
                "clade": p[2],
                "lifestyle": p[3],
                "septation": p[4],
                "ephys_status": p[5],
                "ephys_reference": p[6] if len(p) > 6 else "",
                "notes": p[8] if len(p) > 8 else "",
            }
    return rows


def match_species(scanned, manifest):
    """Proteome filenames rarely match manifest species exactly; match loosely."""
    if scanned in manifest:
        return scanned
    norm = scanned.lower().replace("_", " ")
    for name in manifest:
        if name.lower() == norm:
            return name
    # genus + species prefix match
    toks = norm.split()
    if len(toks) >= 2:
        prefix = " ".join(toks[:2])
        for name in manifest:
            if name.lower().startswith(prefix):
                return name
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", required=True)
    ap.add_argument("--manifest", default="config/species_manifest.tsv")
    ap.add_argument("--out-dir", default="results")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    manifest = read_manifest(args.manifest)

    per_protein = defaultdict(list)
    with open(args.hits) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            per_protein[(row["species"], row["protein"])].append(
                {
                    "family": row["family"],
                    "env_from": int(row["env_from"]),
                    "env_to": int(row["env_to"]),
                    "bitscore": float(row["bitscore"]),
                    "criterion": row["criterion"],
                }
            )

    prot_path = os.path.join(args.out_dir, "proteins.tsv")
    arch_counts = defaultdict(Counter)
    unmatched = set()
    with open(prot_path, "w") as out:
        out.write("species\tprotein\tarchitecture\tpore_forming\tevidence\tcriterion\n")
        for (species, protein), domains in sorted(per_protein.items()):
            label, evidence = classify(domains)
            crit = "gathering" if all(d["criterion"] == "gathering" for d in domains) else "mixed"
            out.write(
                f"{species}\t{protein}\t{label}\t{int(is_pore_forming(label))}\t{evidence}\t{crit}\n"
            )
            arch_counts[species][label] += 1

    all_arch = sorted({a for c in arch_counts.values() for a in c})
    matrix_path = os.path.join(args.out_dir, "matrix.tsv")
    with open(matrix_path, "w") as out:
        header = [
            "species",
            "clade",
            "lifestyle",
            "septation",
            "ephys_status",
            "n_pore_proteins",
        ] + all_arch
        out.write("\t".join(header) + "\n")
        for species in sorted(arch_counts):
            key = match_species(species, manifest)
            if key is None:
                unmatched.add(species)
            m = manifest.get(key, {})
            counts = arch_counts[species]
            n_pore = sum(v for a, v in counts.items() if is_pore_forming(a))
            row = [
                species,
                m.get("clade", "?"),
                m.get("lifestyle", "?"),
                m.get("septation", "?"),
                m.get("ephys_status", "?"),
                str(n_pore),
            ] + [str(counts.get(a, 0)) for a in all_arch]
            out.write("\t".join(row) + "\n")

    # Headline comparison
    by_status = defaultdict(list)
    for species, counts in arch_counts.items():
        key = match_species(species, manifest)
        status = manifest.get(key, {}).get("ephys_status", "unknown")
        n_pore = sum(v for a, v in counts.items() if is_pore_forming(a))
        by_status[status].append((species, n_pore))

    lines = ["Candidate pore-forming proteins per species, grouped by what has",
             "actually been measured electrically.", ""]
    for status in sorted(by_status):
        entries = sorted(by_status[status], key=lambda t: -t[1])
        vals = [n for _, n in entries]
        mean = sum(vals) / len(vals)
        lines.append(f"[{status}]  n={len(vals)}  mean={mean:.1f}  range={min(vals)}-{max(vals)}")
        for species, n in entries:
            lines.append(f"    {n:4d}  {species}")
        lines.append("")

    yeast = next(
        (n for s, n in [(s, sum(v for a, v in c.items() if is_pore_forming(a)))
                        for s, c in arch_counts.items()]
         if s.lower().startswith("saccharomyces")),
        None,
    )
    if yeast is not None:
        lines += [
            f"Saccharomyces cerevisiae baseline: {yeast} candidate pore proteins.",
            "Prole & Taylor (2012) found three characterised cation channels in yeast",
            "(TOK1, Cch1, TrpY1). A profile scan counts candidates, not characterised",
            "channels, so expect a larger number here; what matters is the ratio",
            "between species, not the absolute count.",
            "",
        ]
    lines += [
        "CAVEATS, which belong in any figure legend:",
        "  1. Domain presence is a candidate, not a characterised channel.",
        "  2. Absence may be missing annotation, not missing biology. Check BUSCO",
        "     completeness before claiming a species lacks a family - AMF genomes in",
        "     particular vary a lot in gene-model quality.",
        "  3. Proxy species are marked in the manifest. O. olearius is not the",
        "     O. nidiformis that was recorded; Pholiota microspora is not",
        "     P. brunnescens; Mucor lusitanicus is not M. mucedo.",
    ]
    summary_path = os.path.join(args.out_dir, "summary.txt")
    with open(summary_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))

    if unmatched:
        print(
            "\n[summarize] WARNING: no manifest entry matched these scanned names, so "
            "their clade/ephys columns are '?': " + ", ".join(sorted(unmatched)),
            file=sys.stderr,
        )
    print(
        f"\n[summarize] wrote {prot_path}, {matrix_path}, {summary_path}", file=sys.stderr
    )


if __name__ == "__main__":
    main()
