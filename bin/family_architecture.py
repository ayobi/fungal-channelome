#!/usr/bin/env python3
"""How the proteins of the radiated channel family are built.

`make dark` cuts out every stretch of 60 or more residues that no Pfam model
covers. In this family those stretches lie before the channel domain, after
it, or both. This script counts, for each species, how many members have

  a long N-terminal region   from residue 1, at least 500 residues
  a C-terminal region        up to the last residue

and then asks whether the long N-terminal regions of the different species
are the same thing:

  1. Do those of the two Gigaspora species fall into the same sequence
     clusters (30% identity)?
  2. Does a profile built from the G. margarita regions find those of the
     other species?
  3. In each whole Gigaspora proteome, how many proteins have the region
     together with a channel domain, and how many have it without one?

This matters because a region that is joined to the channel in one genome
only could be two neighbouring genes merged by mistake. The same join in
several genomes that were annotated independently is hard to explain that way.

Part 3 needs the proteomes and is skipped if they are not there.

Usage:
  family_architecture.py [--regions results/dark_regions.tsv]
                         [--clusters results/dark_clusters.tsv]
                         [--segments results/dark_segments.faa]
                         [--proteins results/proteins.tsv]
                         [--proteome-dir work/proteomes]
                         [--out results/family_architecture.tsv]
  family_architecture.py --self-test
"""
from __future__ import annotations

import argparse
import csv
import os
import random
import statistics
import sys
import tempfile
from collections import Counter, defaultdict

LONG = 500              # residues; shorter N-terminal regions are counted apart
MARGARITA = "Gigaspora_margarita"
ROSEA = "Gigaspora_rosea"
EVALUE = 1e-10
COVERED = 0.5           # a hit must span at least this much of the profile


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path):
    """{name up to the first space: sequence}"""
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def family_members(regions, clusters):
    """One record per protein of the largest subfamily in the regions table."""
    sizes = Counter(r["subfamily"] for r in regions if r["role"] == "test")
    family = sizes.most_common(1)[0][0]
    members = {}
    for r in regions:
        if r["subfamily"] == family:
            members[(r["species"], r["protein"])] = {
                "species": r["species"], "protein": r["protein"],
                "length": int(r["length"]), "annotated": int(r["annotated"]),
                "n_term": 0, "c_term": 0, "n_cluster": "", "n_segment": "",
                "c_cluster": "", "c_segment": ""}
    for r in clusters:
        m = members.get((r["species"], r["protein"]))
        if m is None or r["subfamily"] != family:
            continue
        start, end = int(r["seg_from"]), int(r["seg_to"])
        if start == 1:
            m.update(n_term=end, n_cluster=r["cluster"], n_segment=r["segment"])
        elif end == m["length"]:
            m.update(c_term=end - start + 1, c_cluster=r["cluster"],
                     c_segment=r["segment"])
    return family, list(members.values())


def build_profile(seqs, name):
    """Profile HMM from unaligned sequences: align to one, rebuild, repeat."""
    import pyhmmer
    abc = pyhmmer.easel.Alphabet.amino()
    builder = pyhmmer.plan7.Builder(abc)
    background = pyhmmer.plan7.Background(abc)
    seqs = [pyhmmer.easel.TextSequence(name=b"s%d" % i, sequence=s).digitize(abc)
            for i, s in enumerate(seqs)]
    middle = statistics.median(len(s) for s in seqs)
    hmm, _, _ = builder.build(min(seqs, key=lambda s: abs(len(s) - middle)),
                              background)
    for _ in range(2):
        msa = pyhmmer.hmmer.hmmalign(hmm, seqs).digitize(abc)
        msa.name = name
        hmm, _, _ = builder.build_msa(msa, background)
    return hmm


def search(hmm, named_seqs, n_searched=None):
    """Names of the sequences that match most of the profile."""
    import pyhmmer
    from compat import as_str
    abc = pyhmmer.easel.Alphabet.amino()
    block = [pyhmmer.easel.TextSequence(name=n.encode(), sequence=s).digitize(abc)
             for n, s in named_seqs.items()]
    extra = {"Z": n_searched} if n_searched else {}
    found = set()
    for hits in pyhmmer.hmmsearch([hmm], block, **extra):
        for hit in hits:
            if hit.evalue >= EVALUE:
                continue
            # a long region can match in several pieces, so add them up
            columns = set()
            for d in hit.domains:
                if d.i_evalue < 0.001:
                    columns.update(range(d.alignment.hmm_from,
                                         d.alignment.hmm_to + 1))
            if len(columns) >= COVERED * hmm.M:
                found.add(as_str(hit.name))
    return found


def report_counts(members):
    print(f"  {'':<26}{'members':>8}{'long N-terminal region':>25}"
          f"{'C-terminal region':>20}{'both':>7}")
    for sp in sorted({m["species"] for m in members},
                     key=lambda s: -sum(m["species"] == s for m in members)):
        rows = [m for m in members if m["species"] == sp]
        long_n = [m for m in rows if m["n_term"] >= LONG]
        both = sum(m["c_term"] > 0 for m in long_n)
        c = sum(m["c_term"] > 0 for m in rows)
        share = f"{len(long_n)} ({len(long_n) / len(rows):.0%})"
        print(f"  {sp.replace('_', ' '):<26}{len(rows):>8}{share:>25}"
              f"{c:>20}{both:>7}")
    print()
    for sp in (MARGARITA, ROSEA):
        rows = [m for m in members if m["species"] == sp]
        with_n = [m for m in rows if m["n_term"] >= LONG]
        without = [m for m in rows if m["n_term"] < LONG]
        if not with_n or not without:
            continue
        lens = [m["n_term"] for m in with_n]
        print(f"  {sp.replace('_', ' ')}: the region has a median of "
              f"{statistics.median(lens):g} residues ({min(lens)} to "
              f"{max(lens)}).")
        print(f"    Median protein length is "
              f"{statistics.median(m['length'] for m in with_n):g} with it "
              f"and {statistics.median(m['length'] for m in without):g} "
              f"without it.")


def report_same_region(members, segments):
    long_n = [m for m in members if m["n_term"] >= LONG]
    by_cluster = defaultdict(Counter)
    for m in long_n:
        by_cluster[m["n_cluster"]][m["species"]] += 1
    shared = [c for c in by_cluster.values() if c[MARGARITA] and c[ROSEA]]
    print("\n1. Sequence clusters\n")
    for sp in (MARGARITA, ROSEA):
        total = sum(m["species"] == sp for m in long_n)
        print(f"  {sum(c[sp] for c in shared)} of the {total} "
              f"{sp.replace('_', ' ')} regions are in the {len(shared)} "
              f"clusters that hold both species")

    print("\n2. Profile from Gigaspora margarita against the other species\n")
    have = defaultdict(dict)
    for m in long_n:
        if m["n_segment"] in segments:
            have[m["species"]][m["n_segment"]] = segments[m["n_segment"]]
    if len(have[MARGARITA]) < 5 or not have[ROSEA]:
        print("  not enough sequences to test")
        return None
    hmm = build_profile(list(have[MARGARITA].values()), b"n_terminal_region")
    print(f"  built from {len(have[MARGARITA])} regions, {hmm.M} columns")
    print(f"  a hit needs E < {EVALUE:g} and at least half of the profile\n")
    for sp in sorted(have, key=lambda sp: -len(have[sp])):
        if sp != MARGARITA:
            print(f"  finds {len(search(hmm, have[sp]))} of {len(have[sp])} "
                  f"{sp.replace('_', ' ')} regions")
    return build_profile([s for sp in (MARGARITA, ROSEA)
                          for s in have[sp].values()], b"n_terminal_region")


def report_proteomes(hmm, proteome_dir, channel):
    print("\n3. The region in the whole proteomes\n")
    print(f"  {'':<26}{'proteins with it':>18}{'with a channel domain':>24}"
          f"{'without':>10}")
    for sp in (MARGARITA, ROSEA):
        path = os.path.join(proteome_dir, f"{sp}.faa")
        if not os.path.exists(path):
            print(f"  {sp.replace('_', ' '):<26}  no proteome at {path}")
            continue
        proteome = read_fasta(path)
        found = search(hmm, proteome, len(proteome))
        joined = found & channel[sp]
        print(f"  {sp.replace('_', ' '):<26}{len(found):>18}{len(joined):>24}"
              f"{len(found - joined):>10}")


# ---------------------------------------------------------------- self-test

def self_test():
    print("self-test (an invented family, no sequence data):")
    ok_all = True

    def check(ok, text):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(f"  {'PASS' if ok else 'FAIL'}  {text}")

    rng = random.Random(4)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    ancestor = [rng.choice(aa) for _ in range(600)]

    def copy():
        return "".join(c if rng.random() < 0.6 else rng.choice(aa)
                       for c in ancestor)

    regions, clusters, segments = [], [], {}
    plan = [(MARGARITA, 6, 2), (ROSEA, 3, 5)]     # species, with, without
    for sp, n_with, n_without in plan:
        for i in range(n_with + n_without):
            has, prot = i < n_with, f"{sp[10]}{i}"
            length = 960 if has else 360
            regions.append({"subfamily": "FAM", "role": "test", "species": sp,
                            "protein": prot, "length": str(length),
                            "annotated": "240"})
            parts = [(length - 119, length, "9")]
            if has:
                parts.append((1, 600, "2" if i % 2 else "3"))
                segments[f"{prot}|1-600"] = copy()
            for a, b, c in parts:
                clusters.append({"cluster": c, "segment": f"{prot}|{a}-{b}",
                                 "subfamily": "FAM", "species": sp,
                                 "protein": prot, "seg_from": str(a),
                                 "seg_to": str(b)})
    family, members = family_members(regions, clusters)
    got = Counter((m["species"], m["n_term"] >= LONG) for m in members)
    check(got == {(MARGARITA, True): 6, (MARGARITA, False): 2,
                  (ROSEA, True): 3, (ROSEA, False): 5},
          "members with and without the region are counted per species")
    check(all(m["c_term"] == 120 and m["c_cluster"] == "9" for m in members),
          "a stretch up to the last residue is read as C-terminal")

    margarita = [s for n, s in segments.items() if n[0] == "m"]
    hmm = build_profile(margarita, b"test")
    rosea = {n: s for n, s in segments.items() if n[0] == "r"}
    check(search(hmm, rosea) == set(rosea),
          "a profile from one species finds the region in the other")
    noise = {f"x{i}": "".join(rng.choice(aa) for _ in range(600))
             for i in range(20)}
    check(not search(hmm, noise), "and finds nothing in random sequences")
    half = {"short": copy()[:200]}
    check(not search(hmm, half), "a match to a third of it does not count")

    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "p.faa")
        with open(path, "w") as fh:
            fh.write(">P1 some description\nMK\nVL\n>P2\nAA\n")
        check(read_fasta(path) == {"P1": "MKVL", "P2": "AA"},
              "FASTA names stop at the first space")

    print("\nself-test passed" if ok_all else "\nSELF-TEST FAILED")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", default="results/dark_regions.tsv")
    ap.add_argument("--clusters", default="results/dark_clusters.tsv")
    ap.add_argument("--segments", default="results/dark_segments.faa")
    ap.add_argument("--proteins", default="results/proteins.tsv")
    ap.add_argument("--proteome-dir", default="work/proteomes")
    ap.add_argument("--out", default="results/family_architecture.tsv")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    for path in (args.regions, args.clusters, args.segments):
        if not os.path.exists(path):
            sys.exit(f"missing {path} - run `make dark` first")

    family, members = family_members(read_tsv(args.regions),
                                     read_tsv(args.clusters))
    print(f"{family}: {len(members)} members\n")
    report_counts(members)
    hmm = report_same_region(members, read_fasta(args.segments))
    if hmm is not None and os.path.isdir(args.proteome_dir):
        channel = defaultdict(set)
        for r in read_tsv(args.proteins):
            if r["pore_forming"] == "1":
                channel[r["species"].replace(" ", "_")].add(r["protein"])
        report_proteomes(hmm, args.proteome_dir, channel)

    members.sort(key=lambda m: (m["species"], -m["n_term"], m["protein"]))
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore",
                           fieldnames=["species", "protein", "length",
                                       "annotated", "n_term", "c_term",
                                       "n_cluster"])
        w.writeheader()
        w.writerows(members)
    return 0


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.exit(main())
