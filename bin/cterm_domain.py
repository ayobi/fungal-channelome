#!/usr/bin/env python3
"""How conserved is the C-terminal domain?

The expanded proteins end in a domain that no Pfam model covers. Cluster 1
from `make dark` is the largest group of sequences that have it. This script
describes the domain from those members in two ways, and then counts it in the
whole family:

  1. The signature. Nearly every member contains the residues WFP. Line the
     members up on it and look at the 20 residues before it. The signature
     runs from the first conserved position to the end of WFP.
  2. The profile. Build a profile HMM from the members, align them all to it,
     and look at every column.
  3. The family. Clustering at 30% identity can split one domain into several
     groups. So search the profile against the C-terminal regions that ended
     up in other clusters. A hit counts under the same rule as in
     family_architecture.py.

A position counts as conserved when at least 90% of the members have the same
residue there. In the profile, a member with a gap counts against the column.
The profile part also reports how many members have any residue in a column,
because a column can look variable only because few members reach it.

Usage:
  cterm_domain.py [--fasta results/dark_cluster_1.faa]
                  [--hmm results/cterm_domain.hmm]
                  [--regions results/dark_regions.tsv]
                  [--clusters results/dark_clusters.tsv]
                  [--segments results/dark_segments.faa]
  cterm_domain.py --self-test
"""
from __future__ import annotations

import argparse
import os
import random
import statistics
import sys
from collections import Counter

import family_architecture as family

ANCHOR = "WFP"
BEFORE = 20         # how many residues before the anchor to look at
CONSERVED = 0.90


def read_fasta(path):
    """The sequences in a FASTA file, without their names."""
    seqs = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                seqs.append("")
            elif line:
                seqs[-1] += line.upper()
    return seqs


def ranked(residues):
    """[(residue, count)], most common first, ties in alphabetical order."""
    return sorted(Counter(residues).items(), key=lambda x: (-x[1], x[0]))


def around_anchor(seqs):
    """The residues found at each position before and in the anchor.

    Only members with at least BEFORE residues ahead of the anchor are used.
    Returns how many members that is, and [(position, residues)] with the
    first anchor residue at position 1.
    """
    used = [(s, s.find(ANCHOR)) for s in seqs if s.find(ANCHOR) >= BEFORE]
    columns = []
    for step in range(-BEFORE, len(ANCHOR)):
        found = [s[at + step] for s, at in used]
        columns.append((step if step < 0 else step + 1, found))
    return len(used), columns


def signature(columns):
    """[(position, residue, share)] from the first conserved position onward."""
    tops = [(pos, ranked(found)[0][0], ranked(found)[0][1] / len(found))
            for pos, found in columns]
    first = next(i for i, top in enumerate(tops) if top[2] >= CONSERVED)
    return tops[first:]


def pattern(sig):
    """Conserved residues by name, everything between them as x(n)."""
    parts, skipped = [], 0
    for _, residue, share in sig:
        if share < CONSERVED:
            skipped += 1
            continue
        if skipped:
            parts.append("x" if skipped == 1 else f"x({skipped})")
        parts.append(residue)
        skipped = 0
    return "-".join(parts)


def build_and_align(seqs):
    """Align all members to a profile HMM built from them.

    The members are unaligned and differ in length, so at first there is no
    alignment to build from. Start with one member of median length, align the
    others to it, build a profile from that alignment, and repeat once.
    """
    import pyhmmer
    abc = pyhmmer.easel.Alphabet.amino()
    builder = pyhmmer.plan7.Builder(abc)
    background = pyhmmer.plan7.Background(abc)
    members = [pyhmmer.easel.TextSequence(name=b"member%d" % i, sequence=s)
               .digitize(abc) for i, s in enumerate(seqs, 1)]

    middle = statistics.median(len(s) for s in seqs)
    start = min(range(len(seqs)), key=lambda i: (ANCHOR not in seqs[i],
                                                 abs(len(seqs[i]) - middle)))
    hmm, _, _ = builder.build(members[start], background)
    for _ in range(2):
        msa = pyhmmer.hmmer.hmmalign(hmm, members).digitize(abc)
        msa.name = b"cterm_domain"
        hmm, _, _ = builder.build_msa(msa, background)

    rows = [str(r) for r in pyhmmer.hmmer.hmmalign(hmm, members).alignment]
    # Profile columns are upper case or "-". Lower case and "." are residues
    # between columns, which are not comparable from one member to the next.
    keep = [i for i, c in enumerate(rows[0]) if c == "-" or c.isupper()]
    if len(keep) != hmm.M:
        sys.exit(f"expected {hmm.M} profile columns, found {len(keep)}")
    return hmm, ["".join(r[i] for i in keep) for r in rows]


def profile_columns(rows):
    """[(most common residue, members with it, members with any residue)]"""
    out = []
    for column in zip(*rows):
        residues = [c for c in column if c != "-"]
        top, n = ranked(residues)[0] if residues else ("-", 0)
        out.append((top, n, len(residues)))
    return out


def report_signature(seqs):
    having = sum(ANCHOR in s for s in seqs)
    twice = sum(s.count(ANCHOR) > 1 for s in seqs)
    used, columns = around_anchor(seqs)
    print(f"1. The signature, lined up on {ANCHOR}\n")
    print(f"  {having} of {len(seqs)} members contain {ANCHOR} "
          f"({twice} of them more than once)")
    print(f"  {used} of {len(seqs)} have at least {BEFORE} residues before it, "
          f"and only those are used here\n")
    if not used:
        return
    print("  position  most common residues")
    for pos, found in columns:
        tops = [f"{r} {n / used:4.0%}" for r, n in ranked(found)[:3]]
        mark = "*" if ranked(found)[0][1] / used >= CONSERVED else " "
        print(f"  {pos:>8}  {mark} {'  '.join(tops)}")
    sig = signature(columns)
    n = sum(share >= CONSERVED for _, _, share in sig)
    print(f"\n  * the same residue in at least {CONSERVED:.0%} of the {used} "
          f"members ({ANCHOR} by definition)")
    print(f"  the signature starts at position {sig[0][0]}: {n} of its "
          f"{len(sig)} positions are conserved")
    print(f"  pattern    {pattern(sig)}")
    print(f"  consensus  {''.join(r for _, r, _ in sig)}")


def report_profile(hmm, rows):
    columns, n = profile_columns(rows), len(rows)
    high = [(i, r, k) for i, (r, k, _) in enumerate(columns, 1)
            if k / n >= CONSERVED]
    print(f"\n2. The profile, built from all {n} members\n")
    print(f"  {hmm.M} columns")
    print(f"  {len(high)} have the same residue in at least {CONSERVED:.0%} of "
          f"all members")
    if high:
        print(f"  the last of these is column {high[-1][0]}\n")
        for i, r, k in high:
            print(f"    column {i:>3}  {r}  {k} of {n} ({k / n:.1%})")
    reached = [i for i, c in enumerate(columns, 1) if c[2] / n >= 0.5]
    print(f"\n  {len(reached)} columns have a residue in at least half the "
          f"members, the last one is column {reached[-1]}")
    print("\n  most common residue, shown where at least half the members "
          "have it:")
    text = "".join(r if k / n >= 0.5 else "." for r, k, _ in columns)
    for i in range(0, len(text), 60):
        print(f"    {i + 1:>3}  {text[i:i + 60]}")
    print("\n  columns   members with a residue   members with the most "
          "common one")
    for i in range(0, len(columns), 10):
        block = columns[i:i + 10]
        filled = statistics.fmean(c[2] for c in block) / n
        same = statistics.fmean(c[1] for c in block) / n
        print(f"  {i + 1:>3}-{i + len(block):<3}   {filled:>22.0%}   "
              f"{same:>31.0%}")


def with_domain(hmm, regions, described):
    """Which regions have the domain: the described members, plus every other
    region that the profile finds."""
    others = {n: s for n, s in regions.items() if n not in described}
    return described | family.search(hmm, others)


def report_family(hmm, seqs, members, segments):
    """Count the domain in the whole family, not only in its largest cluster."""
    tails = {m["c_segment"]: segments[m["c_segment"]] for m in members
             if m["c_segment"] in segments}
    described = {n for n, s in tails.items() if s.upper() in set(seqs)}
    found = with_domain(hmm, tails, described)
    print("\n3. The domain in the whole family\n")
    print(f"  {len(tails)} of the {len(members)} family members have a "
          f"C-terminal region outside Pfam")
    print(f"  {len(described)} of these are the members described above")
    print(f"  the profile finds {len(found - described)} of the other "
          f"{len(tails) - len(described)} (E < {family.EVALUE:g}, at least half "
          f"of the profile)\n")
    print(f"  {'':<26}{'members':>8}{'C-terminal region':>20}"
          f"{'with the domain':>18}")
    species = Counter(m["species"] for m in members)
    for sp, n in species.most_common():
        rows = [m for m in members if m["species"] == sp]
        print(f"  {sp.replace('_', ' '):<26}{n:>8}"
              f"{sum(m['c_segment'] in tails for m in rows):>20}"
              f"{sum(m['c_segment'] in found for m in rows):>18}")
    print(f"  {'all':<26}{len(members):>8}{len(tails):>20}{len(found):>18}")


# ---------------------------------------------------------------- self-test

def made_up_family(rng, size=60):
    """Members of an invented family: nine fixed positions, the rest variable.

    Three members start late, so they have too few residues before WFP. Two
    have lost WFP. The others differ in how much of the end they keep.
    """
    letters = "ACDEFGHIKLMNPQRSTVWY"
    plan = "." * 12 + "EL....P.QRR...WFP" + "." * 80
    ancestor = [c if c != "." else rng.choice(letters) for c in plan]
    out = []
    for i in range(size):
        s = [c if p != "." or rng.random() > 0.45 else rng.choice(letters)
             for p, c in zip(plan, ancestor)]
        if i in (0, 1):
            s[plan.index("W")] = "A"
        s = s[18:] if i in (2, 3, 4) else s
        out.append("".join(s[:len(s) - rng.randrange(8)]))
    return out


def self_test():
    print("self-test (an invented family, no sequence data):")
    ok_all = True

    def check(ok, text):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(f"  {'PASS' if ok else 'FAIL'}  {text}")

    members = made_up_family(random.Random(3))
    having = sum(ANCHOR in s for s in members)
    used, columns = around_anchor(members)
    check(having == 58 and used == 55,
          f"{having} of 60 have {ANCHOR}, {used} with {BEFORE} residues before "
          f"it (planted: 58 and 55)")

    found = pattern(signature(columns))
    check(found == "E-L-x(4)-P-x-Q-R-R-x(3)-W-F-P",
          f"the planted signature is read back ({found})")

    _, rows = build_and_align(members)
    cols, n = profile_columns(rows), len(rows)
    high = "".join(r for r, k, _ in cols if k / n >= CONSERVED)
    check(high == "ELPQRRWFP",
          f"the profile finds the nine fixed columns and no others ({high})")

    tail = cols[40:90]
    filled = statistics.fmean(c[2] for c in tail) / n
    same = statistics.fmean(c[1] for c in tail) / n
    check(filled > 0.95 and same < 0.75,
          f"the rest is variable, not missing ({filled:.0%} filled, "
          f"{same:.0%} the same)")

    top, k, any_residue = profile_columns(["A", "A", "-", "-"])[0]
    check((top, k, any_residue) == ("A", 2, 2),
          "a gap counts against a column")

    rng = random.Random(8)
    hmm, _ = build_and_align(members[:40])
    regions = {f"kept{i}": s for i, s in enumerate(members[:40])}
    split_off = {f"split{i}": s for i, s in enumerate(members[40:])}
    unrelated = {f"other{i}": "".join(rng.sample(s, len(s)))
                 for i, s in enumerate(members[40:])}
    got = with_domain(hmm, {**regions, **split_off, **unrelated}, set(regions))
    check(got == set(regions) | set(split_off),
          f"members that the clustering split off are counted, and shuffled "
          f"ones are not ({len(got)} of 80, planted: 60)")

    print("\nself-test passed" if ok_all else "\nSELF-TEST FAILED")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", default="results/dark_cluster_1.faa")
    ap.add_argument("--hmm", default="results/cterm_domain.hmm",
                    help="where to write the profile")
    ap.add_argument("--regions", default="results/dark_regions.tsv")
    ap.add_argument("--clusters", default="results/dark_clusters.tsv")
    ap.add_argument("--segments", default="results/dark_segments.faa")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    for path in (args.fasta, args.regions, args.clusters, args.segments):
        if not os.path.exists(path):
            sys.exit(f"missing {path} - run `make dark` first")

    seqs = read_fasta(args.fasta)
    lengths = sorted(len(s) for s in seqs)
    print(f"{len(seqs)} members, median length "
          f"{statistics.median(lengths):g} ({lengths[0]} to {lengths[-1]})\n")
    report_signature(seqs)
    hmm, rows = build_and_align(seqs)
    report_profile(hmm, rows)
    _, members = family.family_members(family.read_tsv(args.regions),
                                       family.read_tsv(args.clusters))
    report_family(hmm, seqs, members, family.read_fasta(args.segments))
    with open(args.hmm, "wb") as fh:
        hmm.write(fh)
    return 0


if __name__ == "__main__":
    sys.exit(main())
