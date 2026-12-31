#!/usr/bin/env python3
"""Name the subfamilies from their own sequences, without a reference.

The AMF-specific clade is anonymous and the obvious way to name it - placing
a characterised channel beside it - is blocked on getting that sequence. But
the sequences already in hand carry the answer, because what a channel
conducts is written in its selectivity filter.

Potassium channels have a P-loop signature, canonically TxxTxGYG, with the
GYG (sometimes GFG or GLG) doing the selecting. Calcium channels of the
Cav/Cch1 fold do not: they select with a ring of acidic residues contributed
by the four repeats. So the filter region separates them.

Every domain here is already aligned to the same Ion_trans HMM, so the filter
sits at the same columns in every sequence and the consensus per subfamily can
be read off directly.

This has its own controls built in. The 13-species subfamilies are known to be
the third and fourth repeats of Cav-fold channels, so they should NOT show a
GYG filter. If they do, the method is wrong and nothing it says is usable.

Usage:
  motifs.py [--alignment results/domains.afa] [--annotation results/tree_annotation.tsv]
            [--top 8] [--out results/filters.tsv]
            [--members results/filter_members.tsv]
  motifs.py --self-test
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict

# TxGYG and friends. Requires the hydroxyl residue two before the GYG core,
# which is what makes this more than a hunt for any two glycines.
K_FILTER = re.compile(r"[TS].[GA][YFLMI][GA]")
K_FILTER_STRICT = re.compile(r"T[VIAMLT]G[YF]G")
ACIDIC = set("DE")


def read_alignment(path):
    """Aligned FASTA -> {name: aligned_seq}, CASE PRESERVED.

    hmmalign writes match states uppercase and insert states lowercase, with
    '-' for gaps in match columns and '.' for gaps in insert columns. Insert
    columns are NOT aligned to each other, so folding them in with .upper()
    turns a 180-column domain into a 594-column mixture and breaks any motif
    that happens to span an insert.
    """
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def match_columns(seqs):
    """Keep only the HMM match columns: those with no lowercase and no '.'."""
    if not seqs:
        return []
    width = max(len(s) for s in seqs)
    keep = []
    for i in range(width):
        col = [s[i] for s in seqs if i < len(s)]
        if any(c.islower() or c == "." for c in col):
            continue
        keep.append(i)
    return ["".join(s[i] if i < len(s) else "-" for i in keep) for s in seqs]


def coverage(seqs):
    """Mean fraction of match columns a sequence actually occupies."""
    if not seqs:
        return 0.0
    width = len(seqs[0])
    if not width:
        return 0.0
    return sum(sum(1 for c in s if c != "-") / width for s in seqs) / len(seqs)


def column_consensus(seqs, min_occupancy=0.5):
    """Most common non-gap residue per column; '-' where the column is mostly gaps."""
    if not seqs:
        return ""
    width = max(len(s) for s in seqs)
    out = []
    for i in range(width):
        col = [s[i] for s in seqs if i < len(s) and s[i] not in "-X"]
        if len(col) < min_occupancy * len(seqs):
            out.append("-")
            continue
        out.append(Counter(col).most_common(1)[0][0])
    return "".join(out)


def filter_column(aligned):
    """The match column where the strict motif starts in most sequences.

    Every sequence is aligned to the same model, so the filter has one column.
    None if no sequence has the strict motif.
    """
    starts = Counter(m.start() for m in map(K_FILTER_STRICT.search, aligned) if m)
    return starts.most_common(1)[0][0] if starts else None


def find_filter(consensus, column=None):
    """Return (match_text, start, strict) for the best K+ filter match.

    The relaxed pattern is short enough to turn up anywhere in a domain. If the
    column of the filter is known, a relaxed match only counts there.
    """
    m = K_FILTER_STRICT.search(consensus)
    if m:
        return m.group(0), m.start(), True
    near = (range(len(consensus)) if column is None
            else range(max(0, column - 3), column + 4))
    for i in near:
        m = K_FILTER.match(consensus, i)
        if m:
            return m.group(0), i, False
    return None, -1, False


def verdict_for(cons_match, cons_strict, frac_strict, frac_loose, cov):
    """Two independent signals: the match-column consensus and the per-member
    fraction, which is computed on ungapped sequence and needs no alignment.

    Acidic residue count is deliberately NOT used. A 180-residue domain
    normally carries 15-20 D/E residues, around 10%, so an "acidic-rich"
    threshold fires on essentially everything and discriminates nothing.

    A negative call is only meaningful if the domains actually span the filter
    region, so low coverage of the model returns inconclusive instead.
    """
    if (cons_match and cons_strict) or frac_strict >= 0.5:
        return "potassium-selective (Shaker/K2P-like)"
    if cons_match or frac_loose >= 0.6:
        return "probably potassium-selective"
    if cov < 0.5:
        return (f"inconclusive - domains cover only {100*cov:.0f}% of the model, "
                "the filter region may be absent from these envelopes")
    return "no K+ filter - not a K+-selective pore"


def member_fraction(seqs, pattern):
    """Fraction of sequences whose ungapped form matches the pattern."""
    if not seqs:
        return 0.0
    hit = sum(1 for s in seqs if pattern.search(s.replace("-", "")))
    return hit / len(seqs)


def acidic_density(seqs):
    """Mean count of D/E per sequence - a Cav-fold repeat signature."""
    if not seqs:
        return 0.0
    return sum(sum(1 for c in s if c in ACIDIC) for s in seqs) / len(seqs)


def species_of(tip):
    return tip.split("__")[0].replace("_", " ")


def with_filter(aln):
    """[(name, filter)] for every sequence with the strict motif."""
    found = []
    for name, seq in aln.items():
        m = K_FILTER_STRICT.search(seq.replace("-", ""))
        if m:
            found.append((name, m.group(0)))
    return found


def self_test():
    print("self-test (no alignment file needed):")
    ok_all = True

    # a K+ channel P-loop
    k = "MMMMTVGYGMMMM"
    txt, pos, strict = find_filter(k)
    ok = txt == "TVGYG" and strict
    print(f"  {'PASS' if ok else 'FAIL'}  TVGYG found in a K+ filter ({txt})")
    ok_all &= ok

    # GFG variant, as in some K2P/TOK pores
    txt2, _, _ = find_filter("AAAATIGFGAAAA")
    ok = txt2 == "TIGFG"
    print(f"  {'PASS' if ok else 'FAIL'}  GFG variant found ({txt2})")
    ok_all &= ok

    # an acidic Cav-like stretch must NOT look like a K+ filter
    txt3, _, _ = find_filter("MMMMEEEEDDMMMM")
    ok = txt3 is None
    print(f"  {'PASS' if ok else 'FAIL'}  acidic Cav-like stretch gives no filter ({txt3})")
    ok_all &= ok

    # two glycines alone are not enough
    txt4, _, _ = find_filter("MMMMAAGAGAAMM")
    ok = txt4 is None
    print(f"  {'PASS' if ok else 'FAIL'}  bare G.G is not called a filter ({txt4})")
    ok_all &= ok

    # the relaxed pattern counts at the filter's own column only
    where = filter_column(["MMMMMMMMTVGYGM", "MMMMMMMMTIGFGM", "MMMMMMMMMMMMMM"])
    here, _, _ = find_filter("MMMMMMMMTIGLAM", where)
    elsewhere, _, _ = find_filter("MTLAIAMMMMMMMM", where)
    ok = where == 8 and here == "TIGLA" and elsewhere is None
    print(f"  {'PASS' if ok else 'FAIL'}  a relaxed match counts at the filter's "
          f"column ({here}) and not elsewhere ({elsewhere})")
    ok_all &= ok

    cons = column_consensus(["ACDT-GYG", "ACDTVGYG", "ACDTVGYG"])
    ok = cons == "ACDTVGYG"
    print(f"  {'PASS' if ok else 'FAIL'}  column consensus fills from the majority ({cons})")
    ok_all &= ok

    frac = member_fraction(["MTVGYGM", "MTVGYGM", "MEEEEEM"], K_FILTER_STRICT)
    ok = abs(frac - 2 / 3) < 1e-9
    print(f"  {'PASS' if ok else 'FAIL'}  member fraction {frac:.2f} (want 0.67)")
    ok_all &= ok

    got = with_filter({"a": "MT-VGYGM", "b": "MEEEEEM", "c": "MTIGFGM"})
    ok = got == [("a", "TVGYG"), ("c", "TIGFG")]
    print(f"  {'PASS' if ok else 'FAIL'}  sequences with a filter are listed one by one ({len(got)} of 3)")
    ok_all &= ok

    ad = acidic_density(["EEDD", "EE"])
    ok = ad == 3.0
    print(f"  {'PASS' if ok else 'FAIL'}  acidic density {ad} (want 3.0)")
    ok_all &= ok

    # insert columns must be dropped, or a motif spanning one is unreadable
    ins = ["ACDTVGYGMM", "ACDTqVGYGM".replace("q", "q"), "ACDT.VGYGM"]
    ins = ["ACDT.VGYGMM", "ACDTqVGYGMM", "ACDT.VGYGMM"]
    trimmed = match_columns(ins)
    ok = all("." not in s and not any(c.islower() for c in s) for s in trimmed)
    print(f"  {'PASS' if ok else 'FAIL'}  insert column dropped -> {trimmed[0]}")
    ok_all &= ok
    cons_ins = column_consensus(trimmed)
    txt_ins, _, _ = find_filter(cons_ins)
    ok = txt_ins == "TVGYG"
    print(f"  {'PASS' if ok else 'FAIL'}  motif spanning an insert still found ({txt_ins})")
    ok_all &= ok

    ok = abs(coverage(["AC-D", "ACDD"]) - 0.875) < 1e-9
    print(f"  {'PASS' if ok else 'FAIL'}  coverage {coverage(['AC-D','ACDD']):.3f} (want 0.875)")
    ok_all &= ok

    # verdict logic: the consensus outweighs the per-member fraction
    v = verdict_for("TVGYG", True, 0.40, 0.47, 0.9)
    ok = "potassium-selective (Shaker" in v
    print(f"  {'PASS' if ok else 'FAIL'}  strict consensus wins over a low member fraction")
    ok_all &= ok
    v = verdict_for(None, False, 1.0, 1.0, 0.9)
    ok = "potassium-selective (Shaker" in v
    print(f"  {'PASS' if ok else 'FAIL'}  100% of members matching is enough on its own")
    ok_all &= ok
    v = verdict_for(None, False, 0.0, 0.0, 0.9)
    ok = "not a K+-selective pore" in v
    print(f"  {'PASS' if ok else 'FAIL'}  good coverage with no signal gives a negative call")
    ok_all &= ok
    v = verdict_for(None, False, 0.0, 0.0, 0.3)
    ok = "inconclusive" in v
    print(f"  {'PASS' if ok else 'FAIL'}  low coverage gives inconclusive, not negative")
    ok_all &= ok

    print("all checks passed" if ok_all else "FAILURES")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", default="results/domains.afa")
    ap.add_argument("--annotation", default="results/tree_annotation.tsv")
    ap.add_argument("--top", type=int, default=8)
    ap.add_argument("--out", default="results/filters.tsv")
    ap.add_argument("--members", default="results/filter_members.tsv",
                    help="where to list the sequences that have the filter")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        sys.exit(self_test())
    for p in (args.alignment, args.annotation):
        if not os.path.exists(p):
            sys.exit(f"missing {p} - run `make phylogeny` first")

    raw = read_alignment(args.alignment)
    names = list(raw)
    trimmed = match_columns([raw[n] for n in names])
    aln = dict(zip(names, trimmed))
    print(f"[motifs] {len(aln)} sequences, {max(len(s) for s in raw.values())} raw columns "
          f"-> {len(trimmed[0]) if trimmed else 0} HMM match columns", file=sys.stderr)

    sub_of, sp_of = {}, {}
    with open(args.annotation) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sub_of[row["tip"]] = row["subfamily"]
            sp_of[row["tip"]] = row["species"]

    groups = defaultdict(list)
    for tip, seq in aln.items():
        groups[sub_of.get(tip, "?")].append((tip, seq))

    column = filter_column(trimmed)
    if column is not None:
        print(f"the strict filter starts at column {column}, so a relaxed match "
              f"only counts there")

    ranked = sorted(groups.items(), key=lambda kv: -len(kv[1]))[:args.top]
    out_rows = []
    for sub, members in ranked:
        seqs = [s for _, s in members]
        comp = Counter(sp_of.get(t, species_of(t)) for t, _ in members)
        dom, dn = comp.most_common(1)[0]
        cons = column_consensus(seqs)
        txt, pos, strict = find_filter(cons, column)
        frac_strict = member_fraction(seqs, K_FILTER_STRICT)
        frac_loose = member_fraction(seqs, K_FILTER)
        acid = acidic_density(seqs)
        cov = coverage(seqs)

        print(f"\n{'=' * 70}")
        print(f"subfamily {sub}")
        print(f"  {len(members)} seqs, {len(comp)} species, {100.0*dn/len(members):.0f}% {dom}")
        if txt:
            lo, hi = max(0, pos - 6), pos + len(txt) + 6
            kind = "strict" if strict else "relaxed"
            print(f"  consensus K+ filter: {txt}  ({kind} match, column {pos})")
            print(f"    context: ...{cons[lo:pos]}[{txt}]{cons[pos+len(txt):hi]}...")
        else:
            print("  consensus K+ filter: none")
        print(f"  members matching strict TxG[YF]G: {100*frac_strict:.0f}%"
              f"   relaxed: {100*frac_loose:.0f}%")
        print(f"  mean acidic residues per domain: {acid:.1f} "
              f"(context only - ~10% D/E is normal and this does not discriminate)")
        print(f"  mean coverage of the HMM match columns: {100*cov:.0f}%")
        if frac_strict >= 0.9 and not txt:
            print("  !! INCONSISTENT: nearly every member carries the motif but the")
            print("     consensus does not. The alignment columns are being read wrong;")
            print("     do not trust this row.")
        verdict = verdict_for(txt, strict, frac_strict, frac_loose, cov)
        print(f"  -> {verdict}")

        out_rows.append({
            "subfamily": sub, "n_seqs": len(members), "n_species": len(comp),
            "dominant_species": dom, "pct_dominant": round(100.0 * dn / len(members), 1),
            "consensus_filter": txt or "", "filter_column": pos,
            "pct_members_strict": round(100 * frac_strict, 1),
            "pct_members_relaxed": round(100 * frac_loose, 1),
            "mean_acidic": round(acid, 2), "hmm_coverage": round(100 * cov, 1),
            "verdict": verdict,
        })

    cols = list(out_rows[0].keys())
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    print()
    print("CONTROLS, both of which must hold before any row above is usable:")
    print("  1. The ~13-species subfamilies are the third and fourth repeats of")
    print("     Cav-fold channels and must come back WITHOUT a K+ filter.")
    print("  2. At least one subfamily must come back WITH one. If every row is")
    print("     negative the test is not discriminating, it is just failing, and")
    print("     a negative call on the AMF clade means nothing.")
    print(f"\nwrote {args.out}")

    # The table above depends on where the clustering draws its lines, so also
    # list the sequences themselves. That answers "which species have a
    # potassium filter?" directly.
    found = with_filter(aln)
    by_species = Counter(sp_of.get(n, species_of(n)) for n, _ in found)
    by_sub = Counter(sub_of.get(n, "?") for n, _ in found)
    print(f"\n{len(found)} of {len(aln)} sequences have the strict filter "
          f"T-x-G-[YF]-G")
    for sp, n in by_species.most_common():
        print(f"  {n:3d}  {sp}")
    print("in these subfamilies:")
    for sub, n in by_sub.most_common():
        print(f"  {n:3d} of {len(groups[sub]):3d}  {sub}")
    with open(args.members, "w") as fh:
        fh.write("species\tsequence\tsubfamily\tfilter\n")
        for name, motif in sorted(found, key=lambda x: (sub_of.get(x[0], "?"), x[0])):
            fh.write(f"{sp_of.get(name, species_of(name))}\t{name}\t"
                     f"{sub_of.get(name, '?')}\t{motif}\n")
    print(f"wrote {args.members}")


if __name__ == "__main__":
    main()
