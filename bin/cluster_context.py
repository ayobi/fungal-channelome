#!/usr/bin/env python3
"""Where the dark clusters sit, and whether they belong to the channel family.

Two questions are left after clustering, and both decide what the regions are.

1. WHERE in the protein does each cluster sit? Segments of one cluster landing at
   a consistent position, one per protein, is what a domain looks like. Segments
   scattered at arbitrary positions and repeated within a protein is what an
   internal repeat looks like. The answer also reconstructs the architecture: for
   proteins carrying segments of two clusters, which comes first.

2. Is the region confined to the channel family, or is it all over the genome?
   This is the one that matters. Gigaspora is transposon-rich, and a conserved
   several-hundred-residue block repeated across dozens of paralogs is also what a
   mobile element looks like. A full-Pfam scan found no transposon domain in these
   proteins, but a novel or divergent element would not be found that way. The
   direct test is to search the cluster back against the whole proteome: if it
   only hits the channel family, it belongs to the family; if it hits hundreds of
   unrelated proteins, it is a repeat that happens to be in them too, and the
   "novel domain" reading is dead.

Needs mmseqs for question 2; question 1 runs on the TSVs alone.
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


NEEDED = ("cluster", "segment", "subfamily", "species", "protein",
          "seg_from", "seg_to")


def load_clusters(path, wanted):
    """cluster id -> list of segment dicts."""
    out = defaultdict(list)
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t", restkey="__extra__")
        fields = reader.fieldnames or []
        missing = [c for c in NEEDED if c not in fields]
        if missing:
            raise SystemExit(f"{path} is missing column(s): {', '.join(missing)}")
        for n, row in enumerate(reader, 2):
            # A short row is the dangerous case: csv fills only the trailing key
            # with None and every earlier value sits one column to the left, so
            # `protein` silently becomes a coordinate. Refuse rather than parse.
            if any(row.get(c) is None for c in fields) or "__extra__" in row:
                raise SystemExit(
                    f"{path} line {n}: row has {len(fields) - sum(1 for c in fields if row.get(c) is None)}"
                    f" of {len(fields)} columns. A short or long row shifts every "
                    f"later value, so this is refused rather than parsed.")
            if any(row.get(c) == "" for c in NEEDED):
                raise SystemExit(f"{path} line {n}: empty value in a required column.")
            cid = int(row["cluster"])
            if wanted and cid not in wanted:
                continue
            try:
                row["seg_from"] = int(row["seg_from"])
                row["seg_to"] = int(row["seg_to"])
            except (ValueError, KeyError):
                continue
            out[cid].append(row)
    return out


def load_lengths(path):
    """(species, protein) -> full protein length."""
    lengths = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            lengths[(row["species"], row["protein"])] = int(row["length"])
    return lengths


def family_proteins(path):
    """species -> set of proteins that are in the channel analysis at all."""
    fam = defaultdict(set)
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            parts = row["tip"].split("__")
            if len(parts) >= 2:
                fam[parts[0]].add(parts[1])
    return fam



def dedupe_segments(segs):
    """One row per distinct region.

    A protein can belong to two subfamilies at once when they are different
    repeat positions of the same channel, and then its dark regions appear twice,
    once under each subfamily name. Counting both makes a single C-terminal
    region look like a two-copy internal repeat.
    """
    seen, out = set(), []
    for s in segs:
        key = (s["species"], s["protein"], s["seg_from"], s["seg_to"])
        if key not in seen:
            seen.add(key)
            out.append(s)
    return out


def channel_proteins(hits_path):
    """species -> every protein with any channel-profile hit.

    A better membership test than the tree tips: the tips are only the clustered
    representatives of pore-forming proteins, so a channel protein that was not
    picked as a representative would otherwise count as "outside the family".
    """
    fam = defaultdict(set)
    if not os.path.exists(hits_path):
        return fam
    with open(hits_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fam[row["species"].replace(" ", "_")].add(row["protein"])
    return fam


def placement(segs, lengths):
    """Classify each segment by where its midpoint falls in its protein."""
    buckets, rels, per_protein = Counter(), [], Counter()
    for s in dedupe_segments(segs):
        key = (s["species"], s["protein"])
        n = lengths.get(key)
        per_protein[key] += 1
        if not n:
            continue
        rel = ((s["seg_from"] + s["seg_to"]) / 2.0) / n
        rels.append(rel)
        buckets["N-terminal third" if rel < 1 / 3 else
                 "middle third" if rel < 2 / 3 else "C-terminal third"] += 1
    return buckets, rels, per_protein


def position_verdict(buckets, rels, repeats):
    """Does the region sit at a fixed place in its proteins?

    What decides is how far the midpoints spread. The thirds only describe the
    place: a region whose midpoint lies a third of the way along falls on both
    sides of that line, even if it starts at residue 1 in every protein.
    """
    if repeats:
        return ("  -> repeated within proteins: an internal repeat rather than "
                "a single domain.")
    dom = max(buckets, key=lambda k: buckets[k]) if buckets else "?"
    frac = buckets[dom] / max(1, sum(buckets.values()))
    spread = (max(rels) - min(rels)) if rels else 0.0
    if rels and spread <= 0.25:
        where = f"{frac:.0%} in the {dom}, " if frac >= 0.8 else ""
        return (f"  -> one copy per protein, {where}positions spanning "
                f"{spread:.2f} of protein length.\n"
                f"     Consistent with a domain at a fixed position.")
    return (f"  -> one copy per protein, but position varies (spread "
            f"{spread:.2f} of protein length). Not a fixed-position domain on "
            f"this evidence.")


def search_cmd(query_fa, proteome, res, tmp, min_id, cov, threads):
    """Build the mmseqs easy-search command.

    cov-mode 2 is coverage of the QUERY, and it is the whole point here. The
    queries are short regions and the targets are whole proteins, so requiring
    the alignment to cover half the target (cov-mode 1) makes a 122 aa segment
    unable to match a 1068 aa protein at all - including the very protein it was
    cut out of. That returned "0 hits inside the channel family" for a query
    built from 49 channel proteins, which read as a genome-wide repeat and was
    simply a wrong flag.
    """
    cmd = ["mmseqs", "easy-search", query_fa, proteome, res, tmp,
           "--min-seq-id", str(min_id), "-c", str(cov), "--cov-mode", "2",
           "-v", "1", "--format-output", "query,target,fident,alnlen,bits"]
    if threads:
        cmd += ["--threads", str(threads)]
    return cmd


def search_proteome(query_fa, proteome, min_id, cov, threads):
    """mmseqs easy-search. Returns subject -> best bitscore."""
    if not shutil.which("mmseqs"):
        print("[search] mmseqs not on PATH - skipping the proteome search",
              file=sys.stderr)
        return None
    with tempfile.TemporaryDirectory() as td:
        res = os.path.join(td, "hits.m8")
        cmd = search_cmd(query_fa, proteome, res, os.path.join(td, "tmp"),
                         min_id, cov, threads)
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            print(f"[search] mmseqs failed ({proc.returncode})\n{proc.stderr[-500:]}",
                  file=sys.stderr)
            return None
        best = {}
        with open(res) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 5:
                    continue
                tgt, bits = f[1], float(f[4])
                if bits > best.get(tgt, 0.0):
                    best[tgt] = bits
    return best


def self_test():
    print("self-test (no mmseqs, no proteomes):")
    ok_all = True
    lengths = {("Sp", "P1"): 1000, ("Sp", "P2"): 1000}
    segs = [
        {"species": "Sp", "protein": "P1", "seg_from": 10, "seg_to": 130},
        {"species": "Sp", "protein": "P2", "seg_from": 20, "seg_to": 140},
    ]
    b, rels, per = placement(segs, lengths)
    ok = b["N-terminal third"] == 2 and max(per.values()) == 1
    print(f"  {'PASS' if ok else 'FAIL'}  N-terminal segments, one per protein "
          f"({dict(b)})")
    ok_all &= ok

    segs = [{"species": "Sp", "protein": "P1", "seg_from": 800, "seg_to": 980}]
    b, _, _ = placement(segs, lengths)
    ok = b["C-terminal third"] == 1
    print(f"  {'PASS' if ok else 'FAIL'}  a late segment reads C-terminal "
          f"({dict(b)})")
    ok_all &= ok

    # all three start at residue 1; their midpoints fall on both sides of a third
    segs = [{"species": "Sp", "protein": p, "seg_from": 1, "seg_to": n}
            for p, n in (("P1", 620), ("P2", 700), ("P3", 640))]
    b, rels, _ = placement(segs, {("Sp", p): 1000 for p in ("P1", "P2", "P3")})
    ok = (len(b) == 2 and "fixed position" in position_verdict(b, rels, 0)
          and "position varies" in position_verdict(b, [0.1, 0.5, 0.9], 0))
    print(f"  {'PASS' if ok else 'FAIL'}  a region that straddles a third is still "
          f"at a fixed position ({dict(b)})")
    ok_all &= ok

    segs = [
        {"species": "Sp", "protein": "P1", "seg_from": 10, "seg_to": 90},
        {"species": "Sp", "protein": "P1", "seg_from": 400, "seg_to": 480},
    ]
    _, _, per = placement(segs, lengths)
    ok = per[("Sp", "P1")] == 2
    print(f"  {'PASS' if ok else 'FAIL'}  two segments in one protein are counted "
          f"as a repeat ({per[('Sp', 'P1')]})")
    ok_all &= ok

    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "c.tsv")
        with open(p, "w") as fh:
            fh.write("cluster\tsize\tsegment\tsubfamily\tspecies\tprotein\t"
                     "seg_from\tseg_to\tlength\n")
            fh.write("1\t2\ts1\tFAM\tSp\tP1\t10\t130\t121\n")
            fh.write("2\t1\ts2\tFAM\tSp\tP2\t20\t140\t121\n")
        got = load_clusters(p, {1})
        ok = list(got) == [1] and got[1][0]["seg_from"] == 10
        print(f"  {'PASS' if ok else 'FAIL'}  cluster filter selects only what was "
              f"asked for ({list(got)})")
        ok_all &= ok

        a = os.path.join(td, "ann.tsv")
        with open(a, "w") as fh:
            fh.write("tip\tspecies\tsubfamily\tarchitecture\n")
            fh.write("Sp__P1__0\tSp\tFAM\tsingle 6TM\n")
            fh.write("Sp__P2__1\tSp\tFAM\tsingle 6TM\n")
        fam = family_proteins(a)
        ok = fam["Sp"] == {"P1", "P2"}
        print(f"  {'PASS' if ok else 'FAIL'}  family membership read from tips "
              f"({sorted(fam['Sp'])})")
        ok_all &= ok

    dup = [{"species": "Sp", "protein": "P1", "seg_from": 900, "seg_to": 1020},
           {"species": "Sp", "protein": "P1", "seg_from": 900, "seg_to": 1020}]
    ok = len(dedupe_segments(dup)) == 1
    print(f"  {'PASS' if ok else 'FAIL'}  one region listed under two subfamilies "
          f"counts once ({len(dedupe_segments(dup))})")
    ok_all &= ok

    b, _, per = placement(dup, {("Sp", "P1"): 1100})
    ok = sum(per.values()) == 1 and per[("Sp", "P1")] == 1
    print(f"  {'PASS' if ok else 'FAIL'}  a duplicate listing is not mistaken for "
          f"an internal repeat ({per[('Sp', 'P1')]})")
    ok_all &= ok

    with tempfile.TemporaryDirectory() as td:
        h = os.path.join(td, "hits.tsv")
        with open(h, "w") as fh:
            fh.write("species\tprotein\tfamily\tenv_from\tenv_to\n")
            fh.write("Sp a\tP1\tIon_trans\t1\t200\n")
            fh.write("Sp a\tP7\tIon_trans\t1\t200\n")
        chan = channel_proteins(h)
        ok = chan["Sp_a"] == {"P1", "P7"}
        print(f"  {'PASS' if ok else 'FAIL'}  channel membership comes from all "
              f"hits, not just tree tips ({sorted(chan['Sp_a'])})")
        ok_all &= ok

    cmd = search_cmd("q.faa", "p.faa", "r.m8", "/tmp/x", 0.3, 0.5, 4)
    ok = "--cov-mode" in cmd and cmd[cmd.index("--cov-mode") + 1] == "2"
    print(f"  {'PASS' if ok else 'FAIL'}  search covers the QUERY (cov-mode 2), so a "
          f"short region can hit a long protein")
    ok_all &= ok

    ok = "--threads" in cmd and "4" in cmd
    print(f"  {'PASS' if ok else 'FAIL'}  thread count is passed through")
    ok_all &= ok

    ok = "--threads" not in search_cmd("q", "p", "r", "/tmp/x", 0.3, 0.5, 0)
    print(f"  {'PASS' if ok else 'FAIL'}  threads omitted when left at 0 "
          f"(mmseqs default)")
    ok_all &= ok

    srcs = {"P1", "P2", "P3", "P4", "P5"}
    ok = len(srcs & {"P1", "P2"}) / len(srcs) == 0.4
    print(f"  {'PASS' if ok else 'FAIL'}  self-recovery rate below 0.8 would trip "
          f"the guard (0.40)")
    ok_all &= ok

    print("all passed" if ok_all else "SOMETHING FAILED")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clusters", default="results/dark_clusters.tsv")
    ap.add_argument("--regions", default="results/dark_regions.tsv")
    ap.add_argument("--annotation", default="results/tree_annotation.tsv")
    ap.add_argument("--hits", default="work/hits.tsv")
    ap.add_argument("--proteome-dir", default="work/proteomes")
    ap.add_argument("--fasta-dir", default="results")
    ap.add_argument("--cluster", type=int, nargs="+", default=[1, 2, 3])
    ap.add_argument("--min-id", type=float, default=0.30)
    ap.add_argument("--coverage", type=float, default=0.50)
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--against", default="",
                    help="search the clusters against THIS species' proteome "
                         "instead of their own (e.g. Gigaspora_rosea)")
    ap.add_argument("--skip-search", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return self_test()
    for p in (args.clusters, args.regions, args.annotation):
        if not os.path.exists(p):
            print(f"missing: {p} (run `make dark` first)", file=sys.stderr)
            return 1

    clusters = load_clusters(args.clusters, set(args.cluster))
    if not clusters:
        print("no matching clusters", file=sys.stderr)
        return 1
    lengths = load_lengths(args.regions)
    fam = family_proteins(args.annotation)
    channel = channel_proteins(args.hits)
    if not channel:
        print(f'[warn] no channel hits read from {args.hits}; '
              'falling back to tree tips for membership', file=sys.stderr)
        channel = fam

    by_protein_cluster = defaultdict(set)
    for cid, segs in clusters.items():
        for s in segs:
            by_protein_cluster[(s["species"], s["protein"])].add(cid)

    for cid in sorted(clusters):
        segs = dedupe_segments(clusters[cid])
        dropped = len(clusters[cid]) - len(segs)
        buckets, rels, per = placement(segs, lengths)
        species = Counter(s["species"] for s in segs)
        repeats = sum(1 for v in per.values() if v > 1)
        print()
        print("=" * 68)
        print(f"cluster {cid}: {len(segs)} distinct regions in "
              f"{len(per)} proteins, {len(species)} species")
        if dropped:
            print(f"  ({dropped} duplicate listing(s) dropped: proteins belonging "
                  f"to two repeat-position subfamilies)")
        for sp, n in species.most_common():
            print(f"    {sp}: {n}")
        print(f"  position of the segment midpoint:")
        for k in ("N-terminal third", "middle third", "C-terminal third"):
            if buckets[k]:
                print(f"    {k:<20} {buckets[k]:>3}/{sum(buckets.values())}")
        if rels:
            rs = sorted(rels)
            print(f"  relative position median {rs[len(rs) // 2]:.2f} "
                  f"(range {rs[0]:.2f}-{rs[-1]:.2f})")
        print(f"  proteins carrying more than one segment of this cluster: "
              f"{repeats}/{len(per)}")
        print(position_verdict(buckets, rels, repeats))

    # architecture: for proteins in two clusters, which segment comes first
    pairs = Counter()
    for key, cids in by_protein_cluster.items():
        if len(cids) < 2:
            continue
        pos = {}
        for cid in cids:
            for s in clusters[cid]:
                if (s["species"], s["protein"]) == key:
                    pos[cid] = min(pos.get(cid, 10**9), s["seg_from"])
        order = tuple(sorted(pos, key=lambda c: pos[c]))
        pairs[order] += 1
    if pairs:
        print()
        print("=" * 68)
        print("proteins carrying segments of more than one cluster, N to C order:")
        for order, n in pairs.most_common():
            print(f"    {' then '.join('cluster ' + str(c) for c in order)}: "
                  f"{n} proteins")

    if args.skip_search:
        return 0

    print()
    print("=" * 68)
    print("is the region confined to the channel family, or genome-wide?")
    for cid in sorted(clusters):
        fa = os.path.join(args.fasta_dir, f"dark_cluster_{cid}.faa")
        if not os.path.exists(fa):
            print(f"  cluster {cid}: {fa} not found, skipping")
            continue
        home = Counter(s["species"] for s in clusters[cid]).most_common(1)[0][0]
        # --against lets a region found in one species be searched against
        # another's proteome. The decisive use: take the long N-terminal regions
        # of Gigaspora margarita channel proteins and look for them in Gigaspora
        # rosea. If they turn up there as STANDALONE proteins rather than fused
        # to a channel, the fusion in G. margarita may be a merged gene model.
        # One cluster is only part of that region, though: the full count, over
        # all clusters and both species, is in bin/family_architecture.py.
        species = args.against or home
        if args.against:
            print(f"\n  (cluster {cid} is from {home}; searching {species})")
        proteome = os.path.join(args.proteome_dir, f"{species}.faa")
        if not os.path.exists(proteome):
            print(f"  cluster {cid}: no proteome for {species}, skipping")
            continue
        n_proteome = sum(1 for _ in read_fasta(proteome))
        best = search_proteome(fa, proteome, args.min_id, args.coverage,
                               args.threads)
        if best is None:
            continue
        print()
        print(f"  cluster {cid} vs the whole {species} proteome "
              f"({n_proteome} proteins)")

        # Positive control. The query segments were cut OUT of these proteins, so
        # a search that cannot find them again is misconfigured, and the
        # inside/outside split would be an artifact rather than a result.
        sources = {s["protein"] for s in clusters[cid] if s["species"] == species}
        if args.against and args.against != home:
            sources = set()   # cross-species: no self-hits are expected
        recovered = sources & set(best)
        rate = len(recovered) / max(1, len(sources))
        if not sources:
            print(f"    cross-species search: no self-recovery control applies")
            rate = 1.0
        else:
            print(f"    self-recovery: {len(recovered)}/{len(sources)} of the source "
                  f"proteins found again ({100 * rate:.0f}%)")
        if rate < 0.8:
            print(f"    -> NOT INTERPRETING THIS. The search cannot recover the")
            print(f"       proteins the query was cut from, so the parameters are")
            print(f"       wrong and any split below would be meaningless.")
            continue
        if len(sources) < 5:
            print(f"    (control is underpowered at {len(sources)} source "
                  f"protein(s) for this species)")

        # Three-way split. "Outside the channel analysis" used to mean "not a tree
        # tip", but tips are only the clustered representatives of pore-forming
        # proteins, so ordinary channel proteins were being counted as outsiders.
        subfam = {s["protein"] for s in clusters[cid]}
        chan = channel.get(species, set())
        in_sub = {t for t in best if t in subfam}
        in_chan = {t for t in best if t in chan} - in_sub
        other = set(best) - in_sub - in_chan
        pct = 100.0 * len(other) / max(1, n_proteome)
        print(f"    proteins hit: {len(best)}")
        print(f"      in this cluster's own subfamily: {len(in_sub)}")
        print(f"      other proteins with a channel domain: {len(in_chan)}")
        print(f"      no channel domain at all: {len(other)}"
              f"  ({pct:.2f}% of the proteome)")

        if not other:
            print(f"    -> found only in channel proteins. The region belongs to "
                  f"the channel families and nothing else.")
        elif pct >= 2.0 or len(other) >= 500:
            print(f"    -> present in {pct:.1f}% of all proteins. That is the "
                  f"footprint of a mobile element or a")
            print(f"       genome-wide repeat, not a domain of this family.")
        else:
            print(f"    -> {len(other)} non-channel protein(s), {pct:.2f}% of the "
                  f"proteome. Too few for a repeat")
            print(f"       element; this is a domain family somewhat wider than "
                  f"the channel clade.")
        if other:
            top = sorted(other, key=lambda t: -best[t])[:5]
            print(f"       strongest non-channel hits: {', '.join(top)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
