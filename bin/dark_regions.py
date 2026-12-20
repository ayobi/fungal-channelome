#!/usr/bin/env python3
"""The parts of these proteins that Pfam cannot see.

The full-Pfam annotation found that the AMF channel proteins carry one ~240-residue
channel domain inside roughly 1100-1300 residues of protein, with nothing else
matching any of Pfam's 53,275 profiles. That leaves most of each protein
unaccounted for, and there are three quite different things it could be:

  1. low-complexity or disordered filler, which is abundant in these genomes and
     would mean the proteins are ordinary channels with long junk arms;
  2. a conserved region that is real but simply not in Pfam, which would be a
     novel domain family;
  3. unrelated sequence in each protein, which would point at gene-model error.

The three are distinguishable without any new data. (1) shows a skewed amino-acid
composition and low windowed entropy. (2) shows the dark regions of different
proteins aligning to EACH OTHER. (3) shows neither.

The sharpest question it can answer: do the Gigaspora dark regions and the
Rhizophagus dark regions align to one another? If they do, the two AMF families
are one family and the shared part is invisible to Pfam. If they do not, two
lineages independently attached long novel sequence to the same channel fold.

A control subfamily of known function is profiled alongside, so "mostly dark" has
something to be mostly-dark relative to.
"""
import argparse
import csv
import math
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MIN_SEGMENT = 60           # shorter than this is not worth calling a region
WINDOW = 20                # entropy window, residues
LOW_COMPLEXITY_BITS = 3.0  # max entropy for a 20-letter alphabet is 4.32
DISORDER_PROMOTING = set("STNQGPAE")
AROMATIC = set("WFYH")


# ---------------------------------------------------------------- inputs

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


def load_subfamilies(annotation_path):
    groups = defaultdict(list)
    with open(annotation_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            parts = row["tip"].split("__")
            if len(parts) >= 2:
                groups[row["subfamily"]].append((parts[0], parts[1]))
    return groups


def slug(species):
    """hits.tsv stores 'Gigaspora margarita'; tree tips use 'Gigaspora_margarita'.

    Comparing the two forms directly matches nothing, and a silent miss here looks
    exactly like a protein with no domains - which is why it cost an hour once.
    Everything is keyed on the underscore form.
    """
    return species.replace(" ", "_")


def load_envelopes(hits_path, wanted):
    """(species, protein) -> merged list of (start, end), 1-based inclusive.

    Every channel-family envelope counts as annotated, not just Ion_trans: the
    question is what Pfam explains, so anything Pfam matched is explained.
    """
    raw = defaultdict(list)
    with open(hits_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = (slug(row["species"]), row["protein"])
            if key in wanted:
                raw[key].append((int(row["env_from"]), int(row["env_to"])))
    merged = {}
    for key, spans in raw.items():
        spans.sort()
        out = [list(spans[0])]
        for lo, hi in spans[1:]:
            if lo <= out[-1][1] + 1:
                out[-1][1] = max(out[-1][1], hi)
            else:
                out.append([lo, hi])
        merged[key] = [tuple(s) for s in out]
    return merged


def dark_segments(seq, spans, min_len):
    """Everything outside the annotated spans, as (start, end, subsequence)."""
    out, cursor = [], 1
    for lo, hi in sorted(spans):
        if lo - cursor >= min_len:
            out.append((cursor, lo - 1, seq[cursor - 1:lo - 1]))
        cursor = max(cursor, hi + 1)
    if len(seq) - cursor + 1 >= min_len:
        out.append((cursor, len(seq), seq[cursor - 1:]))
    return out


# ---------------------------------------------------------------- composition

def shannon(window):
    n = len(window)
    if n == 0:
        return 0.0
    counts = Counter(window)
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def complexity_profile(seq, window=WINDOW):
    """Fraction of windows below the low-complexity threshold, and mean entropy."""
    if len(seq) < window:
        e = shannon(seq)
        return (1.0 if e < LOW_COMPLEXITY_BITS else 0.0), e
    ents = [shannon(seq[i:i + window]) for i in range(len(seq) - window + 1)]
    low = sum(1 for e in ents if e < LOW_COMPLEXITY_BITS)
    return low / len(ents), sum(ents) / len(ents)


def composition(seq):
    n = max(1, len(seq))
    c = Counter(seq)
    return {
        "disorder_promoting": sum(c[a] for a in DISORDER_PROMOTING) / n,
        "aromatic": sum(c[a] for a in AROMATIC) / n,
        "cysteine": c["C"] / n,
        "top3": "".join(a for a, _ in c.most_common(3)),
    }


# ---------------------------------------------------------------- clustering

def cluster_segments(records, out_dir, min_id, cov, threads):
    """mmseqs easy-cluster over all dark segments. Returns rep -> [member names]."""
    if not shutil.which("mmseqs"):
        print("[cluster] mmseqs not on PATH - skipping the homology test",
              file=sys.stderr)
        return None
    with tempfile.TemporaryDirectory() as td:
        fa = os.path.join(td, "dark.faa")
        with open(fa, "w") as fh:
            for name, seq in records:
                fh.write(f">{name}\n{seq}\n")
        prefix = os.path.join(td, "clu")
        # Default cov-mode (0, both sequences covered) is the right rule for
        # clustering homologous regions. cov-mode 1 asks only that the target be
        # covered, which lets a short fragment join a long representative.
        cmd = ["mmseqs", "easy-cluster", fa, prefix, os.path.join(td, "tmp"),
               "--min-seq-id", str(min_id), "-c", str(cov), "-v", "1"]
        if threads:
            cmd += ["--threads", str(threads)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            print(f"[cluster] mmseqs failed ({proc.returncode})\n{proc.stderr[-600:]}",
                  file=sys.stderr)
            return None
        clusters = defaultdict(list)
        with open(prefix + "_cluster.tsv") as fh:
            for line in fh:
                rep, member = line.rstrip("\n").split("\t")[:2]
                clusters[rep].append(member)
    return dict(clusters)


# ---------------------------------------------------------------- report

def classify_clusters(multi, seg_owner, seg_protein):
    """Count clusters per subfamily pair, and which cross-pairs are evidence.

    Two subfamilies can be different repeat positions of one protein set. A
    cluster joining those is guaranteed by construction and is not evidence of a
    shared region; only a cross-subfamily cluster drawn from proteins that do not
    overlap counts as informative.
    """
    pair, informative = Counter(), Counter()
    for _rep, members in multi.items():
        by_fam = defaultdict(set)
        for m in members:
            by_fam[seg_owner[m]].add(seg_protein[m])
        fams = sorted(by_fam)
        for i in range(len(fams)):
            for j in range(i, len(fams)):
                a, b = fams[i], fams[j]
                pair[(a, b)] += 1
                if a != b and not (by_fam[a] & by_fam[b]):
                    informative[(a, b)] += 1
    return pair, informative



def summarize(chosen, groups, seqs, envelopes, control, args):
    rows, records, seg_owner, seg_protein = [], [], {}, {}

    for name in chosen:
        proteins = sorted({k for k in groups[name] if k in seqs})
        if not proteins:
            continue
        tag = "CONTROL" if name == control else "test"
        tot_len = tot_dark = 0
        seg_lens, lowfracs, ents, comps = [], [], [], []

        for i, key in enumerate(proteins):
            seq = seqs[key]
            spans = envelopes.get(key, [])
            annotated = sum(hi - lo + 1 for lo, hi in spans)
            tot_len += len(seq)
            segs = dark_segments(seq, spans, args.min_segment)
            for j, (lo, hi, sub) in enumerate(segs):
                tot_dark += len(sub)
                seg_lens.append(len(sub))
                low, ent = complexity_profile(sub)
                lowfracs.append(low)
                ents.append(ent)
                comps.append(composition(sub))
                segname = f"{name[:28]}|{key[0][:12]}|{key[1]}|{lo}-{hi}"
                records.append((segname, sub))
                seg_owner[segname] = name
                seg_protein[segname] = key
            rows.append({
                "subfamily": name, "role": tag, "species": key[0], "protein": key[1],
                "length": len(seq), "annotated": annotated,
                "dark": len(seq) - annotated,
                "pct_annotated": f"{100.0 * annotated / max(1, len(seq)):.1f}",
                "n_segments": len(segs),
            })

        print()
        print(f"{name}   [{tag}]")
        print(f"  {len(proteins)} proteins, {tot_len} residues total")
        pct = 100.0 * (tot_len - tot_dark) / max(1, tot_len)
        print(f"  Pfam explains {pct:.0f}% of the residues; "
              f"{100 - pct:.0f}% sits in {len(seg_lens)} dark segments "
              f">= {args.min_segment} aa")
        if seg_lens:
            sl = sorted(seg_lens)
            print(f"  segment length median {sl[len(sl) // 2]} aa "
                  f"(range {sl[0]}-{sl[-1]})")
            mean_low = sum(lowfracs) / len(lowfracs)
            mean_ent = sum(ents) / len(ents)
            dis = sum(c["disorder_promoting"] for c in comps) / len(comps)
            aro = sum(c["aromatic"] for c in comps) / len(comps)
            cys = sum(c["cysteine"] for c in comps) / len(comps)
            print(f"  windowed entropy {mean_ent:.2f} bits "
                  f"(max 4.32; {100 * mean_low:.0f}% of windows below "
                  f"{LOW_COMPLEXITY_BITS})")
            print(f"  composition: {100 * dis:.0f}% disorder-promoting (STNQGPAE), "
                  f"{100 * aro:.0f}% aromatic, {100 * cys:.1f}% Cys")
            verdict = ("looks low-complexity / disordered" if mean_low > 0.25 or dis > 0.52
                       else "composition looks like folded protein, not filler")
            print(f"  -> {verdict}")

    os.makedirs(args.out_dir, exist_ok=True)
    p1 = os.path.join(args.out_dir, "dark_regions.tsv")
    with open(p1, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "subfamily", "role", "species", "protein", "length",
            "annotated", "dark", "pct_annotated", "n_segments"])
        w.writeheader()
        w.writerows(rows)
    p2 = os.path.join(args.out_dir, "dark_segments.faa")
    with open(p2, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")
    print()
    print(f"wrote {p1}")
    print(f"wrote {p2}  ({len(records)} segments)")

    if args.skip_cluster:
        return
    print()
    print("=" * 68)
    print(f"do the dark regions align to each other?  "
          f"(mmseqs, {int(100 * args.min_id)}% identity, "
          f"{int(100 * args.coverage)}% coverage of the shorter)")
    clusters = cluster_segments(records, args.out_dir, args.min_id,
                                args.coverage, args.threads)
    if clusters is None:
        return
    write_clusters(clusters, seg_owner, seg_protein, dict(records),
                   args.out_dir, args.top_clusters)

    multi = {r: m for r, m in clusters.items() if len(m) > 1}
    print(f"  {len(records)} segments -> {len(clusters)} clusters; "
          f"{len(multi)} cluster(s) hold more than one segment")
    if not multi:
        print("  -> every dark region is unique. Not a novel shared domain, and")
        print("     not a repeat family either.")
        return

    # Two subfamilies can be different repeat positions of the SAME proteins, in
    # which case a cluster joining them is guaranteed and means nothing. Only a
    # cross-subfamily cluster built from DISJOINT proteins is evidence.
    pair, informative = classify_clusters(multi, seg_owner, seg_protein)
    print()
    print("  clusters by the subfamilies they join:")
    for (a, b), n in pair.most_common():
        if a == b:
            print(f"    within  {a[:40]:<40} {n}")
        else:
            note = (f"{informative[(a, b)]} on distinct proteins"
                    if informative[(a, b)] else "same proteins - expected")
            print(f"    ACROSS  {a[:40]:<40} {n}")
            print(f"            {b[:40]:<40} ({note})")
    biggest = max(multi.items(), key=lambda kv: len(kv[1]))
    print()
    print(f"  largest cluster: {len(biggest[1])} segments, "
          f"{len({seg_owner[m] for m in biggest[1]})} subfamily/ies")

    cross_total = sum(n for (a, b), n in pair.items() if a != b)
    cross_info = sum(informative.values())
    if cross_info:
        print(f"  -> {cross_info} cluster(s) join different subfamilies on proteins "
              f"that do not overlap.")
        print("     The dark region is genuinely shared and Pfam has no model for it.")
    elif cross_total:
        print(f"  -> all {cross_total} cross-subfamily cluster(s) come from "
              f"subfamilies that share proteins")
        print("     (different repeat positions of one channel), so they say nothing.")
        print("     On disjoint proteins: no sharing between families.")
    else:
        print("  -> dark regions resemble others in their own subfamily only. "
              "Shared within each family, not between them.")


# ------------------------------------------------------------ cluster output

def _coords(segname):
    """Segment names end in '|<from>-<to>'. Returns (from, to) or None."""
    try:
        lo, hi = segname.rsplit("|", 1)[1].split("-")
        return int(lo), int(hi)
    except (IndexError, ValueError):
        return None


def write_clusters(clusters, seg_owner, seg_protein, seq_of, out_dir, top_n):
    """Save every cluster, and the largest few as their own FASTA.

    The big clusters are the point of the exercise. A conserved region with no
    Pfam model is exactly what you would hand to a profile-profile search or a
    structure predictor, so it has to survive the run rather than vanish with
    the temporary directory mmseqs ran in.
    """
    ranked = sorted(clusters.items(), key=lambda kv: -len(kv[1]))
    path = os.path.join(out_dir, "dark_clusters.tsv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["cluster", "size", "segment", "subfamily", "species",
                    "protein", "seg_from", "seg_to", "length"])
        for i, (_rep, members) in enumerate(ranked, 1):
            for m in members:
                sp, pr = seg_protein.get(m, ("", ""))
                co = _coords(m) or ("", "")
                w.writerow([i, len(members), m, seg_owner.get(m, ""), sp, pr,
                            co[0], co[1], len(seq_of.get(m, ""))])
    print(f"  wrote {path}")

    print()
    print("  largest clusters:")
    written = []
    for i, (_rep, members) in enumerate(ranked[:top_n], 1):
        if len(members) < 2:
            break
        fams = sorted({seg_owner.get(m, "") for m in members})
        species = sorted({seg_protein.get(m, ("", ""))[0] for m in members})
        prots = {seg_protein.get(m, ("", "")) for m in members}
        lens = sorted(len(seq_of.get(m, "")) for m in members)
        print(f"    #{i}  {len(members)} segments from {len(prots)} proteins, "
              f"{len(species)} species, {len(fams)} subfamily/ies")
        print(f"        median segment {lens[len(lens) // 2]} aa "
              f"(range {lens[0]}-{lens[-1]})")
        print(f"        {fams[0][:62]}")
        fa = os.path.join(out_dir, f"dark_cluster_{i}.faa")
        with open(fa, "w") as fh:
            for m in members:
                fh.write(">%s\n%s\n" % (m, seq_of.get(m, "")))
        written.append(fa)
    for fa in written:
        print(f"  wrote {fa}")
    if written:
        print()
        print("  Those are conserved regions that Pfam has no model for. The next")
        print("  step is outside this pipeline: a profile-profile search (HHpred)")
        print("  or a structure prediction on one representative of each.")


# ---------------------------------------------------------------- self-test

def self_test():
    print("self-test (no mmseqs, no proteomes):")
    ok_all = True

    seq = "A" * 300
    segs = dark_segments(seq, [(101, 200)], 60)
    ok = len(segs) == 2 and segs[0][:2] == (1, 100) and segs[1][:2] == (201, 300)
    print(f"  {'PASS' if ok else 'FAIL'}  one central domain leaves two flanks "
          f"({[s[:2] for s in segs]})")
    ok_all &= ok

    segs = dark_segments(seq, [(1, 250)], 60)
    ok = len(segs) == 0
    print(f"  {'PASS' if ok else 'FAIL'}  a 50 aa tail is below the 60 aa floor "
          f"and is dropped ({len(segs)})")
    ok_all &= ok

    # envelopes 50-150 and 140-260 overlap, so they cover 50-260 as one block.
    # The 1-49 flank is below the floor and goes; only the 261-400 tail survives.
    starts = [s[:2] for s in dark_segments("B" * 400, [(50, 150), (140, 260)], 60)]
    ok = starts == [(261, 400)]
    print(f"  {'PASS' if ok else 'FAIL'}  overlapping envelopes do not create a "
          f"phantom gap between them ({starts})")
    ok_all &= ok

    ok = abs(shannon("ACDEFGHIKLMNPQRSTVWY") - math.log2(20)) < 1e-9
    print(f"  {'PASS' if ok else 'FAIL'}  entropy of all 20 residues equals log2(20)")
    ok_all &= ok

    ok = shannon("AAAAAAAAAA") == 0.0
    print(f"  {'PASS' if ok else 'FAIL'}  entropy of a homopolymer is zero")
    ok_all &= ok

    low, _ = complexity_profile("QN" * 60)
    high, _ = complexity_profile("ACDEFGHIKLMNPQRSTVWY" * 6)
    ok = low == 1.0 and high == 0.0
    print(f"  {'PASS' if ok else 'FAIL'}  QN repeat reads low-complexity, "
          f"a diverse sequence does not ({low:.1f} vs {high:.1f})")
    ok_all &= ok

    comp = composition("STNQGPAE" * 10)
    ok = comp["disorder_promoting"] == 1.0 and comp["aromatic"] == 0.0
    print(f"  {'PASS' if ok else 'FAIL'}  composition counts the right residues")
    ok_all &= ok

    with tempfile.TemporaryDirectory() as td:
        hits = os.path.join(td, "hits.tsv")
        with open(hits, "w") as fh:
            fh.write("species\tprotein\tfamily\tenv_from\tenv_to\n")
            # hits.tsv stores species with a SPACE; tips use an underscore
            fh.write("Sp a\tP1\tIon_trans\t100\t200\n")
            fh.write("Sp a\tP1\tIon_trans_2\t190\t260\n")   # overlaps, must merge
            fh.write("Sp b\tP9\tIon_trans\t10\t50\n")       # not wanted
        env = load_envelopes(hits, {("Sp_a", "P1")})
        ok = env == {("Sp_a", "P1"): [(100, 260)]}
        print(f"  {'PASS' if ok else 'FAIL'}  space-named species in hits.tsv join "
              f"underscore-named tips, envelopes merge ({env})")
        ok_all &= ok

    # regression: two subfamilies that are repeat positions of ONE protein set
    # must not be reported as sharing a dark region.
    owner = {"s1": "FAM_A", "s2": "FAM_B", "s3": "FAM_A", "s4": "FAM_B"}
    same_prot = {"s1": ("Sp", "P1"), "s2": ("Sp", "P1"),
                 "s3": ("Sp", "P2"), "s4": ("Sp", "P2")}
    pair, info = classify_clusters({"r": ["s1", "s2"]}, owner, same_prot)
    ok = pair[("FAM_A", "FAM_B")] == 1 and sum(info.values()) == 0
    print(f"  {'PASS' if ok else 'FAIL'}  cross-subfamily cluster on the SAME protein "
          f"is counted but not called evidence")
    ok_all &= ok

    diff_prot = {"s1": ("Sp", "P1"), "s2": ("Sp", "P2")}
    pair, info = classify_clusters({"r": ["s1", "s2"]}, owner, diff_prot)
    ok = info[("FAM_A", "FAM_B")] == 1
    print(f"  {'PASS' if ok else 'FAIL'}  cross-subfamily cluster on DISTINCT proteins "
          f"is called evidence")
    ok_all &= ok

    print("all passed" if ok_all else "SOMETHING FAILED")
    return 0 if ok_all else 1


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--annotation", default="results/tree_annotation.tsv")
    ap.add_argument("--hits", default="work/hits.tsv")
    ap.add_argument("--proteome-dir", default="work/proteomes")
    ap.add_argument("--out-dir", default="results")
    ap.add_argument("--top", type=int, default=4)
    ap.add_argument("--subfamily", action="append", default=[])
    ap.add_argument("--control", default="")
    ap.add_argument("--min-segment", type=int, default=MIN_SEGMENT)
    ap.add_argument("--min-id", type=float, default=0.30)
    ap.add_argument("--coverage", type=float, default=0.50)
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--top-clusters", type=int, default=3,
                    help="write this many of the largest clusters as FASTA")
    ap.add_argument("--skip-cluster", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return self_test()
    for path in (args.annotation, args.hits):
        if not os.path.exists(path):
            print(f"missing: {path}", file=sys.stderr)
            return 1

    control = args.control
    if control and control not in args.subfamily:
        args.subfamily.append(control)

    groups = load_subfamilies(args.annotation)
    by_size = sorted(groups.items(), key=lambda kv: -len(kv[1]))
    chosen = [n for n, _ in by_size[:args.top]]
    for n in args.subfamily:
        if n not in groups:
            print(f"[warn] not in annotation: {n}", file=sys.stderr)
        elif n not in chosen:
            chosen.append(n)

    wanted = {k for n in chosen for k in groups[n]}
    seqs = {}
    for species in sorted({sp for sp, _ in wanted}):
        path = os.path.join(args.proteome_dir, f"{species}.faa")
        if not os.path.exists(path):
            print(f"[warn] no proteome for {species}", file=sys.stderr)
            continue
        names = {p for sp, p in wanted if sp == species}
        for name, seq in read_fasta(path):
            if name in names:
                seqs[(species, name)] = seq
    if not seqs:
        print("no sequences loaded", file=sys.stderr)
        return 1

    envelopes = load_envelopes(args.hits, set(seqs))

    # A join that matches nothing produces output that looks like a finding:
    # every protein comes back 100% dark. Refuse to report that as a result.
    matched = sum(1 for k in seqs if k in envelopes)
    if matched == 0:
        ex_seq = sorted(seqs)[0]
        with open(args.hits) as fh:
            ex_hit = next(csv.DictReader(fh, delimiter="\t"), {})
        print("\nABORTING: not one of the {} proteins matched a row in {}.\n"
              "Every protein would be reported as 100% unannotated, which would be\n"
              "a bug, not a result.\n"
              "  protein key from the annotation: {}\n"
              "  first row of the hits file     : {}\n"
              "Check that the species and protein columns use the same naming."
              .format(len(seqs), args.hits, ex_seq,
                      (ex_hit.get("species"), ex_hit.get("protein"))),
              file=sys.stderr)
        return 1
    if matched < len(seqs):
        print(f"[warn] {len(seqs) - matched} of {len(seqs)} proteins have no "
              f"channel envelope in {args.hits}; those are reported as fully dark",
              file=sys.stderr)

    summarize(chosen, groups, seqs, envelopes, control, args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
