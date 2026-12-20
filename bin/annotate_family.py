#!/usr/bin/env python3
"""What else is in these proteins?

The channel scan only asked about the families in config/channel_families.tsv.
A protein labelled "single 6TM" is single-6TM *with respect to those 43 profiles*
- it may carry any number of other domains that were never looked for. If the
members of an expanded subfamily share an accessory domain, that domain is the
best available clue to what the family does.

This takes the full-length proteins behind chosen subfamilies, scans them against
the whole of Pfam-A at gathering thresholds, and reports what comes back besides
the channel domain itself.

Two things make the result interpretable rather than a pile of hits:

  - A named control subfamily is annotated alongside the test ones. The K+
    subfamily is the right control: we know what it is, so whatever it carries is
    the background expectation for "an ordinary fungal channel protein".
  - Frequency is reported per subfamily, so "all 24 proteins have it" reads
    differently from "3 of 24 do".

The HMM file is streamed as the query set, not loaded, so memory stays flat
regardless of how big Pfam is. It is still ~20k profiles: expect minutes.
"""
import argparse
import csv
import gzip
import os
import sys
import tempfile
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compat import as_str  # noqa: E402

try:
    import pyhmmer
except ImportError:
    pyhmmer = None

# Families that ARE the channel. Finding these is not news; they are what the
# subfamily was defined by. Everything else is an accessory domain.
CHANNEL_CORE = {"Ion_trans", "Ion_trans_2", "Ion_tran_2"}


# ---------------------------------------------------------------- inputs

def read_fasta(path):
    """Yield (name, seq). Name is the first whitespace-delimited token."""
    name, chunks = None, []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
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
    """subfamily -> ordered list of (species, protein, tip).

    tree_annotation.tsv has one row per tree tip (a stage-1 representative
    domain), named Species__Protein__repeatindex.
    """
    groups = defaultdict(list)
    with open(annotation_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tip = row["tip"]
            parts = tip.split("__")
            if len(parts) < 2:
                continue
            groups[row["subfamily"]].append((parts[0], parts[1], tip))
    return groups


def choose_subfamilies(groups, top, explicit):
    """The N largest, plus any named outright. Order: size desc, explicit last."""
    by_size = sorted(groups.items(), key=lambda kv: -len(kv[1]))
    chosen = [name for name, _ in by_size[:top]]
    for name in explicit:
        if name not in groups:
            print(f"[warn] subfamily not found in annotation: {name}", file=sys.stderr)
        elif name not in chosen:
            chosen.append(name)
    return chosen


def collect_proteins(groups, chosen, proteome_dir):
    """(species, protein) -> sequence, for every protein in the chosen subfamilies.

    One protein can sit in several subfamilies (different repeat indices of the
    same Cav-fold channel), so it is fetched once and shared.
    """
    wanted = defaultdict(set)
    for name in chosen:
        for species, protein, _ in groups[name]:
            wanted[species].add(protein)

    seqs, missing = {}, []
    for species, proteins in sorted(wanted.items()):
        path = os.path.join(proteome_dir, f"{species}.faa")
        if not os.path.exists(path):
            missing.extend((species, p) for p in sorted(proteins))
            continue
        found = set()
        for name, seq in read_fasta(path):
            if name in proteins:
                seqs[(species, name)] = seq
                found.add(name)
        missing.extend((species, p) for p in sorted(proteins - found))
    return seqs, missing


# ---------------------------------------------------------------- scan

def stream_profiles(pfam_path, note_every=2000):
    """Yield Pfam HMMs that carry gathering thresholds, reporting progress."""
    n = 0
    with pyhmmer.plan7.HMMFile(pfam_path) as fh:
        for hmm in fh:
            n += 1
            if note_every and n % note_every == 0:
                print(f"[scan] {n} profiles read", file=sys.stderr)
            if hmm.cutoffs.gathering_available():
                yield hmm
    print(f"[scan] {n} profiles read (done)", file=sys.stderr)


def scan_proteins(seqs, pfam_path, cpus):
    """Return key -> list of domain dicts, for every protein, against all of Pfam."""
    alphabet = pyhmmer.easel.Alphabet.amino()
    keys = sorted(seqs)
    digital = []
    for i, key in enumerate(keys):
        clean = "".join(c for c in seqs[key].upper() if c.isalpha())
        digital.append(
            pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=clean).digitize(alphabet)
        )
    block = pyhmmer.easel.DigitalSequenceBlock(alphabet, digital)

    hits_by_protein = defaultdict(list)
    for top in pyhmmer.hmmsearch(stream_profiles(pfam_path), block,
                                 cpus=cpus, bit_cutoffs="gathering"):
        family = as_str(top.query.name)
        acc = as_str(top.query.accession) or ""
        desc = as_str(top.query.description) or ""
        for hit in top:
            if not hit.included:
                continue
            key = keys[int(as_str(hit.name))]
            for dom in hit.domains:
                if not dom.included:
                    continue
                hits_by_protein[key].append({
                    "family": family,
                    "accession": acc.split(".")[0],
                    "description": desc,
                    "env_from": dom.env_from,
                    "env_to": dom.env_to,
                    "bitscore": dom.score,
                })
    return hits_by_protein


def dedupe(domains):
    """Drop overlapping envelopes of the same family, keeping the best score.

    Same rule as architecture.dedupe_domains: Pfam reports several envelopes per
    real repeat, and counting those naively invents repeats that are not there.
    """
    kept = []
    for dom in sorted(domains, key=lambda d: -d["bitscore"]):
        clash = False
        for k in kept:
            if k["family"] != dom["family"]:
                continue
            lo = max(k["env_from"], dom["env_from"])
            hi = min(k["env_to"], dom["env_to"])
            if hi < lo:
                continue
            shorter = min(k["env_to"] - k["env_from"], dom["env_to"] - dom["env_from"]) + 1
            if shorter > 0 and (hi - lo + 1) / shorter > 0.5:
                clash = True
                break
        if not clash:
            kept.append(dom)
    return sorted(kept, key=lambda d: d["env_from"])


def architecture_string(domains):
    """N-to-C domain order, repeats collapsed to xN."""
    out, run, last = [], 0, None
    for dom in domains:
        if dom["family"] == last:
            run += 1
        else:
            if last is not None:
                out.append(last if run == 1 else f"{last}x{run}")
            last, run = dom["family"], 1
    if last is not None:
        out.append(last if run == 1 else f"{last}x{run}")
    return " + ".join(out) if out else "-"


# ---------------------------------------------------------------- report

def summarize(groups, chosen, seqs, hits, control, out_dir):
    per_protein, accessory_rows = [], []

    for name in chosen:
        members = groups[name]
        proteins = sorted({(sp, pr) for sp, pr, _ in members})
        present = [k for k in proteins if k in seqs]
        species = sorted({sp for sp, _ in present})

        acc_counts, acc_meta, arch_counts, bare = Counter(), {}, Counter(), 0
        for key in present:
            doms = dedupe(hits.get(key, []))
            arch = architecture_string(doms)
            arch_counts[arch] += 1
            extras = sorted({d["family"] for d in doms if d["family"] not in CHANNEL_CORE})
            if not extras:
                bare += 1
            for fam in extras:
                acc_counts[fam] += 1
                meta = next(d for d in doms if d["family"] == fam)
                acc_meta[fam] = (meta["accession"], meta["description"])
            per_protein.append({
                "subfamily": name, "species": key[0], "protein": key[1],
                "length": len(seqs[key]), "architecture": arch,
                "accessory": ";".join(extras) if extras else "-",
            })

        tag = "CONTROL" if name == control else "test"
        print()
        print(f"{name}   [{tag}]")
        print(f"  {len(members)} tree tips, {len(present)} distinct proteins, "
              f"{len(species)} species"
              + (f", {len(proteins) - len(present)} proteins unreadable" if len(present) != len(proteins) else ""))
        if not present:
            print("  nothing to annotate")
            continue

        lens = sorted(len(seqs[k]) for k in present)
        print(f"  protein length median {lens[len(lens) // 2]} aa "
              f"(range {lens[0]}-{lens[-1]})")
        print(f"  no accessory domain at all: {bare}/{len(present)} proteins")

        if acc_counts:
            print("  accessory domains:")
            for fam, n in acc_counts.most_common(12):
                acc, desc = acc_meta[fam]
                pct = 100.0 * n / len(present)
                print(f"    {acc:<9} {fam:<20} {n:>3}/{len(present)} ({pct:>3.0f}%)  {desc[:44]}")
                accessory_rows.append({
                    "subfamily": name, "role": tag, "accession": acc, "family": fam,
                    "n_proteins": n, "n_total": len(present),
                    "pct": f"{pct:.0f}", "description": desc,
                })
        else:
            print("  accessory domains: none above Pfam gathering thresholds")

        print("  architectures:")
        for arch, n in arch_counts.most_common(5):
            print(f"    {n:>3}x  {arch}")

    os.makedirs(out_dir, exist_ok=True)
    p1 = os.path.join(out_dir, "family_annotation.tsv")
    with open(p1, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "subfamily", "species", "protein", "length", "architecture", "accessory"])
        w.writeheader()
        w.writerows(per_protein)
    p2 = os.path.join(out_dir, "family_accessory.tsv")
    with open(p2, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "subfamily", "role", "accession", "family",
            "n_proteins", "n_total", "pct", "description"])
        w.writeheader()
        w.writerows(accessory_rows)
    print()
    print(f"wrote {p1}")
    print(f"wrote {p2}")

    tested = [n for n in chosen if n != control]
    if control in chosen and tested:
        ctrl = {r["family"] for r in accessory_rows if r["subfamily"] == control}
        for name in tested:
            own = {r["family"] for r in accessory_rows
                   if r["subfamily"] == name and int(r["pct"]) >= 50}
            unique = sorted(own - ctrl)
            print()
            print(f"in >=50% of {name} but absent from the control:")
            print("  " + (", ".join(unique) if unique else
                          "nothing - same accessory complement as an ordinary channel"))


# ---------------------------------------------------------------- self-test

def self_test():
    print("self-test (no Pfam, no proteomes):")
    ok_all = True

    doms = [
        {"family": "Ion_trans", "env_from": 10, "env_to": 200, "bitscore": 90.0},
        {"family": "Ion_trans", "env_from": 20, "env_to": 190, "bitscore": 40.0},
        {"family": "Ank_2", "env_from": 300, "env_to": 400, "bitscore": 55.0},
    ]
    kept = dedupe(doms)
    ok = len(kept) == 2 and [d["family"] for d in kept] == ["Ion_trans", "Ank_2"]
    print(f"  {'PASS' if ok else 'FAIL'}  overlapping same-family envelopes collapse "
          f"({len(doms)} -> {len(kept)})")
    ok_all &= ok

    two_repeats = [
        {"family": "Ion_trans", "env_from": 10, "env_to": 100, "bitscore": 50.0},
        {"family": "Ion_trans", "env_from": 160, "env_to": 250, "bitscore": 50.0},
    ]
    kept = dedupe(two_repeats)
    ok = len(kept) == 2
    print(f"  {'PASS' if ok else 'FAIL'}  genuinely separate repeats are both kept "
          f"({len(kept)})")
    ok_all &= ok

    arch = architecture_string(dedupe([
        {"family": "Ion_trans", "env_from": 10, "env_to": 100, "bitscore": 50.0},
        {"family": "Ion_trans", "env_from": 160, "env_to": 250, "bitscore": 50.0},
        {"family": "PKD_channel", "env_from": 300, "env_to": 380, "bitscore": 50.0},
    ]))
    ok = arch == "Ion_transx2 + PKD_channel"
    print(f"  {'PASS' if ok else 'FAIL'}  repeats collapse in the architecture string "
          f"({arch})")
    ok_all &= ok

    ok = architecture_string([]) == "-"
    print(f"  {'PASS' if ok else 'FAIL'}  a protein with no domains renders as '-'")
    ok_all &= ok

    with tempfile.TemporaryDirectory() as td:
        ann = os.path.join(td, "ann.tsv")
        with open(ann, "w") as fh:
            fh.write("tip\tspecies\tsubfamily\tarchitecture\n")
            for i in range(5):
                fh.write(f"Gigaspora_margarita__P{i}__0\tGigaspora_margarita\tBIG\tsingle 6TM\n")
            fh.write("Allomyces_macrogynus__K1__0\tAllomyces_macrogynus\tSMALL\tsingle 6TM\n")
        groups = load_subfamilies(ann)
        ok = len(groups["BIG"]) == 5 and len(groups["SMALL"]) == 1
        print(f"  {'PASS' if ok else 'FAIL'}  annotation grouped by subfamily "
              f"(BIG={len(groups['BIG'])}, SMALL={len(groups['SMALL'])})")
        ok_all &= ok

        chosen = choose_subfamilies(groups, 1, ["SMALL"])
        ok = chosen == ["BIG", "SMALL"]
        print(f"  {'PASS' if ok else 'FAIL'}  largest first, named control appended "
              f"({chosen})")
        ok_all &= ok

        ok = choose_subfamilies(groups, 1, ["BIG"]) == ["BIG"]
        print(f"  {'PASS' if ok else 'FAIL'}  naming an already-chosen subfamily "
              f"does not duplicate it")
        ok_all &= ok

        with open(os.path.join(td, "Gigaspora_margarita.faa"), "w") as fh:
            for i in range(4):          # P4 deliberately absent
                fh.write(f">P{i} some protein\nMKV\nWWWW\n")
        seqs, missing = collect_proteins(groups, ["BIG"], td)
        ok = len(seqs) == 4 and missing == [("Gigaspora_margarita", "P4")]
        print(f"  {'PASS' if ok else 'FAIL'}  proteins loaded, absent ones reported "
              f"({len(seqs)} found, {len(missing)} missing)")
        ok_all &= ok

        ok = seqs[("Gigaspora_margarita", "P0")] == "MKVWWWW"
        print(f"  {'PASS' if ok else 'FAIL'}  multi-line FASTA joined "
              f"({seqs[('Gigaspora_margarita', 'P0')]})")
        ok_all &= ok

    print("all passed" if ok_all else "SOMETHING FAILED")
    return 0 if ok_all else 1


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--annotation", default="results/tree_annotation.tsv")
    ap.add_argument("--proteome-dir", default="work/proteomes")
    ap.add_argument("--pfam", default="work/pfam/Pfam-A.hmm.gz")
    ap.add_argument("--out-dir", default="results")
    ap.add_argument("--top", type=int, default=3,
                    help="annotate the N largest subfamilies (default 3)")
    ap.add_argument("--subfamily", action="append", default=[],
                    help="also annotate this subfamily by name; repeatable")
    ap.add_argument("--control", default="",
                    help="treat this subfamily as the known-function control")
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return self_test()
    if pyhmmer is None:
        print("pyhmmer is not installed: pip install pyhmmer", file=sys.stderr)
        return 1

    for path in (args.annotation, args.pfam):
        if not os.path.exists(path):
            print(f"missing: {path}", file=sys.stderr)
            return 1

    control = args.control
    if control and control not in args.subfamily:
        args.subfamily.append(control)

    groups = load_subfamilies(args.annotation)
    if not groups:
        print("no subfamilies in the annotation file", file=sys.stderr)
        return 1
    chosen = choose_subfamilies(groups, args.top, args.subfamily)
    print(f"annotating {len(chosen)} subfamilies against all of Pfam-A")
    for name in chosen:
        print(f"  {name}  ({len(groups[name])} tips)")

    seqs, missing = collect_proteins(groups, chosen, args.proteome_dir)
    if missing:
        print(f"[warn] {len(missing)} proteins could not be read from "
              f"{args.proteome_dir}", file=sys.stderr)
        for sp, pr in missing[:8]:
            print(f"        {sp} {pr}", file=sys.stderr)
    if not seqs:
        print("no protein sequences loaded", file=sys.stderr)
        return 1
    print(f"{len(seqs)} proteins to scan; streaming Pfam profiles "
          f"(this takes a few minutes)")

    hits = scan_proteins(seqs, args.pfam, args.cpus)
    summarize(groups, chosen, seqs, hits, control, args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
