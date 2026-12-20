#!/usr/bin/env python3
"""Is one channel family exploding, or is the expansion broad?

Gigaspora margarita carries ~2.5x background channel genes and 81% of its
candidates are lone 6TM domains. That is consistent with two very different
histories: one subfamily that radiated, or a broad enrichment across many
channel types. A count cannot tell them apart. Sequence relationships can.

Stages:
  domains   extract the Ion_trans domain envelopes from every proteome
  cluster   de-duplicate at 95%, then cluster the representatives at a
            family-level identity to get subfamilies (needs mmseqs2)
  tree      align the representatives to the Ion_trans HMM and build a tree
            (pip-only: pyhmmer + veryfasttree)

Read the per-species table at the end. A species whose domains sit in few
subfamilies, most of them in one, had a subfamily radiate. A species whose
domains spread across many subfamilies has a broad complement.

Usage:
  phylogeny.py --hits work/hits.tsv --proteomes work/proteomes \
      --hmm work/profiles/channelome.hmm [--family Ion_trans] \
      [--min-seq-id 0.30] [--out-dir results] [--skip-tree]
  phylogeny.py --self-test
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compat import as_str  # noqa: E402

DEDUPE_ID = 0.95


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def slug(species):
    return species.replace(" ", "_")


def find_proteome(proteome_dir, species):
    for ext in (".faa", ".faa.gz", ".fa", ".fa.gz", ".fasta", ".fasta.gz"):
        p = os.path.join(proteome_dir, slug(species) + ext)
        if os.path.exists(p):
            return p
    return None


def read_fasta(path):
    """Yield (id, seq). Streams, joins multi-line records."""
    pid, buf = None, []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if pid is not None:
                    yield pid, "".join(buf)
                pid, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if pid is not None:
        yield pid, "".join(buf)


def extract_domains(hits_path, proteome_dir, family, keep, out_fasta):
    """Write one record per domain envelope. Returns (n_written, per_species)."""
    wanted = defaultdict(list)          # species -> [(protein, from, to)]
    with open(hits_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["family"] != family:
                continue
            sp, p = row["species"], row["protein"]
            if keep is not None and (sp, p) not in keep:
                continue
            wanted[sp].append((p, int(row["env_from"]), int(row["env_to"])))

    n, per_species = 0, Counter()
    with open(out_fasta, "w") as out:
        for species in sorted(wanted):
            path = find_proteome(proteome_dir, species)
            if not path:
                print(f"[skip] {species}: no proteome FASTA", file=sys.stderr)
                continue
            by_prot = defaultdict(list)
            for p, a, b in wanted[species]:
                by_prot[p].append((a, b))
            seqs = dict(read_fasta(path))
            for p, spans in by_prot.items():
                seq = seqs.get(p)
                if not seq:
                    continue
                for i, (a, b) in enumerate(sorted(spans)):
                    sub = seq[a - 1:b]          # HMMER envelopes are 1-based inclusive
                    if len(sub) < 30:
                        continue
                    out.write(f">{slug(species)}__{p}__{i}\n{sub}\n")
                    n += 1
                    per_species[species] += 1
    return n, per_species


def species_of(tip):
    return tip.split("__")[0].replace("_", " ")


def run_mmseqs(fasta, prefix, tmpdir, min_seq_id, coverage, sensitivity=None):
    cmd = ["mmseqs", "easy-cluster", fasta, prefix, tmpdir,
           "--min-seq-id", str(min_seq_id), "-c", str(coverage)]
    if sensitivity is not None:
        cmd += ["-s", str(sensitivity), "--cluster-reassign", "1"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    ctsv = prefix + "_cluster.tsv"
    if proc.returncode != 0 or not os.path.exists(ctsv):
        raise RuntimeError(f"mmseqs failed ({proc.returncode})\n{proc.stderr[-800:]}")
    return ctsv, prefix + "_rep_seq.fasta"


def parse_clusters(path):
    """representative -> [members]."""
    clusters = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                clusters[parts[0]].append(parts[1])
    return clusters


def distribution(clusters, raw_counts=None):
    """Per-species spread across subfamilies, plus subfamily composition.

    NOTE on what is counted. The subfamily clustering runs on the 95%
    representatives, not on the raw envelopes, so every count here is a count
    of REPRESENTATIVES. `raw_counts` carries the pre-dedupe totals so the two
    are reported side by side and cannot be confused: Gigaspora, for example,
    has 112 raw Ion_trans envelopes and 85 representatives.
    """
    sp_to_clusters = defaultdict(Counter)       # species -> cluster -> count
    comp = {}                                    # cluster -> Counter(species)
    for rep, members in clusters.items():
        c = Counter(species_of(m) for m in members)
        comp[rep] = c
        for species, k in c.items():
            sp_to_clusters[species][rep] += k

    rows = []
    for species, cc in sp_to_clusters.items():
        total = sum(cc.values())
        largest = max(cc.values())
        rows.append({
            "species": species,
            "n_raw_domains": (raw_counts or {}).get(species, 0),
            "n_representatives": total,
            "n_subfamilies": len(cc),
            "largest_subfamily": largest,
            "pct_of_reps_in_largest": 100.0 * largest / total if total else 0.0,
        })
    rows.sort(key=lambda r: -r["n_representatives"])
    return rows, comp


def build_tree(rep_fasta, hmm_path, family, out_dir, cpus):
    import pyhmmer
    from pyhmmer import easel, plan7

    target = None
    with plan7.HMMFile(hmm_path) as fh:
        for hmm in fh:
            if as_str(hmm.name) == family:
                target = hmm
                break
    if target is None:
        raise RuntimeError(f"{family} not found in {hmm_path}")

    alphabet = easel.Alphabet.amino()
    with easel.SequenceFile(rep_fasta, digital=True, alphabet=alphabet) as sf:
        seqs = list(sf)
    if len(seqs) < 4:
        raise RuntimeError(f"only {len(seqs)} sequences - too few for a tree")

    msa = pyhmmer.hmmalign(target, seqs, trim=True, cpus=cpus)
    afa = os.path.join(out_dir, "domains.afa")
    with open(afa, "wb") as fh:
        msa.write(fh, "afa")

    import veryfasttree
    nwk = os.path.join(out_dir, "domains.nwk")
    veryfasttree.run(alignment=afa, out=nwk, lg=True, quiet=True, nopr=True,
                     threads=cpus if cpus else None)
    return afa, nwk, len(seqs)


def write_annotation(rep_fasta, clusters, proteins_tsv, out_path):
    """Tip -> species, subfamily, architecture. Load alongside the tree in iTOL."""
    arch = {}
    if os.path.exists(proteins_tsv):
        with open(proteins_tsv) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                arch[(row["species"], row["protein"])] = row["architecture"]
    member_to_rep = {m: rep for rep, members in clusters.items() for m in members}
    with open(out_path, "w") as out:
        out.write("tip\tspecies\tsubfamily\tarchitecture\n")
        for tip, _ in read_fasta(rep_fasta):
            sp = species_of(tip)
            protein = tip.split("__")[1] if "__" in tip else ""
            out.write(f"{tip}\t{sp}\t{member_to_rep.get(tip, tip)}\t"
                      f"{arch.get((sp, protein), '')}\n")


def self_test():
    print("self-test (no mmseqs, no proteomes):")
    ok_all = True
    with tempfile.TemporaryDirectory() as td:
        # envelope extraction uses 1-based inclusive coordinates
        fa = os.path.join(td, "p.faa")
        with open(fa, "w") as fh:
            fh.write(">prot1 desc\nABCDEFGHIJ\nKLMNOPQRST\n")
        seq = dict(read_fasta(fa))["prot1"]
        ok = seq == "ABCDEFGHIJKLMNOPQRST"
        print(f"  {'PASS' if ok else 'FAIL'}  multi-line FASTA joined ({seq})")
        ok_all &= ok
        sub = seq[5 - 1:9]
        ok = sub == "EFGHI"
        print(f"  {'PASS' if ok else 'FAIL'}  envelope 5..9 -> {sub} (want EFGHI)")
        ok_all &= ok

        # distribution: one species concentrated, one spread
        clusters = {
            "Gigaspora_margarita__g0__0": [f"Gigaspora_margarita__g{i}__0" for i in range(40)],
            "Gigaspora_margarita__g40__0": ["Gigaspora_margarita__g40__0"],
            "Neurospora_crassa__n0__0": ["Neurospora_crassa__n0__0"],
            "Neurospora_crassa__n1__0": ["Neurospora_crassa__n1__0"],
            "Neurospora_crassa__n2__0": ["Neurospora_crassa__n2__0"],
            "Neurospora_crassa__n3__0": ["Neurospora_crassa__n3__0"],
        }
        rows, comp = distribution(clusters, {"Gigaspora margarita": 60})
        by = {r["species"]: r for r in rows}
        g, n = by["Gigaspora margarita"], by["Neurospora crassa"]
        ok = g["n_subfamilies"] == 2 and round(g["pct_of_reps_in_largest"]) == 98
        print(f"  {'PASS' if ok else 'FAIL'}  concentrated species: {g['n_subfamilies']} subfamilies, "
              f"{g['pct_of_reps_in_largest']:.0f}% in largest (want 2, 98)")
        ok_all &= ok
        ok = n["n_subfamilies"] == 4 and round(n["pct_of_reps_in_largest"]) == 25
        print(f"  {'PASS' if ok else 'FAIL'}  spread species: {n['n_subfamilies']} subfamilies, "
              f"{n['pct_of_reps_in_largest']:.0f}% in largest (want 4, 25)")
        ok_all &= ok
        # raw and representative counts must stay distinguishable
        ok = g["n_raw_domains"] == 60 and g["n_representatives"] == 41
        print(f"  {'PASS' if ok else 'FAIL'}  raw {g['n_raw_domains']} vs reps "
              f"{g['n_representatives']} reported separately (want 60, 41)")
        ok_all &= ok

        biggest = max(comp.items(), key=lambda kv: sum(kv[1].values()))
        ok = sum(biggest[1].values()) == 40 and list(biggest[1]) == ["Gigaspora margarita"]
        print(f"  {'PASS' if ok else 'FAIL'}  largest subfamily is single-species, n=40")
        ok_all &= ok

        ok = species_of("Batrachochytrium_dendrobatidis__XP_1__0") == "Batrachochytrium dendrobatidis"
        print(f"  {'PASS' if ok else 'FAIL'}  species parsed back out of a tip name")
        ok_all &= ok

    print("all checks passed" if ok_all else "FAILURES")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", default="work/hits.tsv")
    ap.add_argument("--proteomes", default="work/proteomes")
    ap.add_argument("--hmm", default="work/profiles/channelome.hmm")
    ap.add_argument("--proteins", default="results/proteins.tsv")
    ap.add_argument("--family", default="Ion_trans")
    ap.add_argument("--min-seq-id", type=float, default=0.30,
                    help="family-level identity for subfamily clustering")
    ap.add_argument("--coverage", type=float, default=0.5)
    ap.add_argument("--out-dir", default="results")
    ap.add_argument("--cpus", type=int, default=0)
    ap.add_argument("--skip-tree", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        sys.exit(self_test())
    if not shutil.which("mmseqs"):
        sys.exit("mmseqs not found on PATH. conda install -c bioconda mmseqs2")

    os.makedirs(args.out_dir, exist_ok=True)

    keep = None
    if os.path.exists(args.proteins):
        keep = set()
        with open(args.proteins) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["pore_forming"] == "1":
                    keep.add((row["species"], row["protein"]))

    dom_fa = os.path.join(args.out_dir, "domains.faa")
    n, per_species = extract_domains(args.hits, args.proteomes, args.family, keep, dom_fa)
    print(f"[domains] {n} {args.family} envelopes from {len(per_species)} species -> {dom_fa}",
          file=sys.stderr)
    if n < 4:
        sys.exit("too few domains to analyse")

    with tempfile.TemporaryDirectory() as td:
        print(f"[cluster] de-duplicating at {DEDUPE_ID:.0%}", file=sys.stderr)
        _, rep_fa = run_mmseqs(dom_fa, os.path.join(td, "dedup"),
                               os.path.join(td, "t1"), DEDUPE_ID, 0.8)
        n_rep = sum(1 for _ in read_fasta(rep_fa))
        print(f"[cluster] {n} -> {n_rep} representatives", file=sys.stderr)

        print(f"[cluster] subfamilies at {args.min_seq_id:.0%} identity", file=sys.stderr)
        ctsv, sub_rep = run_mmseqs(rep_fa, os.path.join(td, "fam"),
                                   os.path.join(td, "t2"), args.min_seq_id,
                                   args.coverage, sensitivity=7.5)
        clusters = parse_clusters(ctsv)
        rows, comp = distribution(clusters, per_species)

        kept_rep = os.path.join(args.out_dir, "domains_rep.faa")
        shutil.copy(rep_fa, kept_rep)

        dist_path = os.path.join(args.out_dir, "subfamilies.tsv")
        with open(dist_path, "w") as fh:
            fh.write("species\tn_raw_domains\tn_representatives\tn_subfamilies"
                     "\tlargest_subfamily\tpct_of_reps_in_largest\n")
            for r in rows:
                fh.write(f"{r['species']}\t{r['n_raw_domains']}\t{r['n_representatives']}\t"
                         f"{r['n_subfamilies']}\t{r['largest_subfamily']}\t"
                         f"{r['pct_of_reps_in_largest']:.1f}\n")

        comp_path = os.path.join(args.out_dir, "subfamily_composition.tsv")
        ordered = sorted(comp.items(), key=lambda kv: -sum(kv[1].values()))
        with open(comp_path, "w") as fh:
            fh.write("subfamily\tn_members\tn_species\tdominant_species\tpct_dominant\tbreakdown\n")
            for rep, c in ordered:
                tot = sum(c.values())
                dom, dn = c.most_common(1)[0]
                breakdown = "; ".join(f"{s}:{k}" for s, k in c.most_common())
                fh.write(f"{rep}\t{tot}\t{len(c)}\t{dom}\t{100.0*dn/tot:.0f}\t{breakdown}\n")

        ann_path = os.path.join(args.out_dir, "tree_annotation.tsv")
        write_annotation(rep_fa, clusters, args.proteins, ann_path)

        if not args.skip_tree:
            try:
                print("[tree] aligning to the HMM and building a tree", file=sys.stderr)
                afa, nwk, n_tips = build_tree(rep_fa, args.hmm, args.family,
                                              args.out_dir, args.cpus)
                print(f"[tree] {n_tips} tips -> {nwk}", file=sys.stderr)
            except Exception as exc:
                print(f"[tree] skipped: {exc}", file=sys.stderr)

    w = max(len(r["species"]) for r in rows)
    print(f"\n{'species':<{w}}  {'raw':>5} {'reps':>5} {'subfam':>7} {'largest':>8} {'% of reps':>10}")
    print("-" * (w + 42))
    for r in rows:
        print(f"{r['species']:<{w}}  {r['n_raw_domains']:>5} {r['n_representatives']:>5} "
              f"{r['n_subfamilies']:>7} {r['largest_subfamily']:>8} "
              f"{r['pct_of_reps_in_largest']:>9.0f}%")
    print("\nraw = Ion_trans envelopes found. reps = what remains after collapsing")
    print("near-identical copies at 95%; the subfamily columns count reps, not raw.")

    print(f"\nLargest subfamilies (of {len(comp)}):")
    for rep, c in ordered[:8]:
        tot = sum(c.values())
        dom, dn = c.most_common(1)[0]
        tag = " <- single species" if len(c) == 1 else ""
        print(f"  n={tot:<4} {len(c)} species, {100.0*dn/tot:.0f}% {dom}{tag}")

    print()
    print("Few subfamilies with most domains in one = a subfamily radiated.")
    print("Many subfamilies with domains spread thinly = a broad complement.")
    print(f"\nwrote {dist_path}, {comp_path}, {ann_path}")


if __name__ == "__main__":
    main()
