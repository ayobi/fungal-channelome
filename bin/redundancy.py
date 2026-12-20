#!/usr/bin/env python3
"""Cluster each species' pore candidates to test for assembly redundancy.

A high pore count means nothing on its own if the assembly carries duplicated
haplotypes or recent paralogues. Clustering at high identity collapses those,
and the collapse rate is only interpretable RELATIVE to other species: if
every genome collapses 20%, a 20% collapse is just what proteins are like. If
one genome collapses 70% while the rest collapse 5%, that genome's count was
redundancy.

So this runs every species, not just the suspicious one.

Requires mmseqs2 on PATH. Sequence extraction is done in Python, so no seqkit
and no process substitution - mmseqs createdb needs a real seekable file.

Usage:
  redundancy.py [--proteins results/proteins.tsv] [--proteomes work/proteomes]
                [--min-seq-id 0.95] [--coverage 0.8] [--out results/redundancy.tsv]
  redundancy.py --self-test          # parsing check, no mmseqs needed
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
from collections import defaultdict


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def find_proteome(proteome_dir, species):
    stem = species.replace(" ", "_")
    for ext in (".faa", ".faa.gz", ".fa", ".fa.gz", ".fasta", ".fasta.gz"):
        p = os.path.join(proteome_dir, stem + ext)
        if os.path.exists(p):
            return p
    return None


def extract(fasta, wanted, out_path):
    """Write the wanted records to out_path. Returns how many were found."""
    n, keep, buf = 0, False, []
    with open_maybe_gz(fasta) as fh, open(out_path, "w") as out:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    out.write("".join(buf))
                pid = line[1:].split()[0]
                keep = pid in wanted
                buf = [line] if keep else []
                if keep:
                    n += 1
            elif keep:
                buf.append(line)
        if keep:
            out.write("".join(buf))
    return n


def parse_cluster_tsv(path):
    """mmseqs *_cluster.tsv is representative<TAB>member. Returns (n_clusters, n_members)."""
    reps, members = set(), set()
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            reps.add(parts[0])
            members.add(parts[1])
    return len(reps), len(members)


def self_test():
    print("parsing self-test (no mmseqs needed):")
    ok_all = True
    with tempfile.TemporaryDirectory() as td:
        # 6 members collapsing into 3 clusters
        p = os.path.join(td, "c_cluster.tsv")
        with open(p, "w") as fh:
            fh.write("A\tA\nA\tB\nA\tC\nD\tD\nD\tE\nF\tF\n")
        nc, nm = parse_cluster_tsv(p)
        ok = (nc, nm) == (3, 6)
        print(f"  {'PASS' if ok else 'FAIL'}  6 members -> {nc} clusters, {nm} members (want 3, 6)")
        ok_all &= ok

        # extraction keeps only wanted records, including the last one
        fa = os.path.join(td, "x.faa")
        with open(fa, "w") as fh:
            fh.write(">p1 desc\nAAAA\nCCCC\n>p2\nDDDD\n>p3\nEEEE\n")
        out = os.path.join(td, "o.faa")
        n = extract(fa, {"p1", "p3"}, out)
        body = open(out).read()
        ok = n == 2 and ">p1" in body and ">p3" in body and ">p2" not in body \
            and "AAAACCCC" in body.replace("\n", "")
        print(f"  {'PASS' if ok else 'FAIL'}  extracted {n} records, multi-line seq intact, last record kept")
        ok_all &= ok
    print("all checks passed" if ok_all else "FAILURES")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteins", default="results/proteins.tsv")
    ap.add_argument("--proteomes", default="work/proteomes")
    ap.add_argument("--min-seq-id", type=float, default=0.95)
    ap.add_argument("--coverage", type=float, default=0.8)
    ap.add_argument("--out", default="results/redundancy.tsv")
    ap.add_argument("--threads", type=int, default=0, help="0 = mmseqs default")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        sys.exit(self_test())

    if not shutil.which("mmseqs"):
        sys.exit("mmseqs not found on PATH. conda install -c bioconda mmseqs2")

    per_species = defaultdict(set)
    with open(args.proteins) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["pore_forming"] == "1":
                per_species[row["species"]].add(row["protein"])

    results = []
    with tempfile.TemporaryDirectory() as td:
        for species in sorted(per_species):
            wanted = per_species[species]
            fasta = find_proteome(args.proteomes, species)
            if not fasta:
                print(f"[skip] {species}: no proteome FASTA found", file=sys.stderr)
                continue
            sub = os.path.join(td, species.replace(" ", "_") + ".faa")
            found = extract(fasta, wanted, sub)
            if found < 2:
                results.append((species, found, found, 0.0))
                continue

            prefix = os.path.join(td, "clu_" + species.replace(" ", "_"))
            mmtmp = os.path.join(td, "mmtmp_" + species.replace(" ", "_"))
            os.makedirs(mmtmp, exist_ok=True)
            cmd = ["mmseqs", "easy-cluster", sub, prefix, mmtmp,
                   "--min-seq-id", str(args.min_seq_id), "-c", str(args.coverage)]
            if args.threads:
                cmd += ["--threads", str(args.threads)]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            ctsv = prefix + "_cluster.tsv"
            if proc.returncode != 0 or not os.path.exists(ctsv):
                print(f"[FAIL] {species}: mmseqs returned {proc.returncode}\n"
                      f"{proc.stderr[-600:]}", file=sys.stderr)
                continue
            n_clu, n_mem = parse_cluster_tsv(ctsv)
            collapse = 100.0 * (n_mem - n_clu) / n_mem if n_mem else 0.0
            results.append((species, n_mem, n_clu, collapse))
            print(f"[ok] {species}: {n_mem} -> {n_clu} clusters ({collapse:.0f}% collapse)",
                  file=sys.stderr)

    if not results:
        sys.exit("nothing clustered")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("species\tn_pore\tn_clusters\tpct_collapse\n")
        for s, n, c, p in results:
            fh.write(f"{s}\t{n}\t{c}\t{p:.1f}\n")

    results.sort(key=lambda r: -r[3])
    w = max(len(r[0]) for r in results)
    print()
    print(f"{'species':<{w}}  {'pore':>5} {'clust':>6} {'collapse':>9}")
    print("-" * (w + 24))
    for s, n, c, p in results:
        print(f"{s:<{w}}  {n:>5} {c:>6} {p:>8.0f}%")
    print()
    print(f"Clustered at {args.min_seq_id:.0%} identity, {args.coverage:.0%} coverage.")
    print("Read the collapse column RELATIVE to the rest of the column. A species")
    print("far above the others had its count inflated by near-identical copies -")
    print("duplicated haplotypes or very recent paralogues. A species in line with")
    print("the others has a real complement, whatever its raw count.")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
