#!/usr/bin/env python3
"""Scan proteomes against the channelome profile library.

Emits one row per included domain hit, which summarize.py then collapses into
per-protein architectures and a species x family matrix.

Gathering thresholds (Pfam's own curated per-family cutoffs) are used wherever
available, which is most of the time. They are far more defensible than a
single arbitrary E-value applied across families of very different lengths and
conservation. Families without a GA cutoff fall back to --dom-evalue and are
flagged in the output so you can see which calls rest on the weaker criterion.

Usage:
  scan.py --hmm work/profiles/channelome.hmm --proteomes work/proteomes \
      --out work/hits.tsv [--cpus 4]
"""
from __future__ import annotations

import argparse
import glob
import os
import sys

import pyhmmer

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compat import as_str  # noqa: E402


def load_profiles(path):
    with pyhmmer.plan7.HMMFile(path) as fh:
        return list(fh)


def partition_by_cutoff(hmms):
    """Split profiles into those with and without a gathering threshold."""
    with_ga, without_ga = [], []
    for hmm in hmms:
        has_ga = hmm.cutoffs is not None and hmm.cutoffs.gathering_available()
        (with_ga if has_ga else without_ga).append(hmm)
    return with_ga, without_ga


def query_name(hits, fallback=""):
    """pyhmmer moved from .query_name to .query across versions."""
    q = getattr(hits, "query", None)
    if q is not None and getattr(q, "name", None):
        return as_str(q.name, fallback)
    qn = getattr(hits, "query_name", None)
    if qn:
        return as_str(qn, fallback)
    return fallback


def species_from_filename(path):
    base = os.path.basename(path)
    for ext in (".faa.gz", ".fa.gz", ".fasta.gz", ".faa", ".fa", ".fasta"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    return base.replace("_", " ")


def scan_one(proteome, with_ga, without_ga, dom_evalue, cpus, alphabet, writer):
    with pyhmmer.easel.SequenceFile(proteome, digital=True, alphabet=alphabet) as sf:
        seqs = sf.read_block()
    species = species_from_filename(proteome)
    n_rows = 0

    runs = []
    if with_ga:
        runs.append((with_ga, dict(bit_cutoffs="gathering"), "gathering"))
    if without_ga:
        runs.append((without_ga, dict(domE=dom_evalue), "domE"))

    for hmms, kwargs, criterion in runs:
        for hits in pyhmmer.hmmsearch(hmms, seqs, cpus=cpus, **kwargs):
            family = query_name(hits)
            for hit in hits:
                if not hit.included:
                    continue
                for dom in hit.domains.included:
                    writer.write(
                        "\t".join(
                            (
                                species,
                                as_str(hit.name),
                                family,
                                str(dom.env_from),
                                str(dom.env_to),
                                f"{dom.score:.1f}",
                                f"{dom.i_evalue:.2g}",
                                criterion,
                            )
                        )
                        + "\n"
                    )
                    n_rows += 1
    return species, len(seqs), n_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hmm", required=True)
    ap.add_argument("--proteomes", required=True, help="directory of .faa/.faa.gz files")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cpus", type=int, default=0, help="0 = all available")
    ap.add_argument("--dom-evalue", type=float, default=1e-5)
    args = ap.parse_args()

    files = []
    for pat in ("*.faa", "*.faa.gz", "*.fa", "*.fa.gz", "*.fasta", "*.fasta.gz"):
        files.extend(glob.glob(os.path.join(args.proteomes, pat)))
    files = sorted(set(files))
    if not files:
        sys.exit(f"no proteome FASTA found in {args.proteomes}")

    hmms = load_profiles(args.hmm)
    with_ga, without_ga = partition_by_cutoff(hmms)
    print(
        f"[scan] {len(hmms)} profiles ({len(with_ga)} with gathering threshold, "
        f"{len(without_ga)} on E-value fallback) vs {len(files)} proteomes",
        file=sys.stderr,
    )

    alphabet = pyhmmer.easel.Alphabet.amino()
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)

    with open(args.out, "w") as out:
        out.write(
            "species\tprotein\tfamily\tenv_from\tenv_to\tbitscore\ti_evalue\tcriterion\n"
        )
        summary = []
        for path in files:
            species, n_seq, n_rows = scan_one(
                path, with_ga, without_ga, args.dom_evalue, args.cpus, alphabet, out
            )
            summary.append((species, n_seq, n_rows))
            print(f"[scan] {species}: {n_seq} proteins, {n_rows} domain hits", file=sys.stderr)

    side = args.out + ".proteome_sizes.tsv"
    with open(side, "w") as fh:
        fh.write("species\tn_proteins\tn_domain_hits\n")
        for species, n_seq, n_rows in summary:
            fh.write(f"{species}\t{n_seq}\t{n_rows}\n")
    print(f"[scan] wrote {args.out} and {side}", file=sys.stderr)
    print(
        "[scan] NOTE: n_proteins is the raw FASTA count. If a proteome includes "
        "splice isoforms, per-species counts are inflated relative to gene number. "
        "Check this before comparing counts across sources.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
