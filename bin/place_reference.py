#!/usr/bin/env python3
"""Place characterised channels into the subfamily structure, to name it.

The AMF-specific clade is anonymous: 68 Gigaspora domains and 17 Rhizophagus
domains with no close relatives outside Glomeromycotina. Naming it means
putting a channel somebody has actually voltage-clamped into the same
alignment and seeing where it lands.

Give it reference proteins as a FASTA, or as NCBI protein accessions it will
fetch. It extracts their domains with the same HMM, searches them against the
domains already extracted, and reports which subfamily each reference is
closest to.

Candidates worth placing:
  RiSKC3    Rhizophagus irregularis Shaker-like K+ channel. The accession is
            in Supplemental Table S1 of Corratge-Faillie et al.; the CDS is
            2151 bp, so the protein is about 716 aa.
  HcSKC     Hebeloma cylindrosporum Shaker-like, Garcia et al. 2020
  LbSKC     Laccaria bicolor Shaker-like, same paper
  TOK1      Saccharomyces cerevisiae outward rectifier, UniProt P40310
  TRPY1     Saccharomyces cerevisiae vacuolar TRP, UniProt Q12324

Hebeloma and Laccaria are already on the JGI download list for this project,
so fetching those two proteomes brings HcSKC and LbSKC in as ordinary members
of the scan - no separate reference step needed for them.

Usage:
  place_reference.py --fasta my_refs.faa
  place_reference.py --accessions XP_012345.1,P40310
  place_reference.py --fasta refs.faa --rebuild-tree
  place_reference.py --self-test
"""
from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compat import as_str  # noqa: E402
from phylogeny import read_fasta, species_of, build_tree  # noqa: E402

EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=protein&rettype=fasta&retmode=text&id=")


def fetch_accessions(accessions, out_path):
    url = EFETCH + ",".join(accessions)
    print(f"[fetch] {len(accessions)} accession(s) from NCBI", file=sys.stderr)
    with urllib.request.urlopen(url, timeout=60) as resp:
        data = resp.read().decode()
    if not data.lstrip().startswith(">"):
        raise RuntimeError(f"NCBI returned no FASTA:\n{data[:300]}")
    with open(out_path, "w") as fh:
        fh.write(data)
    got = [h for h, _ in read_fasta(out_path)]
    print(f"[fetch] got {len(got)}: {', '.join(got)}", file=sys.stderr)
    missing = [a for a in accessions if not any(a.split('.')[0] in g for g in got)]
    if missing:
        print(f"[fetch] WARNING: nothing returned for {', '.join(missing)}", file=sys.stderr)
    return out_path


def extract_reference_domains(ref_fasta, hmm_path, family, out_path):
    """hmmsearch the references and cut out the matching envelopes."""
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
    with easel.SequenceFile(ref_fasta, digital=True, alphabet=alphabet) as sf:
        seqs = sf.read_block()
    raw = dict(read_fasta(ref_fasta))

    n = 0
    use_ga = target.cutoffs is not None and target.cutoffs.gathering_available()
    kwargs = {"bit_cutoffs": "gathering"} if use_ga else {"domE": 1e-5}
    with open(out_path, "w") as out:
        for hits in pyhmmer.hmmsearch([target], seqs, **kwargs):
            for hit in hits:
                if not hit.included:
                    continue
                name = as_str(hit.name)
                seq = raw.get(name)
                if not seq:
                    continue
                for i, dom in enumerate(hit.domains.included):
                    sub = seq[dom.env_from - 1:dom.env_to]
                    if len(sub) < 30:
                        continue
                    out.write(f">REF__{name}__{i}\n{sub}\n")
                    n += 1
    hit_names = {h.split("__")[1] for h, _ in read_fasta(out_path)} if n else set()
    for name in raw:
        if name not in hit_names:
            print(f"[extract] no {family} domain in {name} - it will not be placed",
                  file=sys.stderr)
    return n


def search(query_fa, target_fa, tmpdir, sensitivity=7.5):
    out = os.path.join(tmpdir, "hits.m8")
    cmd = ["mmseqs", "easy-search", query_fa, target_fa, out, os.path.join(tmpdir, "t"),
           "-s", str(sensitivity), "--max-seqs", "300", "-e", "1e-3"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not os.path.exists(out):
        raise RuntimeError(f"mmseqs easy-search failed ({proc.returncode})\n{proc.stderr[-800:]}")
    rows = defaultdict(list)
    with open(out) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 11:
                continue
            # mmseqs easy-search reports FRACTIONAL identity (0-1) by default,
            # not a percentage. Scale it so the printed column means what it says.
            ident = float(p[2])
            rows[p[0]].append({"target": p[1], "pident": ident * 100 if ident <= 1.0 else ident,
                               "evalue": float(p[10]), "bits": float(p[-1])})
    for q in rows:
        rows[q].sort(key=lambda r: -r["bits"])
    return rows


def self_test():
    print("self-test (no network, no mmseqs):")
    ok_all = True
    with tempfile.TemporaryDirectory() as td:
        m8 = os.path.join(td, "x.m8")
        with open(m8, "w") as fh:
            fh.write("REF__P40310__0\tGigaspora_margarita__g1__0\t31.2\t180\t0\t0\t1\t180\t1\t180\t1e-20\t95.0\n")
            fh.write("REF__P40310__0\tNeurospora_crassa__n1__0\t28.0\t170\t0\t0\t1\t170\t1\t170\t1e-10\t60.0\n")
        rows = defaultdict(list)
        with open(m8) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                rows[p[0]].append({"target": p[1], "pident": float(p[2]),
                                   "evalue": float(p[10]), "bits": float(p[-1])})
        for q in rows:
            rows[q].sort(key=lambda r: -r["bits"])
        best = rows["REF__P40310__0"][0]
        ok = best["target"].startswith("Gigaspora") and best["bits"] == 95.0
        print(f"  {'PASS' if ok else 'FAIL'}  best hit by bitscore is {best['target']}")
        ok_all &= ok
        ok = species_of(best["target"]) == "Gigaspora margarita"
        print(f"  {'PASS' if ok else 'FAIL'}  species resolved: {species_of(best['target'])}")
        ok_all &= ok
    print("all checks passed" if ok_all else "FAILURES")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", help="reference proteins (full-length)")
    ap.add_argument("--accessions", help="comma-separated NCBI protein accessions to fetch")
    ap.add_argument("--domains", default="results/domains.faa")
    ap.add_argument("--annotation", default="results/tree_annotation.tsv")
    ap.add_argument("--hmm", default="work/profiles/channelome.hmm")
    ap.add_argument("--family", default="Ion_trans")
    ap.add_argument("--top", type=int, default=8)
    ap.add_argument("--out", default="results/reference_placement.tsv")
    ap.add_argument("--rebuild-tree", action="store_true",
                    help="append the references and rebuild the tree so they appear as tips")
    ap.add_argument("--cpus", type=int, default=0)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        sys.exit(self_test())
    if not (args.fasta or args.accessions):
        sys.exit("give --fasta or --accessions")
    if not shutil.which("mmseqs"):
        sys.exit("mmseqs not found on PATH. conda install -c bioconda mmseqs2")
    for p in (args.domains, args.hmm):
        if not os.path.exists(p):
            sys.exit(f"missing {p} - run `make phylogeny` first")

    sub_of, sp_of = {}, {}
    if os.path.exists(args.annotation):
        with open(args.annotation) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                sub_of[row["tip"]] = row["subfamily"]
                sp_of[row["tip"]] = row["species"]

    with tempfile.TemporaryDirectory() as td:
        ref_fa = args.fasta
        if args.accessions:
            ref_fa = fetch_accessions([a.strip() for a in args.accessions.split(",")],
                                      os.path.join(td, "refs.faa"))
        ref_dom = os.path.join(td, "ref_domains.faa")
        n = extract_reference_domains(ref_fa, args.hmm, args.family, ref_dom)
        if not n:
            sys.exit(f"no {args.family} domains found in the references")
        print(f"[extract] {n} {args.family} domain(s) from the references", file=sys.stderr)

        hits = search(ref_dom, args.domains, td)

        out_rows = []
        for qname, hl in sorted(hits.items()):
            label = qname.split("__")[1]
            print(f"\n{'=' * 70}")
            print(f"reference {label}  (domain {qname.split('__')[-1]})")
            if not hl:
                print("  no hits")
                continue
            top = hl[:args.top]
            for h in top:
                print(f"  {h['bits']:7.1f} bits  {h['pident']:5.1f}%  "
                      f"{sp_of.get(h['target'], species_of(h['target'])):<32} "
                      f"{h['target']}")
            subs = Counter(sub_of.get(h["target"], "?") for h in top)
            best_sub, bn = subs.most_common(1)[0]
            sp = Counter(sp_of.get(h["target"], species_of(h["target"])) for h in top)
            print(f"  nearest subfamily: {best_sub}  ({bn}/{len(top)} of the top hits)")
            print(f"  nearest species:   {', '.join(f'{s} x{k}' for s, k in sp.most_common())}")
            out_rows.append({
                "reference": label, "query": qname,
                "best_target": top[0]["target"],
                "best_species": sp_of.get(top[0]["target"], species_of(top[0]["target"])),
                "best_pident": round(top[0]["pident"], 1),
                "best_bits": round(top[0]["bits"], 1),
                "nearest_subfamily": best_sub,
                "subfamily_support": f"{bn}/{len(top)}",
            })

        if args.rebuild_tree:
            combined = os.path.join(td, "with_refs.faa")
            rep = os.path.join(os.path.dirname(args.domains), "domains_rep.faa")
            base = rep if os.path.exists(rep) else args.domains
            with open(combined, "w") as out:
                for path in (base, ref_dom):
                    for h, s in read_fasta(path):
                        out.write(f">{h}\n{s}\n")
            out_dir = os.path.dirname(os.path.abspath(args.out)) or "results"
            afa, nwk, n_tips = build_tree(combined, args.hmm, args.family, out_dir, args.cpus)
            print(f"\n[tree] rebuilt with references: {n_tips} tips -> {nwk}", file=sys.stderr)

    if out_rows:
        cols = list(out_rows[0].keys())
        os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
        with open(args.out, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in out_rows:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        print(f"\nwrote {args.out}")
    print("\nA reference landing among the AMF-specific tips names that clade.")
    print("One landing in a 13-species conserved subfamily says the clade is")
    print("something else, and that reference is not the one to name it with.")


if __name__ == "__main__":
    main()
