#!/usr/bin/env python3
"""BUSCO completeness per proteome, as the denominator for absence claims.

Every "species X lacks family Y" in this project currently rests on an
indirect argument: the control families hit at a flat rate across the tree,
so annotation quality is probably comparable. This measures it directly.

It matters most for the arbuscular mycorrhizal genomes, whose median protein
length (255 aa for Gigaspora, 259 for Rhizophagus, against 344-428 elsewhere)
says they carry a lot of short gene models. If their BUSCO completeness is
also low, every count from them is a floor rather than an estimate.

Runs BUSCO in proteins mode, parses the summaries, and joins completeness to
the channel results so the two sit in one table.

Requires BUSCO:  conda install -c bioconda -c conda-forge busco

Usage:
  busco_table.py [--proteomes work/proteomes] [--lineage fungi_odb10]
                 [--busco-dir work/busco] [--out results/busco.tsv] [--cpus 8]
  busco_table.py --parse-only          # skip running, just read existing output
  busco_table.py --self-test
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile


def species_from_filename(path):
    base = os.path.basename(path)
    for ext in (".faa.gz", ".fa.gz", ".fasta.gz", ".faa", ".fa", ".fasta"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    return base.replace("_", " ")


def parse_summary(run_dir):
    """Return completeness stats from a BUSCO run directory, JSON first."""
    for path in sorted(glob.glob(os.path.join(run_dir, "short_summary.*.json"))):
        try:
            with open(path) as fh:
                data = json.load(fh)
        except (OSError, json.JSONDecodeError):
            continue
        res = data.get("results", {})
        if "Complete percentage" in res:
            return {
                "complete_pct": float(res.get("Complete percentage", 0) or 0),
                "single_pct": float(res.get("Single copy percentage", 0) or 0),
                "duplicated_pct": float(res.get("Multi copy percentage", 0) or 0),
                "fragmented_pct": float(res.get("Fragmented percentage", 0) or 0),
                "missing_pct": float(res.get("Missing percentage", 0) or 0),
                "n_markers": int(res.get("n_markers", 0) or 0),
            }
    # Fall back to the text summary: C:97.2%[S:96.1%,D:1.1%],F:1.0%,M:1.8%,n:758
    for path in sorted(glob.glob(os.path.join(run_dir, "short_summary.*.txt"))):
        text = open(path).read()
        m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)",
                      text)
        if m:
            return {
                "complete_pct": float(m.group(1)), "single_pct": float(m.group(2)),
                "duplicated_pct": float(m.group(3)), "fragmented_pct": float(m.group(4)),
                "missing_pct": float(m.group(5)), "n_markers": int(m.group(6)),
            }
    return None


def read_tsv_map(path, key, fields):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[row[key]] = {f: row.get(f, "") for f in fields}
    return out


def self_test():
    print("self-test (no BUSCO needed):")
    ok_all = True
    with tempfile.TemporaryDirectory() as td:
        # JSON path
        d1 = os.path.join(td, "json_run")
        os.makedirs(d1)
        with open(os.path.join(d1, "short_summary.specific.fungi_odb10.x.json"), "w") as fh:
            json.dump({"results": {"Complete percentage": 97.2, "Single copy percentage": 96.1,
                                   "Multi copy percentage": 1.1, "Fragmented percentage": 1.0,
                                   "Missing percentage": 1.8, "n_markers": 758}}, fh)
        r = parse_summary(d1)
        ok = r and r["complete_pct"] == 97.2 and r["n_markers"] == 758
        print(f"  {'PASS' if ok else 'FAIL'}  JSON summary parsed: C={r and r['complete_pct']}")
        ok_all &= ok

        # text fallback
        d2 = os.path.join(td, "txt_run")
        os.makedirs(d2)
        with open(os.path.join(d2, "short_summary.specific.fungi_odb10.y.txt"), "w") as fh:
            fh.write("# summary\n\tC:62.5%[S:60.0%,D:2.5%],F:9.1%,M:28.4%,n:758\t   \n")
        r2 = parse_summary(d2)
        ok = r2 and r2["complete_pct"] == 62.5 and r2["missing_pct"] == 28.4
        print(f"  {'PASS' if ok else 'FAIL'}  text summary parsed: C={r2 and r2['complete_pct']}, "
              f"M={r2 and r2['missing_pct']}")
        ok_all &= ok

        # empty directory
        d3 = os.path.join(td, "empty")
        os.makedirs(d3)
        ok = parse_summary(d3) is None
        print(f"  {'PASS' if ok else 'FAIL'}  empty run directory returns None")
        ok_all &= ok

        ok = species_from_filename("/x/Gigaspora_margarita.faa.gz") == "Gigaspora margarita"
        print(f"  {'PASS' if ok else 'FAIL'}  species name parsed from filename")
        ok_all &= ok
    print("all checks passed" if ok_all else "FAILURES")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteomes", default="work/proteomes")
    ap.add_argument("--lineage", default="fungi_odb10")
    ap.add_argument("--busco-dir", default="work/busco")
    ap.add_argument("--diagnosis", default="results/diagnosis.tsv")
    ap.add_argument("--expansion", default="results/expansion.tsv")
    ap.add_argument("--out", default="results/busco.tsv")
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--parse-only", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        sys.exit(self_test())
    if not args.parse_only and not shutil.which("busco"):
        sys.exit("busco not found on PATH.\n"
                 "  conda install -c bioconda -c conda-forge busco\n"
                 "Already have results? Re-run with --parse-only.")

    files = []
    for pat in ("*.faa", "*.faa.gz", "*.fa", "*.fa.gz", "*.fasta", "*.fasta.gz"):
        files.extend(glob.glob(os.path.join(args.proteomes, pat)))
    files = sorted(set(files))
    if not files:
        sys.exit(f"no proteome FASTA in {args.proteomes}")
    os.makedirs(args.busco_dir, exist_ok=True)

    stats = {}
    for path in files:
        species = species_from_filename(path)
        tag = species.replace(" ", "_")
        run_dir = os.path.join(args.busco_dir, tag)
        existing = parse_summary(run_dir)
        if existing:
            print(f"[skip] {species}: already done (C={existing['complete_pct']:.1f}%)",
                  file=sys.stderr)
            stats[species] = existing
            continue
        if args.parse_only:
            print(f"[miss] {species}: no BUSCO output yet", file=sys.stderr)
            continue

        print(f"[busco] {species} ...", file=sys.stderr)
        cmd = ["busco", "-i", path, "-m", "proteins", "-l", args.lineage,
               "-o", tag, "--out_path", args.busco_dir, "-c", str(args.cpus), "-f", "-q"]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        got = parse_summary(run_dir)
        if not got:
            print(f"[FAIL] {species}: BUSCO returned {proc.returncode}\n"
                  f"{proc.stderr[-600:]}", file=sys.stderr)
            continue
        stats[species] = got
        print(f"[ok]   {species}: C={got['complete_pct']:.1f}% "
              f"D={got['duplicated_pct']:.1f}% M={got['missing_pct']:.1f}%", file=sys.stderr)

    if not stats:
        sys.exit("no BUSCO results to report")

    diag = read_tsv_map(args.diagnosis, "species",
                        ["n_proteins", "n_pore", "pore_per_1k", "median_len_proteome"])
    exp = read_tsv_map(args.expansion, "species", ["expansion_index"])

    rows = []
    for species, s in stats.items():
        d, e = diag.get(species, {}), exp.get(species, {})
        rows.append({
            "species": species,
            "complete_pct": round(s["complete_pct"], 1),
            "duplicated_pct": round(s["duplicated_pct"], 1),
            "fragmented_pct": round(s["fragmented_pct"], 1),
            "missing_pct": round(s["missing_pct"], 1),
            "n_proteins": d.get("n_proteins", ""),
            "median_len_proteome": d.get("median_len_proteome", ""),
            "n_pore": d.get("n_pore", ""),
            "expansion_index": e.get("expansion_index", ""),
        })
    rows.sort(key=lambda r: r["complete_pct"])

    cols = list(rows[0].keys())
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    w = max(len(r["species"]) for r in rows)
    print(f"\n{'species':<{w}}  {'C%':>6} {'D%':>6} {'M%':>6} {'medLen':>7} "
          f"{'pore':>5} {'index':>6}")
    print("-" * (w + 42))
    for r in rows:
        flag = "  <- low" if r["complete_pct"] < 80 else ""
        print(f"{r['species']:<{w}}  {r['complete_pct']:>6.1f} {r['duplicated_pct']:>6.1f} "
              f"{r['missing_pct']:>6.1f} {str(r['median_len_proteome']):>7} "
              f"{str(r['n_pore']):>5} {str(r['expansion_index']):>6}{flag}")

    print()
    print("C% = complete BUSCOs. Below about 80% means absence in that species is")
    print("as likely to be missing annotation as missing biology, and its counts")
    print("are a floor. D% = duplicated: a high value alongside a high channel")
    print("count points at assembly redundancy rather than real gene family size.")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
