#!/usr/bin/env python3
"""End-to-end test against a synthetic mini-Pfam.

Builds toy HMMs named after real channel families, writes them as a fake
Pfam-A.hmm.gz with a fake clan table, makes a toy proteome containing a
four-repeat "Cch1" and a tandem-pore "TOK", then runs the real
build_profiles -> scan -> summarize chain over it.

The point is that you can prove the whole pipeline works before committing to
a 400 MB Pfam download and an hour of hmmsearch. If this passes, a later
failure is about data, not code.

  python3 tests/test_integration.py
"""
from __future__ import annotations

import gzip
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

import pyhmmer  # noqa: E402
from pyhmmer import easel, plan7  # noqa: E402

FAILURES = []

# Two distinguishable 40-mer motifs to stand in for two channel families.
MOTIF_A = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"   # -> "Ion_trans"
MOTIF_B = "WYVTSRQPNMLKIHGFEDCAWYVTSRQPNMLKIHGFEDCA"   # -> "Ion_trans_2"
LINKER = "GGSGGSGGSGGSGGSGGSGGSGGSGGSGGSGGSGGSGGSG"


def toy_hmm(name, accession, motif, alphabet, background):
    seqs = [
        easel.TextSequence(name=f"{name}_s{i}".encode(), sequence=motif)
        for i in range(3)
    ]
    msa = easel.TextMSA(name=name.encode(), sequences=seqs).digitize(alphabet)
    hmm, _, _ = plan7.Builder(alphabet).build_msa(msa, background)
    hmm.name = name.encode()
    hmm.accession = accession.encode()
    hmm.cutoffs.gathering = (20.0, 20.0)
    hmm.cutoffs.trusted = (20.0, 20.0)
    hmm.cutoffs.noise = (10.0, 10.0)
    return hmm


def write_mini_pfam(tmp, alphabet, background):
    pfam_dir = os.path.join(tmp, "pfam")
    os.makedirs(pfam_dir, exist_ok=True)

    hmms = [
        toy_hmm("Ion_trans", "PF00520.1", MOTIF_A, alphabet, background),
        toy_hmm("Ion_trans_2", "PF07885.1", MOTIF_B, alphabet, background),
    ]
    plain = os.path.join(pfam_dir, "Pfam-A.hmm")
    with open(plain, "wb") as fh:
        for h in hmms:
            h.write(fh, binary=False)
    hmm_gz = plain + ".gz"
    with open(plain, "rb") as src, gzip.open(hmm_gz, "wb") as dst:
        dst.write(src.read())

    # clan table: pfamA_acc, clan_acc, clan_id, pfamA_id, description
    clans_gz = os.path.join(pfam_dir, "Pfam-A.clans.tsv.gz")
    with gzip.open(clans_gz, "wt") as fh:
        fh.write("PF00520.1\tCL0030\tIon_channel\tIon_trans\tIon transport protein\n")
        fh.write("PF07885.1\tCL0030\tIon_channel\tIon_trans_2\tIon channel\n")
    return hmm_gz, clans_gz


def write_toy_proteomes(tmp):
    """Two species with known expected architectures."""
    d = os.path.join(tmp, "proteomes")
    os.makedirs(d, exist_ok=True)

    def prot(name, seq):
        return f">{name}\n{seq}\n"

    # Saccharomyces-like: a 4-repeat Cch1 and a tandem-pore TOK
    cch1 = LINKER.join([MOTIF_A] * 4)
    tok1 = LINKER.join([MOTIF_B] * 2)
    with open(os.path.join(d, "Saccharomyces_cerevisiae.faa"), "w") as fh:
        fh.write(prot("CCH1", "M" + cch1))
        fh.write(prot("TOK1", "M" + tok1))
        fh.write(prot("DECOY", "M" + LINKER * 4))  # should score nothing

    # Rhizophagus-like: a single 6TM only
    with open(os.path.join(d, "Rhizophagus_irregularis.faa"), "w") as fh:
        fh.write(prot("RiSKC3", "M" + MOTIF_A + LINKER))

    return d


def run(cmd, **kw):
    proc = subprocess.run(cmd, capture_output=True, text=True, **kw)
    return proc


def main():
    print("=" * 68)
    print("fungal-channelome integration test (synthetic mini-Pfam)")
    print("=" * 68)

    alphabet = easel.Alphabet.amino()
    background = plan7.Background(alphabet)

    with tempfile.TemporaryDirectory() as tmp:
        hmm_gz, clans_gz = write_mini_pfam(tmp, alphabet, background)
        proteomes = write_toy_proteomes(tmp)
        profiles_dir = os.path.join(tmp, "profiles")

        # 1. build_profiles.py, reading a gzipped "Pfam" and expanding a clan
        p = run([
            sys.executable, os.path.join(ROOT, "bin", "build_profiles.py"),
            "--pfam-hmm", hmm_gz,
            "--clans", clans_gz,
            "--families", os.path.join(ROOT, "config", "channel_families.tsv"),
            "--out-dir", profiles_dir,
        ])
        ok = p.returncode == 0 and os.path.exists(os.path.join(profiles_dir, "channelome.hmm"))
        print(f"  {'PASS' if ok else 'FAIL'}  build_profiles.py on gzipped mini-Pfam")
        if not ok:
            FAILURES.append(f"build_profiles failed:\n{p.stdout}\n{p.stderr}")
            return finish()

        report = os.path.join(profiles_dir, "resolution_report.tsv")
        with open(report) as fh:
            rep = fh.read()
        ok = "Ion_trans\tPF00520.1" in rep and "Ion_trans_2\tPF07885.1" in rep
        print(f"  {'PASS' if ok else 'FAIL'}  accessions resolved from the HMM file, not hardcoded")
        if not ok:
            FAILURES.append(f"resolution report wrong:\n{rep[:600]}")

        ok = "MISSING_FROM_PFAM" in rep
        print(f"  {'PASS' if ok else 'FAIL'}  absent families reported as MISSING (expected here: "
              "most of the config is not in the mini-Pfam)")
        if not ok:
            FAILURES.append("missing families not reported")

        # 2. scan.py
        hits = os.path.join(tmp, "hits.tsv")
        p = run([
            sys.executable, os.path.join(ROOT, "bin", "scan.py"),
            "--hmm", os.path.join(profiles_dir, "channelome.hmm"),
            "--proteomes", proteomes,
            "--out", hits,
            "--cpus", "1",
        ])
        ok = p.returncode == 0 and os.path.exists(hits)
        print(f"  {'PASS' if ok else 'FAIL'}  scan.py exit {p.returncode}")
        if not ok:
            FAILURES.append(f"scan failed:\n{p.stdout}\n{p.stderr}")
            return finish()

        with open(hits) as fh:
            hit_lines = [l.split("\t") for l in fh.read().strip().split("\n")[1:]]
        n_cch1 = sum(1 for r in hit_lines if r[1] == "CCH1" and r[2] == "Ion_trans")
        ok = n_cch1 == 4
        print(f"  {'PASS' if ok else 'FAIL'}  CCH1 produced {n_cch1} Ion_trans domain hits (want 4)")
        if not ok:
            FAILURES.append(f"CCH1 repeat detection: {n_cch1}")

        decoys = [r for r in hit_lines if r[1] == "DECOY"]
        ok = len(decoys) == 0
        print(f"  {'PASS' if ok else 'FAIL'}  linker-only decoy scored nothing ({len(decoys)} hits)")
        if not ok:
            FAILURES.append(f"decoy picked up {len(decoys)} hits")

        used_gathering = {r[7] for r in hit_lines}
        ok = used_gathering == {"gathering"}
        print(f"  {'PASS' if ok else 'FAIL'}  gathering thresholds used, not E-value fallback "
              f"({sorted(used_gathering)})")
        if not ok:
            FAILURES.append(f"criterion was {used_gathering}")

        # 3. summarize.py
        results = os.path.join(tmp, "results")
        p = run([
            sys.executable, os.path.join(ROOT, "bin", "summarize.py"),
            "--hits", hits,
            "--manifest", os.path.join(ROOT, "config", "species_manifest.tsv"),
            "--out-dir", results,
        ])
        ok = p.returncode == 0
        print(f"  {'PASS' if ok else 'FAIL'}  summarize.py exit {p.returncode}")
        if not ok:
            FAILURES.append(f"summarize failed:\n{p.stdout}\n{p.stderr}")
            return finish()

        with open(os.path.join(results, "proteins.tsv")) as fh:
            prot_rows = {r.split("\t")[1]: r.split("\t")[2]
                         for r in fh.read().strip().split("\n")[1:]}
        checks = [
            ("CCH1", "Cch1 candidate"),
            ("TOK1", "tandem pore"),
            ("RiSKC3", "single 6TM"),
        ]
        for protein, want in checks:
            got = prot_rows.get(protein, "<absent>")
            ok = want.lower() in got.lower()
            print(f"  {'PASS' if ok else 'FAIL'}  {protein} -> {got}")
            if not ok:
                FAILURES.append(f"{protein} architecture: {got!r}, wanted ~{want!r}")

        with open(os.path.join(results, "matrix.tsv")) as fh:
            mat = fh.read()
        ok = "channel_char" in mat
        print(f"  {'PASS' if ok else 'FAIL'}  matrix joined manifest ephys_status for both species")
        if not ok:
            FAILURES.append("manifest join missing in matrix")

    finish()


def finish():
    print("\n" + "=" * 68)
    if FAILURES:
        print(f"{len(FAILURES)} FAILURE(S):")
        for f in FAILURES:
            print(f"  - {f}")
        sys.exit(1)
    print("integration test passed - pipeline is wired correctly end to end")


if __name__ == "__main__":
    main()
