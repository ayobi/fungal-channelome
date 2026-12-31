#!/usr/bin/env python3
"""Self-test for the parts of the pipeline that do not need sequence data.

Run this before downloading 30 proteomes. It checks the domain-architecture
logic (the only place with real reasoning in it) against hand-built hit tables,
then runs summarize.py end to end on a synthetic hits file.

  python3 tests/test_logic.py
"""
from __future__ import annotations

import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "bin"))

from architecture import classify, dedupe_domains, is_pore_forming  # noqa: E402

FAILURES = []


def check(label, got, want_substr):
    ok = want_substr.lower() in got.lower()
    print(f"  {'PASS' if ok else 'FAIL'}  {label}: {got}")
    if not ok:
        FAILURES.append(f"{label}: expected ~{want_substr!r}, got {got!r}")


def dom(family, start, end, score=50.0):
    return {
        "family": family,
        "env_from": start,
        "env_to": end,
        "bitscore": score,
        "criterion": "gathering",
    }


def test_architectures():
    print("architecture calls:")

    # Cch1 / Cav fold: four tandem 6TM repeats
    cav = [dom("Ion_trans", s, s + 180) for s in (50, 400, 800, 1200)]
    check("4x Ion_trans", classify(cav)[0], "Cav/Nav-fold")

    # TOK / K2P: two tandem pore domains
    tok = [dom("Ion_trans_2", 60, 140), dom("Ion_trans_2", 260, 340)]
    check("2x Ion_trans_2", classify(tok)[0], "tandem pore")

    # Kir-like: single pore domain
    check("1x Ion_trans_2", classify([dom("Ion_trans_2", 60, 140)])[0], "single pore-only")

    # TRP: one 6TM plus ankyrin repeats
    trp = [dom("Ank_2", 20, 60), dom("Ank_2", 70, 110), dom("Ion_trans", 400, 580)]
    check("Ion_trans + ankyrin", classify(trp)[0], "TRP-like")

    # CNG/HCN: one 6TM plus cyclic-nucleotide binding
    cng = [dom("Ion_trans", 100, 280), dom("cNMP_binding", 320, 420)]
    check("Ion_trans + cNMP", classify(cng)[0], "CNG/HCN-like")

    # Bare Kv
    check("1x Ion_trans alone", classify([dom("Ion_trans", 100, 280)])[0], "single 6TM")

    # Non-channel context
    trk = [dom("TrkH", 50, 400), dom("TrkA_N", 450, 580)]
    check("TrkH + TrkA_N", classify(trk)[0], "Trk/Ktr")

    pump = [dom("Cation_ATPase_N", 10, 80), dom("E1-E2_ATPase", 100, 300), dom("Hydrolase", 350, 600)]
    check("P-type ATPase", classify(pump)[0], "P-type ATPase")

    check("aquaporin", classify([dom("MIP", 20, 250)])[0], "aquaporin")
    check("accessory only", classify([dom("CBS", 20, 80)])[0], "accessory")


def test_family_names_match_config():
    """Every family classify() keys on must exist in channel_families.tsv.

    This is the regression guard for renaming a family in the config and
    forgetting to update the classifier, which fails silently: the
    architecture simply never gets called and the matrix column stays empty.
    """
    print("\nconfig/classifier name agreement:")
    cfg = os.path.join(ROOT, "config", "channel_families.tsv")
    configured = set()
    with open(cfg) as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            configured.add(line.split("\t")[0].strip())

    import architecture as arch
    keyed = (
        arch.ANKYRIN | arch.PTYPE_ATPASE | arch.MSCS | arch.OSCA | arch.PIEZO
        | {"Ion_trans", "Ion_trans_2", "cNMP_binding", "TrkA_N", "TrkH",
           "Voltage_CLC", "P2X_receptor", "MCU", "Porin_3", "MIP", "Mid1"}
    )
    # Ankyrin variants beyond those in the config are harmless (clan expansion
    # may add them), so only flag names the config should plausibly carry.
    missing = sorted(k for k in keyed - configured if not k.startswith("Ank_"))
    ok = not missing
    print(f"  {'PASS' if ok else 'FAIL'}  classifier keys present in config"
          + (f" (missing: {', '.join(missing)})" if missing else ""))
    if not ok:
        FAILURES.append(f"classifier keys absent from config: {missing}")

    # And each MscS-family member should route to the mechanosensitive call.
    for fam in sorted(arch.MSCS):
        got = classify([dom(fam, 100, 250)])[0]
        ok = "mechanosensitive" in got.lower()
        print(f"  {'PASS' if ok else 'FAIL'}  {fam} -> {got}")
        if not ok:
            FAILURES.append(f"{fam} routed to {got!r}")

    check("Porin_3 (VDAC)", classify([dom("Porin_3", 20, 280)])[0], "mitochondrial porin")
    check("PIEZO", classify([dom("PIEZO", 1235, 1459)])[0], "Piezo")


def test_dedupe():
    print("\noverlap de-duplication:")

    # Pfam reporting two envelopes for ONE real repeat must not become 2 repeats.
    one_noisy_repeat = [
        dom("Ion_trans", 100, 280, score=90.0),
        dom("Ion_trans", 120, 290, score=40.0),  # same repeat, worse score
    ]
    kept = dedupe_domains(one_noisy_repeat)
    ok = len(kept) == 1
    print(f"  {'PASS' if ok else 'FAIL'}  2 overlapping envelopes -> {len(kept)} repeat (want 1)")
    if not ok:
        FAILURES.append(f"dedupe kept {len(kept)}, want 1")

    ok2 = "single 6TM" in classify(one_noisy_repeat)[0]
    print(f"  {'PASS' if ok2 else 'FAIL'}  one noisy repeat is not miscalled as multi-repeat")
    if not ok2:
        FAILURES.append(f"one noisy repeat classified as {classify(one_noisy_repeat)[0]!r}")

    # A genuine four-repeat Cch1 with one duplicated envelope stays a Cch1.
    cav_noisy = [dom("Ion_trans", s, s + 180, score=85.0) for s in (50, 400, 800, 1200)]
    cav_noisy.append(dom("Ion_trans", 420, 600, score=30.0))  # duplicate of repeat 2
    ok3 = len(dedupe_domains(cav_noisy)) == 4
    print(f"  {'PASS' if ok3 else 'FAIL'}  4 repeats + 1 duplicate -> {len(dedupe_domains(cav_noisy))} (want 4)")
    if not ok3:
        FAILURES.append(f"cav dedupe kept {len(dedupe_domains(cav_noisy))}, want 4")
    ok4 = "Cch1 candidate" in classify(cav_noisy)[0]
    print(f"  {'PASS' if ok4 else 'FAIL'}  noisy Cch1 still called as Cch1 candidate")
    if not ok4:
        FAILURES.append(f"noisy Cch1 classified as {classify(cav_noisy)[0]!r}")

    # Different families overlapping is legitimate and must survive.
    mixed = [dom("Ion_trans", 100, 280), dom("Ion_trans_N", 110, 200)]
    ok5 = len(dedupe_domains(mixed)) == 2
    print(f"  {'PASS' if ok5 else 'FAIL'}  overlapping hits of DIFFERENT families both kept")
    if not ok5:
        FAILURES.append("cross-family overlap wrongly collapsed")

    # Repeat-count thresholds
    print("\nrepeat-count thresholds:")
    three = [dom("Ion_trans", s, s + 180) for s in (50, 400, 800)]
    check("3x Ion_trans", classify(three)[0], "probable Cch1")
    two = [dom("Ion_trans", s, s + 180) for s in (50, 400)]
    check("2x Ion_trans", classify(two)[0], "ambiguous")


def test_pore_flag():
    print("\npore-forming flag:")
    cases = [
        ("Cav/Nav-fold (4x 6TM repeat) - Cch1 candidate", True),
        ("tandem pore (K2P/TOK-like)", True),
        ("P-type ATPase (proton/cation pump)", False),
        ("aquaporin/MIP", False),
        ("accessory/unclassified", False),
        ("Trk/Ktr/HKT transporter", False),
    ]
    for label, want in cases:
        got = is_pore_forming(label)
        ok = got == want
        print(f"  {'PASS' if ok else 'FAIL'}  {label} -> pore={got} (want {want})")
        if not ok:
            FAILURES.append(f"pore flag for {label!r}: got {got}, want {want}")


def test_summarize_end_to_end():
    print("\nend-to-end summarize on synthetic hits:")
    rows = [
        # Saccharomyces: the sparse baseline (TOK1, Cch1, TrpY1-like)
        ("Saccharomyces cerevisiae", "TOK1", [("Ion_trans_2", 60, 140), ("Ion_trans_2", 260, 340)]),
        ("Saccharomyces cerevisiae", "CCH1", [("Ion_trans", s, s + 180) for s in (50, 400, 800, 1200)]),
        ("Saccharomyces cerevisiae", "TRPY1", [("Ion_trans", 300, 480)]),
        ("Saccharomyces cerevisiae", "PMA1", [("Cation_ATPase_N", 10, 80), ("E1-E2_ATPase", 100, 300), ("Hydrolase", 350, 600)]),
        # A recorded species with a couple more candidates
        ("Schizophyllum commune", "SC_TOK", [("Ion_trans_2", 60, 140), ("Ion_trans_2", 260, 340)]),
        ("Schizophyllum commune", "SC_CCH1", [("Ion_trans", s, s + 180) for s in (50, 400, 800, 1200)]),
        ("Schizophyllum commune", "SC_TRP", [("Ank_2", 20, 60), ("Ion_trans", 400, 580)]),
        ("Schizophyllum commune", "SC_KV", [("Ion_trans", 120, 300)]),
        # An AMF
        ("Rhizophagus irregularis", "RiSKC3", [("Ion_trans", 120, 300)]),
        ("Rhizophagus irregularis", "Ri_TRK", [("TrkH", 50, 400)]),
    ]
    with tempfile.TemporaryDirectory() as td:
        hits = os.path.join(td, "hits.tsv")
        with open(hits, "w") as fh:
            fh.write("species\tprotein\tfamily\tenv_from\tenv_to\tbitscore\ti_evalue\tcriterion\n")
            for species, protein, doms in rows:
                for fam, a, b in doms:
                    fh.write(f"{species}\t{protein}\t{fam}\t{a}\t{b}\t80.0\t1e-20\tgathering\n")
        out = os.path.join(td, "results")
        proc = subprocess.run(
            [
                sys.executable,
                os.path.join(ROOT, "bin", "summarize.py"),
                "--hits", hits,
                "--manifest", os.path.join(ROOT, "config", "species_manifest.tsv"),
                "--out-dir", out,
            ],
            capture_output=True,
            text=True,
        )
        ok = proc.returncode == 0
        print(f"  {'PASS' if ok else 'FAIL'}  summarize.py exit {proc.returncode}")
        if not ok:
            FAILURES.append(f"summarize.py failed:\n{proc.stderr}")
            return

        matrix = os.path.join(out, "matrix.tsv")
        with open(matrix) as fh:
            lines = fh.read().strip().split("\n")
        header, body = lines[0].split("\t"), [l.split("\t") for l in lines[1:]]
        ok2 = len(body) == 3
        print(f"  {'PASS' if ok2 else 'FAIL'}  matrix has {len(body)} species rows (want 3)")
        if not ok2:
            FAILURES.append(f"matrix rows: {len(body)}")

        # Manifest join must have populated the ephys column, not left '?'
        idx = header.index("ephys_status")
        statuses = {r[0]: r[idx] for r in body}
        ok3 = statuses.get("Schizophyllum commune") == "extracellular"
        print(f"  {'PASS' if ok3 else 'FAIL'}  manifest join: S. commune ephys={statuses.get('Schizophyllum commune')!r}")
        if not ok3:
            FAILURES.append(f"manifest join failed: {statuses}")

        # Pore counting must exclude the pump
        pidx = header.index("n_pore_proteins")
        sc_yeast = {r[0]: int(r[pidx]) for r in body}.get("Saccharomyces cerevisiae")
        ok4 = sc_yeast == 3  # TOK1, CCH1, TRPY1 but not PMA1
        print(f"  {'PASS' if ok4 else 'FAIL'}  yeast pore count = {sc_yeast} (want 3, pump excluded)")
        if not ok4:
            FAILURES.append(f"yeast pore count {sc_yeast}, want 3")

        if not os.path.exists(os.path.join(out, "summary.txt")):
            FAILURES.append("summary.txt not written")


def test_spearman():
    print("\nrank correlation:")
    from stats import spearman
    for label, got, want in (
            ("same order", spearman([1, 2, 3, 4], [10, 20, 30, 99]), 1.0),
            ("reversed", spearman([1, 2, 3, 4], [4, 3, 2, 1]), -1.0),
            ("with ties", spearman([1, 2, 2, 3], [1, 2, 3, 4]), 0.9487)):
        ok = abs(got - want) < 1e-4
        print(f"  {'PASS' if ok else 'FAIL'}  {label}: rho = {got:.4f} (want {want})")
        if not ok:
            FAILURES.append(f"spearman, {label}: {got} != {want}")


def main():
    print("=" * 68)
    print("fungal-channelome self-test (no network, no sequence data)")
    print("=" * 68)
    test_architectures()
    test_family_names_match_config()
    test_dedupe()
    test_pore_flag()
    test_summarize_end_to_end()
    test_spearman()
    print("\n" + "=" * 68)
    if FAILURES:
        print(f"{len(FAILURES)} FAILURE(S):")
        for f in FAILURES:
            print(f"  - {f}")
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
