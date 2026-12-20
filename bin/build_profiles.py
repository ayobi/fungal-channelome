#!/usr/bin/env python3
"""Build the subset HMM library for the channelome scan.

Reads config/channel_families.tsv, expands any Pfam clans requested there,
resolves every family NAME against the real Pfam-A.hmm, and writes a subset
library plus a resolution report.

The point of resolving by name: if a family has been renamed or retired in the
Pfam release you downloaded, this fails loudly here instead of quietly
contributing zero hits to every species in the matrix.

Usage:
  build_profiles.py --pfam-hmm Pfam-A.hmm[.gz] --clans Pfam-A.clans.tsv[.gz] \
      --families config/channel_families.tsv --out-dir work/profiles
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict

import pyhmmer

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compat import as_str  # noqa: E402


def open_maybe_gz(path, mode="rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def read_family_config(path):
    """Return (wanted_names, roles, clan_requests, notes)."""
    wanted, roles, clans, notes = [], {}, {}, {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                sys.exit(f"malformed family line (need >=3 tab fields): {line!r}")
            name, role, clan_expand = parts[0].strip(), parts[1].strip(), parts[2].strip()
            note = parts[3].strip() if len(parts) > 3 else ""
            wanted.append(name)
            roles[name] = role
            notes[name] = note
            if clan_expand and clan_expand != "-":
                clans[name] = clan_expand
    return wanted, roles, clans, notes


def read_clans(path):
    """Pfam-A.clans.tsv: pfamA_acc, clan_acc, clan_id, pfamA_id, description."""
    by_clan = defaultdict(list)
    clan_of = {}
    with open_maybe_gz(path) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 4:
                continue
            pfam_acc, clan_acc, clan_id, pfam_id = row[0], row[1], row[2], row[3]
            if clan_acc:
                by_clan[clan_acc].append((pfam_acc, pfam_id))
                clan_of[pfam_id] = clan_acc
    return by_clan, clan_of


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pfam-hmm", required=True)
    ap.add_argument("--clans", required=True)
    ap.add_argument("--families", default="config/channel_families.tsv")
    ap.add_argument("--out-dir", default="work/profiles")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    wanted, roles, clan_requests, notes = read_family_config(args.families)
    by_clan, clan_of = read_clans(args.clans)

    # Expand clans. A clan member inherits the role of the family that asked
    # for the expansion, unless it was named explicitly in the config.
    expanded = {}
    for seed, clan_acc in clan_requests.items():
        members = by_clan.get(clan_acc)
        if not members:
            sys.exit(
                f"clan {clan_acc} (requested by {seed}) not found in {args.clans}. "
                "Check the clan accession against this Pfam release."
            )
        for _acc, pfam_id in members:
            if pfam_id not in roles:
                expanded[pfam_id] = (roles[seed], f"clan {clan_acc} member via {seed}")

    target_roles = dict(roles)
    target_notes = dict(notes)
    for pfam_id, (role, note) in expanded.items():
        target_roles[pfam_id] = role
        target_notes[pfam_id] = note

    targets = set(target_roles)
    print(
        f"[build] {len(wanted)} families named in config, "
        f"{len(expanded)} added by clan expansion, {len(targets)} total targets",
        file=sys.stderr,
    )

    # Walk Pfam-A.hmm once, keep the profiles we want.
    # HMMFile reads .gz paths transparently, so no decompression needed here.
    found, out_path = {}, os.path.join(args.out_dir, "channelome.hmm")
    no_ga = []

    with open(out_path, "wb") as out_fh:
        with pyhmmer.plan7.HMMFile(args.pfam_hmm) as hmm_file:
            for hmm in hmm_file:
                name = as_str(hmm.name)
                if name not in targets:
                    continue
                found[name] = as_str(hmm.accession)
                if hmm.cutoffs is None or not hmm.cutoffs.gathering_available():
                    no_ga.append(name)
                hmm.write(out_fh, binary=True)

    missing = sorted(targets - set(found))
    report = os.path.join(args.out_dir, "resolution_report.tsv")
    with open(report, "w") as fh:
        fh.write("family\taccession\trole\tstatus\tnote\n")
        for name in sorted(found):
            status = "ok" if name not in no_ga else "ok_no_gathering_threshold"
            fh.write(
                f"{name}\t{found[name]}\t{target_roles[name]}\t{status}\t{target_notes.get(name,'')}\n"
            )
        for name in missing:
            fh.write(
                f"{name}\t-\t{target_roles[name]}\tMISSING_FROM_PFAM\t{target_notes.get(name,'')}\n"
            )

    print(f"[build] resolved {len(found)} profiles -> {out_path}", file=sys.stderr)
    print(f"[build] report: {report}", file=sys.stderr)
    if no_ga:
        print(
            f"[build] WARNING: no gathering threshold for: {', '.join(sorted(no_ga))} "
            "(scan.py will use --domE fallback for these)",
            file=sys.stderr,
        )
    if missing:
        print(
            "[build] WARNING: these config names are not in this Pfam release and will "
            f"contribute nothing: {', '.join(missing)}",
            file=sys.stderr,
        )
        print(
            "[build] Explicitly-named families that go missing are a config bug. "
            "Look them up on InterPro and fix config/channel_families.tsv.",
            file=sys.stderr,
        )
    if not found:
        sys.exit("[build] nothing resolved - wrong Pfam file?")


if __name__ == "__main__":
    main()
