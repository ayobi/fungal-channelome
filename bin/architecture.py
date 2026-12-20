"""Collapse per-protein domain hits into a channel architecture call.

This is the part that turns "has an Ion_trans domain" into something
biologically meaningful. A protein with four tandem Ion_trans repeats is a
Cav/Nav-fold channel (in fungi: a Cch1 candidate). Two tandem Ion_trans_2
pore domains is a TOK/K2P. One Ion_trans plus ankyrin repeats is TRP-like.
Those are different claims about whether the thing could carry a regenerative
signal, and a flat presence/absence table throws the distinction away.

Pure functions, no I/O, so tests/test_logic.py can exercise them without a
single byte of sequence data.
"""
from __future__ import annotations

from collections import Counter

ANKYRIN = {"Ank", "Ank_2", "Ank_3", "Ank_4", "Ank_5"}
PTYPE_ATPASE = {"E1-E2_ATPase", "Cation_ATPase_N", "Cation_ATPase_C", "Hydrolase"}
# Pfam split the old single MS_channel family into these.
MSCS = {"MS_channel_1st", "MS_channel_2nd", "MS_channel_3rd", "MscS_TM", "MscL"}
OSCA = {"RSN1_TM", "RSN1_7TM", "PHM7_cyt"}
PIEZO = {"PIEZO", "Piezo_cap"}


def _overlaps(a, b, max_overlap=0.5):
    """True if two (from, to) envelopes overlap by more than max_overlap of the shorter."""
    (a1, a2), (b1, b2) = a, b
    lo, hi = max(a1, b1), min(a2, b2)
    if hi <= lo:
        return False
    shorter = min(a2 - a1, b2 - b1)
    if shorter <= 0:
        return False
    return (hi - lo) / shorter > max_overlap


def dedupe_domains(domains):
    """Drop overlapping hits of the same family, keeping the best bitscore.

    Pfam often reports several envelopes for one real repeat. Counting those
    naively inflates the repeat count and turns a Kv into a fake Cav.
    `domains` is a list of dicts with family/env_from/env_to/bitscore.
    """
    kept = []
    for dom in sorted(domains, key=lambda d: -d["bitscore"]):
        span = (dom["env_from"], dom["env_to"])
        clash = any(
            k["family"] == dom["family"] and _overlaps(span, (k["env_from"], k["env_to"]))
            for k in kept
        )
        if not clash:
            kept.append(dom)
    return sorted(kept, key=lambda d: d["env_from"])


def classify(domains):
    """Return (architecture_label, evidence_string) for one protein."""
    domains = dedupe_domains(domains)
    n = Counter(d["family"] for d in domains)
    it = n.get("Ion_trans", 0)
    it2 = n.get("Ion_trans_2", 0)
    ank = sum(n.get(f, 0) for f in ANKYRIN)
    cnmp = n.get("cNMP_binding", 0)
    rck = n.get("TrkA_N", 0)
    evidence = "+".join(f"{fam}x{cnt}" if cnt > 1 else fam for fam, cnt in sorted(n.items()))

    if it >= 4:
        label = "Cav/Nav-fold (4x 6TM repeat) - Cch1 candidate"
    elif it == 3:
        # Fungal Cch1 repeats are divergent enough that HMMER often recovers
        # only three of the four. Called as probable rather than ambiguous.
        label = "Cav/Nav-fold (3 of 4 repeats detected) - probable Cch1"
    elif it == 2:
        label = "two 6TM repeats - ambiguous (check gene model and alignment)"
    elif it == 1 and ank >= 1:
        label = "TRP-like (6TM + ankyrin)"
    elif it == 1 and cnmp >= 1:
        label = "CNG/HCN-like (6TM + cyclic-nucleotide binding)"
    elif it == 1:
        label = "single 6TM (Kv/TRP/CNG-like, tetramerising)"
    elif it2 >= 2:
        label = "tandem pore (K2P/TOK-like)"
    elif it2 == 1 and rck >= 1:
        label = "pore + RCK (Kir/Trk-associated)"
    elif it2 == 1:
        label = "single pore-only domain (Kir-like)"
    elif n.get("TrkH", 0) >= 1:
        label = "Trk/Ktr/HKT transporter"
    elif n.get("Voltage_CLC", 0) >= 1:
        label = "CLC chloride channel/antiporter"
    elif any(n.get(f, 0) for f in MSCS):
        label = "mechanosensitive (MscS/MscL family)"
    elif any(n.get(f, 0) for f in OSCA):
        label = "OSCA/TMEM63 hyperosmolality-gated"
    elif any(n.get(f, 0) for f in PIEZO):
        label = "Piezo mechanosensitive"
    elif n.get("P2X_receptor", 0) >= 1:
        label = "P2X ATP-gated"
    elif n.get("MCU", 0) >= 1:
        label = "mitochondrial calcium uniporter"
    elif n.get("Porin_3", 0) >= 1:
        label = "mitochondrial porin (VDAC/Tom40)"
    elif sum(n.get(f, 0) for f in PTYPE_ATPASE) >= 2:
        label = "P-type ATPase (proton/cation pump)"
    elif n.get("MIP", 0) >= 1:
        label = "aquaporin/MIP"
    elif n.get("Mid1", 0) >= 1:
        label = "Mid1 stretch-activated regulatory subunit"
    else:
        label = "accessory/unclassified"

    return label, evidence


def is_pore_forming(label):
    """Whether an architecture call represents a candidate conducting pore."""
    return not (
        label.startswith("accessory")
        or label.startswith("Mid1")
        or label.startswith("P-type")
        or label.startswith("aquaporin")
        or label.startswith("Trk/Ktr")
    )
