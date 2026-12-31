#!/usr/bin/env python3
"""The recorded-vs-not comparison, computed from the tables rather than by hand.

The manuscript reports a permutation p, a Cliff's delta and a Fisher test for
the phylogeny confound. Until now nothing in the repository produced them, so
the numbers in the text could not be checked against the data and the grouping
behind them was not written down anywhere. That is the gap this closes.

The grouping is the whole argument, so it is an explicit argument here rather
than a default buried in the code. config/species_manifest.tsv records six
ephys_status values, and they do not mean the same thing:

  intracellular, extracellular, membrane_pot
      somebody put an electrode on the organism and recorded it.
  galvanotropism
      the organism reorients in an applied field. That is a response to
      electricity, not a recording of the organism's own activity.
  channel_char
      a channel from that species was characterised, usually in a
      heterologous system. That is molecular evidence, not a recording.
  none
      nothing found.

--group recorded   : intracellular, extracellular, membrane_pot vs the rest.
                     The reading that matches the phrase "species with
                     published electrophysiology".
--group any-ephys  : anything but none vs none. The looser reading.

Both are reported by default, because a result that holds under one and not
the other is a result about the grouping, and the reader should see that.

No scipy: the tests are short enough to write exactly, and an exact Fisher
beats an approximation on counts this small.
"""

from __future__ import annotations

import argparse
import csv
import math
import random
import statistics
import sys

RECORDING = {"intracellular", "extracellular", "membrane_pot"}
ANY_EPHYS_EXCLUDES = {"none", ""}
DIKARYA = ("Ascomycota", "Basidiomycota")


def read_manifest(path):
    out = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 7:
            continue
        out[f[0]] = {"clade": f[2], "ephys": f[5], "ref": f[6]}
    return out


def read_expansion(path):
    with open(path) as fh:
        return {r["species"]: float(r["expansion_index"])
                for r in csv.DictReader(fh, delimiter="\t")}


def cliffs_delta(a, b):
    """P(a>b) - P(a<b). Sign follows the order of the arguments."""
    gt = sum(1 for x in a for y in b if x > y)
    lt = sum(1 for x in a for y in b if x < y)
    return (gt - lt) / (len(a) * len(b))


def perm_test(a, b, n_perm=100000, seed=0):
    """Two-sided permutation test on the difference of medians."""
    obs = statistics.median(a) - statistics.median(b)
    pool, na = list(a) + list(b), len(a)
    rng = random.Random(seed)
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(pool)
        d = statistics.median(pool[:na]) - statistics.median(pool[na:])
        if abs(d) >= abs(obs) - 1e-12:
            ge += 1
    return obs, (ge + 1) / (n_perm + 1)


def fisher_exact(a, b, c, d):
    """Two-sided Fisher exact on a 2x2 table, by summing tables at most
    as probable as the observed one."""
    n = a + b + c + d
    r1, r2, c1 = a + b, c + d, a + c

    def prob(x):
        return (math.comb(r1, x) * math.comb(r2, c1 - x)) / math.comb(n, c1)

    p_obs = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return sum(prob(x) for x in range(lo, hi + 1)
               if prob(x) <= p_obs + 1e-12)


def ranks(values):
    """Ranks from 1, with tied values given their mean rank."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            out[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return out


def spearman(x, y):
    """Spearman's rho: the correlation of the ranks."""
    x, y = ranks(x), ranks(y)
    mx, my = statistics.fmean(x), statistics.fmean(y)
    top = sum((a - mx) * (b - my) for a, b in zip(x, y))
    return top / math.sqrt(sum((a - mx) ** 2 for a in x)
                           * sum((b - my) ** 2 for b in y))


def quality(path, scored, man):
    """Does the index follow assembly quality? Printed for all species and
    within the two halves of the tree, because both could follow phylogeny."""
    with open(path) as fh:
        busco = {r["species"]: r for r in csv.DictReader(fh, delimiter="\t")}
    both = [s for s in scored if s in busco]
    dikarya = [s for s in both
               if man.get(s, {}).get("clade", "").startswith(DIKARYA)]
    print(f"\n{'=' * 68}\nSpearman's rho of the index with BUSCO")
    print(f"  {'':<18}{'n':>3}{'duplicated':>13}{'complete':>11}")
    for label, group in (("all species", both), ("Dikarya", dikarya),
                         ("early-diverging",
                          [s for s in both if s not in dikarya])):
        index = [scored[s] for s in group]
        rho = [spearman(index, [float(busco[s][c]) for s in group])
               for c in ("duplicated_pct", "complete_pct")]
        print(f"  {label:<18}{len(group):>3}{rho[0]:>+13.2f}{rho[1]:>+11.2f}")


def power_sim(n_a, n_b, effect, spread, n_sim=4000, alpha=0.05, seed=1):
    """Chance of detecting a multiplicative effect at these group sizes.

    Lognormal around 1.0, because the index is a ratio and cannot go
    negative. Rough by design: it answers 'is this study big enough to see
    an effect that size', not 'what exactly is the power'.
    """
    rng = random.Random(seed)
    hits = 0
    for _ in range(n_sim):
        a = [math.exp(rng.gauss(math.log(effect), spread)) for _ in range(n_a)]
        b = [math.exp(rng.gauss(0.0, spread)) for _ in range(n_b)]
        _, p = perm_test(a, b, n_perm=600, seed=rng.randrange(10**6))
        hits += p < alpha
    return hits / n_sim


def run(label, scored, man, n_perm, do_power):
    rec = {s: v for s, v in scored.items() if label_of(s, man, label)}
    non = {s: v for s, v in scored.items() if not label_of(s, man, label)}
    print(f"\n{'=' * 68}\ngrouping: {label}")
    print(f"  recorded     n={len(rec):2d}  median {statistics.median(rec.values()):.3f}"
          if rec else "  recorded     n=0")
    print(f"  not recorded n={len(non):2d}  median {statistics.median(non.values()):.3f}"
          if non else "  not recorded n=0")
    if len(rec) < 2 or len(non) < 2:
        print("  too few in one group to test.")
        return
    print(f"\n  recorded:     {', '.join(sorted(rec, key=rec.get, reverse=True))}")
    print(f"  not recorded: {', '.join(sorted(non, key=non.get, reverse=True))}")

    a, b = list(rec.values()), list(non.values())
    diff, p = perm_test(a, b, n_perm=n_perm)
    d = cliffs_delta(a, b)
    print(f"\n  difference of medians (recorded - not) = {diff:+.3f}")
    print(f"  permutation p = {p:.4f}   Cliff's delta = {d:+.3f}")

    # the same test with the uncollapsed assembly dropped
    drop = "Allomyces macrogynus"
    if drop in scored:
        a2 = [v for s, v in rec.items() if s != drop]
        b2 = [v for s, v in non.items() if s != drop]
        if len(a2) >= 2 and len(b2) >= 2:
            _, p2 = perm_test(a2, b2, n_perm=n_perm)
            d2 = cliffs_delta(a2, b2)
            print(f"  excluding {drop}: p = {p2:.4f}  delta = {d2:+.3f}")

    # phylogeny confound: is being recorded the same thing as being Dikarya?
    rd = sum(1 for s in rec if man.get(s, {}).get("clade", "").startswith(DIKARYA))
    nd = sum(1 for s in non if man.get(s, {}).get("clade", "").startswith(DIKARYA))
    print(f"\n  Dikarya among recorded:     {rd}/{len(rec)}")
    print(f"  Dikarya among not recorded: {nd}/{len(non)}")
    print(f"  Fisher exact p = "
          f"{fisher_exact(rd, len(rec) - rd, nd, len(non) - nd):.4f}")

    if do_power:
        spread = statistics.stdev(math.log(v) for v in scored.values() if v > 0)
        pw = power_sim(len(rec), len(non), 1.5, spread)
        print(f"\n  power to detect a 1.5x effect at n={len(rec)}/{len(non)}: "
              f"{pw:.0%}  (log-sd {spread:.2f})")


def label_of(species, man, mode):
    st = man.get(species, {}).get("ephys", "none")
    return st in RECORDING if mode == "recorded" else st not in ANY_EPHYS_EXCLUDES


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expansion", default="results/expansion.tsv")
    ap.add_argument("--manifest", default="config/species_manifest.tsv")
    ap.add_argument("--busco", help="also correlate the index with BUSCO")
    ap.add_argument("--group", choices=["recorded", "any-ephys", "both"],
                    default="both")
    ap.add_argument("--exclude", action="append", default=[],
                    help="species to drop entirely; repeatable")
    ap.add_argument("--perm", type=int, default=100000)
    ap.add_argument("--power", action="store_true")
    args = ap.parse_args()

    man = read_manifest(args.manifest)
    scored = {s: v for s, v in read_expansion(args.expansion).items()
              if s not in args.exclude}
    print(f"{len(scored)} scored genomes")

    missing = [s for s in scored if s not in man]
    if missing:
        print(f"\n[warn] not in the manifest, so ungrouped: {missing}")

    # A status of 'none' alongside a populated reference is a contradiction,
    # and it silently moves a species between groups. Surface it.
    for s in scored:
        e = man.get(s, {})
        if e.get("ephys") == "none" and e.get("ref", "-") not in ("-", ""):
            print(f"\n[warn] {s}: ephys_status is 'none' but a reference is "
                  f"recorded:\n        {e['ref'][:96]}\n        This species "
                  f"counts as not-recorded in every test below. If that is "
                  f"wrong, fix the manifest, not the statistics.")

    print(f"\n  Dikarya median = "
          f"{statistics.median(v for s, v in scored.items() if man.get(s, {}).get('clade', '').startswith(DIKARYA)):.3f}")

    for mode in (["recorded", "any-ephys"] if args.group == "both"
                 else [args.group]):
        run(mode, scored, man, args.perm, args.power)
    if args.busco:
        quality(args.busco, scored, man)
    return 0


if __name__ == "__main__":
    sys.exit(main())
