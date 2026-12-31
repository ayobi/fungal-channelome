#!/usr/bin/env python3
"""Would more genomes help? Power of the recorded-vs-not test (Table 2).

bin/stats.py tests whether fungi with electrical recordings carry more ion
channel genes. This script asks how often that test would find a real
difference, for the two groupings of this study and for larger ones.

For each pair of group sizes and each effect, many times over:

  1. Make up an expansion index for every species. The values are lognormal,
     because the index is a ratio. Their spread is the one seen in
     results/expansion.tsv. The recorded group is raised by the effect.
  2. Run the test from bin/stats.py: a two-sided permutation test on the
     difference of medians.
  3. Count how often p is below 0.05. That share is the power.

It is a simulation, so expect an error of about one percentage point.

Needs numpy. Takes about two minutes.

Usage:
  power_table.py [--expansion results/expansion.tsv]
                 [--manifest config/species_manifest.tsv]
  power_table.py --self-test
"""
from __future__ import annotations

import argparse
import math
import os
import statistics
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stats import label_of, perm_test, read_expansion, read_manifest  # noqa: E402

EFFECTS = (1.5, 2.0)
# Two larger designs: 12 species with recordings against 20 or 40 without.
LARGER = ((12, 20), (12, 40))


def medians(x):
    """Median along the last axis. Faster than np.median on small groups."""
    n = x.shape[-1]
    k = n // 2
    if n % 2:
        return np.partition(x, k, axis=-1)[..., k]
    part = np.partition(x, (k - 1, k), axis=-1)
    return 0.5 * (part[..., k - 1] + part[..., k])


def p_values(x, n_a, n_perm, rng):
    """Permutation p for each row of x. The first n_a columns are group a."""
    n = x.shape[1]
    observed = np.abs(medians(x[:, :n_a]) - medians(x[:, n_a:]))
    splits = rng.permuted(np.tile(np.arange(n), (n_perm, 1)), axis=1)
    diff = np.abs(medians(x[:, splits[:, :n_a]]) - medians(x[:, splits[:, n_a:]]))
    as_big = (diff >= observed[:, None] - 1e-12).sum(axis=1)
    return (as_big + 1) / (n_perm + 1)


def power(n_a, n_b, effect, spread, n_sim, n_perm, rng, alpha=0.05, chunk=50):
    """Share of made-up datasets in which the test gives p < alpha.

    The datasets in one chunk share the same random splits, which saves time.
    """
    found = done = 0
    while done < n_sim:
        m = min(chunk, n_sim - done)
        logs = rng.normal(0.0, spread, (m, n_a + n_b))
        logs[:, :n_a] += math.log(effect)
        found += int((p_values(np.exp(logs), n_a, n_perm, rng) < alpha).sum())
        done += m
    return found / n_sim


def self_test():
    print("self-test (made-up numbers only):")
    ok_all = True

    def check(ok, text):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(f"  {'PASS' if ok else 'FAIL'}  {text}")

    rng = np.random.default_rng(1)
    x = rng.normal(size=(40, 7))
    y = rng.normal(size=(40, 8))
    check(np.allclose(medians(x), np.median(x, axis=1))
          and np.allclose(medians(y), np.median(y, axis=1)),
          "medians agree with numpy, odd and even group sizes")

    rows = np.exp(rng.normal(0, 0.44, (6, 16)))
    fast = p_values(rows, 5, 20000, rng)
    slow = [perm_test(list(r[:5]), list(r[5:]), n_perm=20000)[1] for r in rows]
    gap = max(abs(f - s) for f, s in zip(fast, slow))
    check(gap < 0.02, f"p-values agree with bin/stats.py (largest gap {gap:.3f})")

    null = power(12, 20, 1.0, 0.44, 3000, 500, rng)
    check(0.03 < null < 0.07,
          f"with no real effect it says yes about 5% of the time ({null:.1%})")

    small, big = (power(12, 20, e, 0.44, 1000, 500, rng) for e in (1.2, 2.0))
    check(small < 0.35 and big > 0.90,
          f"a larger effect is found more often ({small:.0%}, then {big:.0%})")

    print("\nself-test passed" if ok_all else "\nSELF-TEST FAILED")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expansion", default="results/expansion.tsv")
    ap.add_argument("--manifest", default="config/species_manifest.tsv")
    ap.add_argument("--sims", type=int, default=10000)
    ap.add_argument("--perm", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()

    for path in (args.expansion, args.manifest):
        if not os.path.exists(path):
            sys.exit(f"missing {path} - run `make control` first")
    man = read_manifest(args.manifest)
    index = read_expansion(args.expansion)
    spread = statistics.stdev(math.log(v) for v in index.values() if v > 0)

    sizes = []
    for mode, note in (("recorded", "recordings only"),
                       ("any-ephys", "any evidence")):
        n_a = sum(label_of(s, man, mode) for s in index)
        sizes.append((n_a, len(index) - n_a, note))
    sizes += [(a, b, "") for a, b in LARGER]

    print(f"{len(index)} scored genomes, standard deviation of the logged "
          f"index {spread:.3f}")
    print(f"{args.sims} made-up datasets per number, {args.perm} permutations "
          f"each, seed {args.seed}\n")
    heads = [f"{e:g}x effect" for e in EFFECTS]
    print(f"  {'recorded / control':<28}" + "".join(f"{h:>13}" for h in heads),
          flush=True)

    rng = np.random.default_rng(args.seed)
    for n_a, n_b, note in sizes:
        label = f"{n_a} / {n_b}" + (f" ({note})" if note else "")
        line = f"  {label:<28}"
        for e in EFFECTS:
            share = power(n_a, n_b, e, spread, args.sims, args.perm, rng)
            line += f"{share:>13.1%}"
        print(line, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
