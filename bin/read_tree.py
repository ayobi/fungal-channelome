#!/usr/bin/env python3
"""Read the domain tree: is each subfamily a real clade, and what is it next to?

The clustering says Gigaspora has 68 of its 85 representative Ion_trans
domains in one subfamily. That is a statement about pairwise identity, not
about history. This asks the tree two questions instead:

  1. Does the subfamily correspond to an actual split in the tree, and how
     clean is it? A radiation should be close to monophyletic. A clustering
     artifact should be scattered.
  2. What sits nearest to it? The closest tips outside the subfamily say
     whether the radiated family has relatives elsewhere in the fungi or
     stands alone.

Self-contained: a small Newick parser, no external packages, no network.
Bipartitions are evaluated on both sides of every edge, so the answers do not
depend on where FastTree happened to root the tree.

Usage:
  read_tree.py [--tree results/domains.nwk] [--annotation results/tree_annotation.tsv]
               [--top 6] [--neighbours 12] [--out results/clades.tsv]
  read_tree.py --self-test
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict


class Node:
    __slots__ = ("name", "length", "children", "parent")

    def __init__(self, name="", length=0.0):
        self.name, self.length = name, length
        self.children, self.parent = [], None


def parse_newick(text):
    """Minimal Newick reader. Internal labels (FastTree support values) are kept."""
    text = text.strip()
    if not text.endswith(";"):
        raise ValueError("Newick must end with ';'")
    pos = 0

    def read_node():
        nonlocal pos
        node = Node()
        if text[pos] == "(":
            pos += 1
            while True:
                child = read_node()
                child.parent = node
                node.children.append(child)
                if text[pos] == ",":
                    pos += 1
                    continue
                if text[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"unexpected {text[pos]!r} at {pos}")
        start = pos
        while pos < len(text) and text[pos] not in ",():;":
            pos += 1
        label = text[start:pos]
        if ":" in label:
            name, _, length = label.partition(":")
            node.name, node.length = name, float(length or 0.0)
        else:
            node.name = label
            if pos < len(text) and text[pos] == ":":
                pos += 1
                start = pos
                while pos < len(text) and text[pos] not in ",():;":
                    pos += 1
                node.length = float(text[start:pos] or 0.0)
        return node

    root = read_node()
    return root


def walk(node):
    yield node
    for c in node.children:
        yield from walk(c)


def tips_of(node):
    return [n for n in walk(node) if not n.children]


def f1(found, want):
    """found/want are sets of tip names."""
    hit = len(found & want)
    if not hit:
        return 0.0, 0.0, 0.0
    precision = hit / len(found)
    recall = hit / len(want)
    return 2 * precision * recall / (precision + recall), precision, recall


def best_split(root, all_tips, want):
    """Best bipartition for `want`, checking both sides of every edge."""
    best = (0.0, 0.0, 0.0, None, None)
    for node in walk(root):
        if node is root:
            continue
        side = frozenset(t.name for t in tips_of(node))
        if not side or len(side) == len(all_tips):
            continue
        for cand in (side, all_tips - side):
            score, prec, rec = f1(cand, want)
            if score > best[0]:
                best = (score, prec, rec, cand, node)
    return best


def depths(root):
    """tip/internal node -> (distance to root, path set) for patristic distance."""
    d, parent_of = {}, {}

    def rec(node, acc):
        d[id(node)] = acc
        for c in node.children:
            parent_of[id(c)] = node
            rec(c, acc + c.length)

    rec(root, 0.0)
    return d, parent_of


def patristic_matrix(root, tips):
    """Distances from every tip to every tip, via root-path depths. Root-independent."""
    d, parent_of = depths(root)
    ancestry = {}
    for t in tips:
        chain, cur = [], t
        while cur is not None:
            chain.append(id(cur))
            cur = parent_of.get(id(cur))
        ancestry[t.name] = chain
    index = {t.name: {nid: i for i, nid in enumerate(ancestry[t.name])} for t in tips}
    dist = {}
    names = [t.name for t in tips]
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            mrca = next(nid for nid in ancestry[a] if nid in index[b])
            dd = d[id_of(tips, a)] + d[id_of(tips, b)] - 2 * d[mrca]
            dist[(a, b)] = dist[(b, a)] = dd
    return dist


_TIP_CACHE = {}


def id_of(tips, name):
    key = id(tips)
    if key not in _TIP_CACHE:
        _TIP_CACHE[key] = {t.name: id(t) for t in tips}
    return _TIP_CACHE[key][name]


def self_test():
    print("self-test (no tree file needed):")
    ok_all = True

    t = parse_newick("((A:0.1,B:0.2)0.9:0.3,(C:0.4,D:0.5)0.8:0.6,E:0.7);")
    names = sorted(n.name for n in tips_of(t))
    ok = names == ["A", "B", "C", "D", "E"]
    print(f"  {'PASS' if ok else 'FAIL'}  parsed 5 tips {names}")
    ok_all &= ok

    all_tips = frozenset(names)
    score, prec, rec, cand, _ = best_split(t, all_tips, {"A", "B"})
    ok = score == 1.0 and cand == frozenset({"A", "B"})
    print(f"  {'PASS' if ok else 'FAIL'}  clean clade AB scores F1 {score:.2f} (want 1.00)")
    ok_all &= ok

    # a group split across the tree should not score 1.0
    score2, _, _, _, _ = best_split(t, all_tips, {"A", "C"})
    ok = score2 < 1.0
    print(f"  {'PASS' if ok else 'FAIL'}  scattered group AC scores F1 {score2:.2f} (want < 1.00)")
    ok_all &= ok

    # complement side is considered: CDE is a clade only as the other side of AB's edge
    score3, _, _, cand3, _ = best_split(t, all_tips, {"C", "D", "E"})
    ok = score3 == 1.0
    print(f"  {'PASS' if ok else 'FAIL'}  complement side found for CDE, F1 {score3:.2f} (want 1.00)")
    ok_all &= ok

    tips = tips_of(t)
    _TIP_CACHE.clear()
    dist = patristic_matrix(t, tips)
    ok = abs(dist[("A", "B")] - 0.3) < 1e-9
    print(f"  {'PASS' if ok else 'FAIL'}  d(A,B) = {dist[('A','B')]:.2f} (want 0.30)")
    ok_all &= ok
    ok = abs(dist[("A", "C")] - (0.1 + 0.3 + 0.6 + 0.4)) < 1e-9
    print(f"  {'PASS' if ok else 'FAIL'}  d(A,C) = {dist[('A','C')]:.2f} (want 1.40)")
    ok_all &= ok

    print("all checks passed" if ok_all else "FAILURES")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", default="results/domains.nwk")
    ap.add_argument("--annotation", default="results/tree_annotation.tsv")
    ap.add_argument("--top", type=int, default=6)
    ap.add_argument("--neighbours", type=int, default=12)
    ap.add_argument("--out", default="results/clades.tsv")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        sys.exit(self_test())
    for p in (args.tree, args.annotation):
        if not os.path.exists(p):
            sys.exit(f"missing {p} - run `make phylogeny` first")

    root = parse_newick(open(args.tree).read())
    tips = tips_of(root)
    all_tips = frozenset(t.name for t in tips)
    print(f"[tree] {len(tips)} tips", file=sys.stderr)

    sub_of, sp_of = {}, {}
    members = defaultdict(set)
    with open(args.annotation) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sub_of[row["tip"]] = row["subfamily"]
            sp_of[row["tip"]] = row["species"]
            members[row["subfamily"]].add(row["tip"])

    present = {s: m & all_tips for s, m in members.items()}
    ranked = sorted(((s, m) for s, m in present.items() if len(m) >= 2),
                    key=lambda kv: -len(kv[1]))[:args.top]
    if not ranked:
        sys.exit("no subfamily with 2+ tips in the tree")

    _TIP_CACHE.clear()
    print("[tree] computing patristic distances", file=sys.stderr)
    dist = patristic_matrix(root, tips)

    out_rows = []
    for sub, want in ranked:
        score, prec, rec, cand, _ = best_split(root, all_tips, want)
        # sorted, so that ties come out the same way in every run
        comp = Counter(sp_of.get(t, "?") for t in sorted(want))
        dom, dn = comp.most_common(1)[0]

        intruders = sorted(cand - want) if cand else []
        outside = [t for t in all_tips if t not in want]
        near = sorted((min(dist[(t, m)] for m in want), t)
                      for t in outside)[:args.neighbours]

        print(f"\n{'=' * 70}")
        print(f"subfamily {sub}")
        print(f"  {len(want)} tips, {len(comp)} species, {100.0*dn/len(want):.0f}% {dom}")
        print(f"  best split in tree: {len(cand) if cand else 0} tips, "
              f"F1 {score:.2f} (purity {prec:.2f}, completeness {rec:.2f})")
        if score >= 0.9:
            print("  -> essentially monophyletic: a real clade, not a clustering artifact")
        elif score >= 0.7:
            print("  -> mostly one clade with some spillover")
        else:
            print("  -> scattered across the tree: treat the subfamily call with caution")
        if intruders:
            ic = Counter(sp_of.get(t, "?") for t in intruders)
            print(f"  inside that split but not in the subfamily: "
                  f"{', '.join(f'{s} x{k}' for s, k in ic.most_common())}")
        print("  nearest tips outside the subfamily:")
        for d, t in near:
            print(f"    {d:7.3f}  {sp_of.get(t,'?'):<32} {t}")
        nsp = Counter(sp_of.get(t, "?") for _, t in near)
        print(f"  nearest-neighbour species: "
              f"{', '.join(f'{s} x{k}' for s, k in nsp.most_common())}")

        out_rows.append({
            "subfamily": sub, "n_tips": len(want), "dominant_species": dom,
            "pct_dominant": round(100.0 * dn / len(want), 1),
            "split_size": len(cand) if cand else 0,
            "f1": round(score, 3), "purity": round(prec, 3), "completeness": round(rec, 3),
            "nearest_species": ";".join(f"{s}:{k}" for s, k in nsp.most_common()),
        })

    cols = list(out_rows[0].keys())
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
