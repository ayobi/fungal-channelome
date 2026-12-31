#!/usr/bin/env python3
"""Publication figures, drawn from results/ as vector SVG.

Written with the standard library only, on purpose. The pipeline's other
dependencies (pyhmmer, veryfasttree) are installed; matplotlib is not, and a
figures step that needs a new install is a figures step that does not get run.
SVG is vector, so it rescales to any journal's dpi requirement, and
`rsvg-convert -f pdf` turns it into a LaTeX-ready PDF if one is wanted.

Three figures, each read from a results table rather than transcribed:

  fig1  expansion index per genome          <- results/expansion.tsv
  fig2  concentration into one subfamily    <- results/subfamilies.tsv
  fig3  domain architecture of the family   <- results/family_architecture.tsv

Colours are #1B6CA8 and #D97706, which clear a lightness band, a chroma floor,
adjacent-pair separation under protanopia and tritanopia, and 3:1 contrast on
white. They also differ in lightness, so the figures survive greyscale
printing. Context greys carry no identity and are exempt from that check.

Usage:
  python3 bin/figures.py --selftest
  python3 bin/figures.py --out-dir results/figures
"""

from __future__ import annotations

import argparse
import csv
import html
import os
import statistics
import sys

BLUE = "#1B6CA8"      # the series that carries identity
AMBER = "#D97706"     # the second identity series (fig 3 only)
GREY = "#C8CDD2"      # context / "all others" - no identity, no chroma floor
INK = "#2B3137"       # text
MUTED = "#6B7480"     # secondary text
RULE = "#D7DBDF"      # gridlines, axes

FONT = "DejaVu Sans, Helvetica, Arial, sans-serif"

# A BUSCO duplication fraction at or above this is treated as an uncollapsed
# assembly: the index is still drawn, but hatched and footnoted rather than
# silently ranked first.
DUP_SUSPECT = 20.0


def slug(species: str) -> str:
    """Normalise a species name to spaced form.

    scan.py writes 'Gigaspora margarita', phylogeny.py's tips use
    'Gigaspora_margarita'. Joining the two forms directly matches nothing, and
    a silent miss here draws an empty figure that looks like a real result.
    Every lookup in this file goes through here.
    """
    return species.replace("_", " ").strip()


# --------------------------------------------------------------------------
# tiny SVG builder
# --------------------------------------------------------------------------

class SVG:
    def __init__(self, width: float, height: float):
        self.w, self.h = width, height
        self.parts: list[str] = []
        self.defs: list[str] = []

    def hatch(self, name: str, colour: str) -> str:
        self.defs.append(
            f'<pattern id="{name}" width="6" height="6" '
            f'patternUnits="userSpaceOnUse" patternTransform="rotate(45)">'
            f'<rect width="6" height="6" fill="#FFFFFF"/>'
            f'<line x1="0" y1="0" x2="0" y2="6" stroke="{colour}" '
            f'stroke-width="3"/></pattern>'
        )
        return f"url(#{name})"

    def rect(self, x, y, w, h, fill, rx=0, **kw):
        if w <= 0:
            return
        extra = "".join(f' {k.replace("_", "-")}="{v}"' for k, v in kw.items())
        self.parts.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
            f'fill="{fill}" rx="{rx}"{extra}/>'
        )

    def line(self, x1, y1, x2, y2, stroke=RULE, width=1, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.parts.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{stroke}" stroke-width="{width}"{d}/>'
        )

    def text(self, x, y, s, size=11, fill=INK, anchor="start",
             italic=False, weight="normal"):
        style = ' font-style="italic"' if italic else ""
        self.parts.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT}" '
            f'font-size="{size}" fill="{fill}" text-anchor="{anchor}" '
            f'font-weight="{weight}"{style}>{html.escape(s)}</text>'
        )

    def render(self) -> str:
        defs = f"<defs>{''.join(self.defs)}</defs>" if self.defs else ""
        return (
            f'<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'width="{self.w:.0f}" height="{self.h:.0f}" '
            f'viewBox="0 0 {self.w:.0f} {self.h:.0f}">\n'
            f'{defs}<rect width="{self.w:.0f}" height="{self.h:.0f}" '
            f'fill="#FFFFFF"/>\n' + "\n".join(self.parts) + "\n</svg>\n"
        )


def nice_ticks(hi: float, target: int = 5) -> list[float]:
    """Round tick positions from 0 to at least hi."""
    if hi <= 0:
        return [0.0, 1.0]
    raw = hi / target
    mag = 10 ** (len(str(int(raw))) - 1) if raw >= 1 else 0.1
    for mult in (1, 2, 2.5, 5, 10):
        step = mag * mult
        if raw <= step:
            break
    ticks, t = [], 0.0
    while t < hi + step * 0.5:
        ticks.append(round(t, 6))
        t += step
    # The loop can stop one step short of hi (hi=85, step=20 -> last tick 80),
    # which silently draws the largest bar outside the plot area. Guard it.
    if ticks[-1] < hi:
        ticks.append(round(ticks[-1] + step, 6))
    return ticks


# --------------------------------------------------------------------------
# input
# --------------------------------------------------------------------------

def read_tsv(path: str, required: tuple[str, ...]) -> list[dict]:
    if not os.path.exists(path):
        raise SystemExit(
            f"missing input: {path}\n"
            f"Run the step that produces it before `make figures`."
        )
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t", restkey="__extra__"))
    if not rows:
        raise SystemExit(f"{path} has a header but no data rows.")
    for col in required:
        if col not in rows[0]:
            raise SystemExit(
                f"{path} has no '{col}' column (found: "
                f"{', '.join(k for k in rows[0] if k)}).\n"
                f"The table's format changed; this script needs updating."
            )
    for n, r in enumerate(rows, 2):
        if "__extra__" in r or any(r.get(c) is None for c in required):
            raise SystemExit(
                f"{path} line {n}: row does not match the header. A short or "
                f"long row shifts every later value, so this is refused "
                f"rather than parsed."
            )
    return rows


def read_manifest(path: str) -> dict[str, dict]:
    """species -> {clade, ephys_status}. Absent file is not fatal."""
    out: dict[str, dict] = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            out[slug(f[0])] = {"clade": f[2], "ephys_status": f[5]}
    return out


def read_busco(path: str) -> dict[str, float]:
    """species -> duplicated_pct. Absent file just means no hatching."""
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = {}
    for r in rows:
        if r.get("species") and r.get("duplicated_pct"):
            try:
                out[slug(r["species"])] = float(r["duplicated_pct"])
            except ValueError:
                pass
    return out


# --------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------

ROW, GAP, BAR = 26.0, 0.0, 14.0
# PAD_T leaves room for the reference-line labels drawn above the plot;
# at 56 they landed on the subtitle.
PAD_L, PAD_R, PAD_T = 200.0, 96.0, 76.0


def figure1(expansion, busco, manifest, threshold=1.5) -> str:
    rows = []
    for r in expansion:
        try:
            rows.append((slug(r["species"]), float(r["expansion_index"])))
        except (ValueError, KeyError):
            continue
    if not rows:
        raise SystemExit("expansion.tsv yielded no usable rows.")
    rows.sort(key=lambda t: -t[1])

    dikarya = [v for s, v in rows
               if manifest.get(s, {}).get("clade", "").startswith(
                   ("Ascomycota", "Basidiomycota"))]
    dmed = statistics.median(dikarya) if dikarya else None

    hi = max(v for _, v in rows)
    ticks = nice_ticks(hi)
    plot_w = 560.0
    h = PAD_T + len(rows) * ROW + 72
    s = SVG(PAD_L + plot_w + PAD_R, h)
    hatched = s.hatch("dup", BLUE)

    def X(v):
        return PAD_L + (v / ticks[-1]) * plot_w

    s.text(14, 24, "Expansion index by genome", size=13, weight="bold")
    s.text(14, 41, "channel genes per 1k proteins, over a control-family "
                   "rate, normalised to the median", size=10.5, fill=MUTED)

    for t in ticks:
        s.line(X(t), PAD_T, X(t), PAD_T + len(rows) * ROW, stroke=RULE)
        s.text(X(t), PAD_T + len(rows) * ROW + 18, f"{t:g}",
               size=10, fill=MUTED, anchor="middle")

    any_dup = False
    for i, (sp, val) in enumerate(rows):
        y = PAD_T + i * ROW + (ROW - BAR) / 2
        dup = busco.get(sp)
        suspect = dup is not None and dup >= DUP_SUSPECT
        any_dup = any_dup or suspect
        s.rect(PAD_L, y, X(val) - PAD_L, BAR,
               hatched if suspect else BLUE, rx=3,
               **({"stroke": BLUE, "stroke_width": 1} if suspect else {}))
        s.text(PAD_L - 10, y + BAR - 3, sp, size=11, anchor="end", italic=True)
        label = f"{val:.2f}" + (f"  ({dup:.1f}% dup.)" if suspect else "")
        s.text(X(val) + 7, y + BAR - 3, label, size=10,
               fill=MUTED if suspect else INK)

    bot = PAD_T + len(rows) * ROW
    s.line(PAD_L, bot, PAD_L + plot_w, bot, stroke=RULE)

    for val, lab, dash in ((threshold, f"threshold {threshold:g}", "4 3"),
                           (dmed, "Dikarya median", "1 3")):
        if val is None:
            continue
        s.line(X(val), PAD_T - 10, X(val), bot, stroke=MUTED, dash=dash)
        s.text(X(val), PAD_T - 16, lab, size=9.5, fill=MUTED, anchor="middle")

    note = ("Hatched: BUSCO duplication at or above "
            f"{DUP_SUSPECT:g}%, consistent with an uncollapsed assembly.")
    if any_dup:
        s.text(14, h - 18, note, size=9.5, fill=MUTED)
    return s.render()


def figure2(subfam) -> str:
    rows = []
    for r in subfam:
        try:
            reps = int(r["n_representatives"])
            largest = int(r["largest_subfamily"])
        except (ValueError, KeyError):
            continue
        if reps > 0:
            rows.append((slug(r["species"]), largest, reps))
    if not rows:
        raise SystemExit("subfamilies.tsv yielded no usable rows.")
    rows.sort(key=lambda t: -(t[1] / t[2]))

    hi = max(reps for _, _, reps in rows)
    ticks = nice_ticks(hi)
    plot_w = 520.0
    h = PAD_T + len(rows) * ROW + 72
    s = SVG(PAD_L + plot_w + PAD_R + 24, h)

    def X(v):
        return PAD_L + (v / ticks[-1]) * plot_w

    s.text(14, 24, "Concentration of channel domains into one subfamily",
           size=13, weight="bold")
    s.text(14, 41, "Ion_trans representatives after collapsing "
                   "near-identical copies at 95% identity", size=10.5,
           fill=MUTED)

    lx = PAD_L + plot_w - 150
    s.rect(lx, 30, 10, 10, BLUE, rx=2)
    s.text(lx + 16, 39, "largest subfamily", size=10, fill=MUTED)
    s.rect(lx, 30 + 15, 10, 10, GREY, rx=2)
    s.text(lx + 16, 39 + 15, "all others", size=10, fill=MUTED)

    for t in ticks:
        s.line(X(t), PAD_T, X(t), PAD_T + len(rows) * ROW, stroke=RULE)
        s.text(X(t), PAD_T + len(rows) * ROW + 18, f"{t:g}",
               size=10, fill=MUTED, anchor="middle")

    for i, (sp, largest, reps) in enumerate(rows):
        y = PAD_T + i * ROW + (ROW - BAR) / 2
        x1 = X(largest)
        s.rect(PAD_L, y, x1 - PAD_L, BAR, BLUE, rx=3)
        # 2px surface gap so the two segments read as separate marks
        s.rect(x1 + 2, y, max(0.0, X(reps) - x1 - 2), BAR, GREY, rx=3)
        s.text(PAD_L - 10, y + BAR - 3, sp, size=11, anchor="end", italic=True)
        s.text(X(reps) + 8, y + BAR - 3,
               f"{largest}/{reps}  ({100.0 * largest / reps:.0f}%)", size=10)

    bot = PAD_T + len(rows) * ROW
    s.line(PAD_L, bot, PAD_L + plot_w, bot, stroke=RULE)
    s.text(14, h - 18, "Bars are counts of representatives; the percentage is "
                       "the share in the largest subfamily.", size=9.5,
           fill=MUTED)
    return s.render()


def architecture_tracks(rows, long_n=500):
    """[(species, members like this, all members, N-terminal, channel, C-terminal)]

    Each Gigaspora species gives two tracks: members with a long N-terminal
    region and members without. Segment lengths are medians within the track.
    """
    tracks = []
    for with_n in (True, False):
        for sp in ("Gigaspora_margarita", "Gigaspora_rosea"):
            mine = [r for r in rows if r["species"] == sp]
            part = [r for r in mine if (int(r["n_term"]) >= long_n) == with_n]
            if not part:
                continue
            c_term = [int(r["c_term"]) for r in part if int(r["c_term"])]
            tracks.append((
                sp.replace("_", " "), len(part), len(mine),
                round(statistics.median(int(r["n_term"]) for r in part))
                if with_n else 0,
                round(statistics.median(int(r["annotated"]) for r in part)),
                round(statistics.median(c_term)) if c_term else 0))
    return tracks


def figure3(tracks) -> str:
    """Architecture tracks, strictly to scale in residues.

    Deliberately carries no per-track total. Each segment length is a median
    over the track, and medians are not additive, so a printed sum would not
    match the median protein length. The scale axis gives the residue
    positions; the measured medians belong in the caption.
    """
    total = max(n + ch + c for *_, n, ch, c in tracks)
    plot_w, th, step = 470.0, 24.0, 42
    height = 76 + len(tracks) * step + 78
    s = SVG(PAD_L + plot_w + 130, height)
    hatched = s.hatch("nterm", MUTED)

    def W(aa):
        return (aa / total) * plot_w

    s.text(14, 24, "Domain architecture of the radiated channel family",
           size=13, weight="bold")
    s.text(14, 41, "segment lengths are medians, drawn to scale in residues",
           size=10.5, fill=MUTED)

    for i, (sp, n, of, n_term, channel, c_term) in enumerate(tracks):
        y = 76 + i * step
        x = PAD_L
        for aa, colour in ((n_term, None), (channel, BLUE), (c_term, AMBER)):
            if not aa:
                continue
            s.rect(x, y, W(aa) - 2, th, colour or hatched, rx=3,
                   **({} if colour else {"stroke": MUTED, "stroke_width": 1}))
            cx = x + W(aa) / 2 - 1
            if colour is None:
                # hatching shows through text; clear a patch for it
                s.rect(cx - len(str(aa)) * 3.6 - 4, y + th / 2 - 8,
                       len(str(aa)) * 7.2 + 8, 16, "#FFFFFF", rx=3)
            s.text(cx, y + th / 2 + 4, f"{aa}", size=10, anchor="middle",
                   fill="#FFFFFF" if colour else INK)
            x += W(aa)
        s.text(PAD_L - 10, y + th / 2 + 4, sp, size=11, anchor="end",
               italic=True)
        s.text(x + 8, y + th / 2 + 4, f"{n} of {of} members", size=10.5,
               fill=MUTED)

    # residue scale, in place of a per-track total that would not be true
    axis_y = 76 + len(tracks) * step - 4
    s.line(PAD_L, axis_y, PAD_L + plot_w, axis_y, stroke=RULE)
    for t in nice_ticks(total):
        if t > total:
            continue
        s.line(PAD_L + W(t), axis_y, PAD_L + W(t), axis_y + 4, stroke=RULE)
        s.text(PAD_L + W(t), axis_y + 16, f"{t:g}", size=9.5, fill=MUTED,
               anchor="middle")

    ly, lx = axis_y + 34, PAD_L
    for name, colour in (("Ion_trans domain", BLUE),
                         ("C-terminal region, no Pfam match", AMBER),
                         ("N-terminal region, no Pfam match", None)):
        s.rect(lx, ly, 10, 10, colour or hatched, rx=2,
               **({} if colour else {"stroke": MUTED, "stroke_width": 1}))
        s.text(lx + 16, ly + 9, name, size=10, fill=MUTED)
        lx += 130 if name.startswith("Ion") else 215
    return s.render()


# --------------------------------------------------------------------------

def selftest() -> int:
    import tempfile
    ok = True
    with tempfile.TemporaryDirectory() as td:
        exp = os.path.join(td, "expansion.tsv")
        with open(exp, "w") as fh:
            fh.write("species\tn_proteins\tchannel\tcontrol\tchannel_per_1k\t"
                     "control_per_1k\texpansion_index\n")
            for sp, idx in (("Allomyces macrogynus", 2.810),
                            ("Gigaspora margarita", 2.370),
                            ("Spizellomyces punctatus", 2.110),
                            ("Gigaspora rosea", 1.260),
                            ("Neurospora crassa", 0.930),
                            ("Schizophyllum commune", 0.780)):
                fh.write(f"{sp}\t20000\t40\t900\t2.0\t45.0\t{idx:.3f}\n")

        sub = os.path.join(td, "subfamilies.tsv")
        with open(sub, "w") as fh:
            fh.write("species\tn_raw_domains\tn_representatives\t"
                     "n_subfamilies\tlargest_subfamily\t"
                     "pct_of_reps_in_largest\n")
            for sp, reps, big in (("Gigaspora margarita", 85, 71),
                                  ("Gigaspora rosea", 62, 46),
                                  ("Rhizophagus irregularis", 48, 21),
                                  ("Neurospora crassa", 18, 2)):
                fh.write(f"{sp}\t{reps + 20}\t{reps}\t6\t{big}\t"
                         f"{100.0 * big / reps:.1f}\n")

        bus = os.path.join(td, "busco.tsv")
        with open(bus, "w") as fh:
            fh.write("species\tcomplete_pct\tduplicated_pct\tmissing_pct\n")
            fh.write("Allomyces macrogynus\t97.0\t64.6\t1.0\n")
            fh.write("Gigaspora margarita\t94.7\t17.7\t3.0\n")
            fh.write("Gigaspora rosea\t93.5\t2.9\t3.7\n")

        man = os.path.join(td, "manifest.tsv")
        with open(man, "w") as fh:
            fh.write("# comment line\n")
            fh.write("Neurospora crassa\tOR74A\tAscomycota/Sordariomycetes\t"
                     "saprotroph\tseptate\tintracellular\tref\tncbi\tnote\n")
            fh.write("Schizophyllum commune\tH4-8\t"
                     "Basidiomycota/Agaricomycetes\twhite rot\tseptate\t"
                     "extracellular\tref\tjgi\tnote\n")

        e = read_tsv(exp, ("species", "expansion_index"))
        f = read_tsv(sub, ("species", "n_representatives",
                           "largest_subfamily"))
        b, m = read_busco(bus), read_manifest(man)

        checks = [
            ("expansion rows parsed", len(e) == 6),
            ("subfamily rows parsed", len(f) == 4),
            ("busco duplication read", abs(b["Allomyces macrogynus"] - 64.6)
             < 1e-9),
            ("manifest clade read",
             m["Neurospora crassa"]["clade"].startswith("Ascomycota")),
            ("underscore form normalises", slug("Gigaspora_margarita")
             == "Gigaspora margarita"),
        ]
        arch = [{"species": sp, "n_term": n, "annotated": "240", "c_term": c}
                for sp, n, c in (("Gigaspora_margarita", "720", "119"),
                                 ("Gigaspora_margarita", "0", "0"),
                                 ("Gigaspora_rosea", "750", "119"),
                                 ("Gigaspora_rosea", "80", "119"))]
        tracks = architecture_tracks(arch)
        checks.append(("fig3 splits each species by the N-terminal region",
                       [t[:4] for t in tracks]
                       == [("Gigaspora margarita", 1, 2, 720),
                           ("Gigaspora rosea", 1, 2, 750),
                           ("Gigaspora margarita", 1, 2, 0),
                           ("Gigaspora rosea", 1, 2, 0)]))
        svgs = {"fig1": figure1(e, b, m), "fig2": figure2(f),
                "fig3": figure3(tracks)}
        for name, doc in svgs.items():
            checks.append((f"{name} is well-formed svg",
                           doc.startswith("<?xml") and
                           doc.rstrip().endswith("</svg>")))
        # the hatch must actually fire for the 64.6% assembly, or the figure
        # silently ranks a bad assembly first with no mark on it
        checks.append(("high-duplication genome is hatched",
                       "url(#dup)" in svgs["fig1"]))
        # Segment widths must be proportional to residue counts, and no track
        # may be labelled with a sum of medians: medians do not add up, so the
        # sum (here 720 + 240 + 119 = 1079) is not the median protein length.
        f3 = figure3(tracks)
        checks.append(("fig3 carries no summed total", "1079" not in f3))
        widths = [float(w) for w in __import__("re").findall(
            r'<rect x="[\d.]+" y="76\.00" width="([\d.]+)"', f3)]
        checks.append(("fig3 segments are to scale",
                       len(widths) == 3 and
                       abs((widths[1] + 2) / (widths[2] + 2)
                           - 240 / 119) < 0.02))

        for label, passed in checks:
            print(f"  {'PASS' if passed else 'FAIL'}  {label}")
            ok = ok and passed
    print("\nself-test:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--expansion", default="results/expansion.tsv")
    ap.add_argument("--subfamilies", default="results/subfamilies.tsv")
    ap.add_argument("--busco", default="results/busco.tsv")
    ap.add_argument("--manifest", default="config/species_manifest.tsv")
    ap.add_argument("--out-dir", default="results/figures")
    ap.add_argument("--threshold", type=float, default=1.5)
    ap.add_argument("--architecture", default="results/family_architecture.tsv")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return selftest()

    exp = read_tsv(args.expansion, ("species", "expansion_index"))
    sub = read_tsv(args.subfamilies,
                   ("species", "n_representatives", "largest_subfamily"))
    busco = read_busco(args.busco)
    man = read_manifest(args.manifest)
    arch = read_tsv(args.architecture, ("species", "n_term", "annotated",
                                        "c_term"))

    if not busco:
        print(f"[warn] {args.busco} not found: no assembly-quality hatching "
              f"in figure 1.", file=sys.stderr)
    if not man:
        print(f"[warn] {args.manifest} not found: no Dikarya median line.",
              file=sys.stderr)

    os.makedirs(args.out_dir, exist_ok=True)
    out = {
        "fig1.svg": figure1(exp, busco, man, args.threshold),
        "fig2.svg": figure2(sub),
        "fig3.svg": figure3(architecture_tracks(arch)),
    }
    for name, doc in out.items():
        path = os.path.join(args.out_dir, name)
        with open(path, "w") as fh:
            fh.write(doc)
        print(f"[ok]   {path}")

    print(f"\n{len(exp)} genomes in figure 1, {len(sub)} in figure 2.")
    print("SVG is vector. For a LaTeX-ready PDF:")
    print(f"  for f in {args.out_dir}/*.svg; do "
          f"rsvg-convert -f pdf -o \"${{f%.svg}}.pdf\" \"$f\"; done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
