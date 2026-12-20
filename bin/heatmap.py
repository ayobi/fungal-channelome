#!/usr/bin/env python3
"""Render the species x architecture matrix as a standalone HTML heatmap.

Reads results/matrix.tsv (and results/diagnosis.tsv if present, for proteome
sizes) and writes a single self-contained HTML file - no CDN, no network, no
build step. Open it in a browser.

Counts span two orders of magnitude across this dataset, so the colour scale is
logarithmic; a linear ramp would leave every cell white except one. The toggle
switches between raw counts and candidates per 1000 predicted proteins, which
is the comparison that actually holds across proteomes of very different size.

Usage:
  heatmap.py [--matrix results/matrix.tsv] [--diagnosis results/diagnosis.tsv]
             [--out results/heatmap.html] [--all-architectures]
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from architecture import is_pore_forming  # noqa: E402

# Blue sequential ramp from the validated reference palette.
# Light surface: low = pale, high = dark.
RAMP_LIGHT = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1",
              "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be",
              "#1757ac", "#0f4a96", "#0e3d7e"]
# Dark surface: the direction reverses. "High" must move AWAY from the surface,
# so low = near-surface navy and high = bright blue. Keeping the light ordering
# on a dark background buries the maximum cell and makes the 1s glare.
RAMP_DARK = list(reversed(RAMP_LIGHT))

# Reading order: multi-repeat architectures first (the ones that could carry a
# regenerative signal), then single-domain, then everything else.
ARCH_ORDER = [
    "Cav/Nav-fold (4x 6TM repeat) - Cch1 candidate",
    "Cav/Nav-fold (3 of 4 repeats detected) - probable Cch1",
    "two 6TM repeats - ambiguous (check gene model and alignment)",
    "tandem pore (K2P/TOK-like)",
    "single 6TM (Kv/TRP/CNG-like, tetramerising)",
    "single pore-only domain (Kir-like)",
    "pore + RCK (Kir/Trk-associated)",
    "TRP-like (6TM + ankyrin)",
    "CNG/HCN-like (6TM + cyclic-nucleotide binding)",
    "CLC chloride channel/antiporter",
    "mechanosensitive (MscS/MscL family)",
    "OSCA/TMEM63 hyperosmolality-gated",
    "Piezo mechanosensitive",
    "P2X ATP-gated",
    "mitochondrial calcium uniporter",
    "mitochondrial porin (VDAC/Tom40)",
    "Trk/Ktr/HKT transporter",
    "P-type ATPase (proton/cation pump)",
    "aquaporin/MIP",
    "Mid1 stretch-activated regulatory subunit",
    "accessory/unclassified",
]

# Short column headers so the grid stays readable.
SHORT = {
    "Cav/Nav-fold (4x 6TM repeat) - Cch1 candidate": "Cch1 4x",
    "Cav/Nav-fold (3 of 4 repeats detected) - probable Cch1": "Cch1 3x",
    "two 6TM repeats - ambiguous (check gene model and alignment)": "6TM 2x?",
    "tandem pore (K2P/TOK-like)": "TOK/K2P",
    "single 6TM (Kv/TRP/CNG-like, tetramerising)": "6TM 1x",
    "single pore-only domain (Kir-like)": "Kir-like",
    "pore + RCK (Kir/Trk-associated)": "pore+RCK",
    "TRP-like (6TM + ankyrin)": "TRP",
    "CNG/HCN-like (6TM + cyclic-nucleotide binding)": "CNG/HCN",
    "CLC chloride channel/antiporter": "CLC",
    "mechanosensitive (MscS/MscL family)": "MscS/L",
    "OSCA/TMEM63 hyperosmolality-gated": "OSCA",
    "Piezo mechanosensitive": "Piezo",
    "P2X ATP-gated": "P2X",
    "mitochondrial calcium uniporter": "MCU",
    "mitochondrial porin (VDAC/Tom40)": "VDAC",
    "Trk/Ktr/HKT transporter": "Trk",
    "P-type ATPase (proton/cation pump)": "P-ATPase",
    "aquaporin/MIP": "AQP",
    "Mid1 stretch-activated regulatory subunit": "Mid1",
    "accessory/unclassified": "other",
}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrix", default="results/matrix.tsv")
    ap.add_argument("--diagnosis", default="results/diagnosis.tsv")
    ap.add_argument("--out", default="results/heatmap.html")
    ap.add_argument("--all-architectures", action="store_true",
                    help="include non-pore columns (pumps, aquaporins, accessory)")
    args = ap.parse_args()

    rows = read_tsv(args.matrix)
    if not rows:
        sys.exit(f"{args.matrix} has no data rows")

    meta_cols = {"species", "clade", "lifestyle", "septation",
                 "ephys_status", "n_pore_proteins"}
    arch_cols = [c for c in rows[0] if c not in meta_cols]
    if not args.all_architectures:
        arch_cols = [c for c in arch_cols if is_pore_forming(c)]
    # Drop all-zero columns, then order for reading.
    arch_cols = [c for c in arch_cols if any(int(r.get(c, 0) or 0) for r in rows)]
    arch_cols.sort(key=lambda c: ARCH_ORDER.index(c) if c in ARCH_ORDER else 999)

    sizes = {}
    if os.path.exists(args.diagnosis):
        for d in read_tsv(args.diagnosis):
            sizes[d["species"]] = int(d["n_proteins"])

    data = []
    for r in rows:
        species = r["species"]
        n_prot = sizes.get(species, 0)
        counts = {c: int(r.get(c, 0) or 0) for c in arch_cols}
        total = int(r.get("n_pore_proteins", 0) or 0)
        data.append({
            "species": species,
            "clade": r.get("clade", "?"),
            "septation": r.get("septation", "?"),
            "ephys": r.get("ephys_status", "?"),
            "n_proteins": n_prot,
            "total": total,
            "per1k": round(1000.0 * total / n_prot, 2) if n_prot else None,
            "counts": counts,
        })

    data.sort(key=lambda d: -(d["per1k"] if d["per1k"] is not None else -1))
    missing_sizes = [d["species"] for d in data if d["per1k"] is None]

    payload = {
        "rows": data,
        "archCols": arch_cols,
        "short": {c: SHORT.get(c, c) for c in arch_cols},
        "rampLight": RAMP_LIGHT,
        "rampDark": RAMP_DARK,
    }

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write(TEMPLATE.replace("__PAYLOAD__", json.dumps(payload))
                         .replace("__NOTE__", html.escape(
                             "Proteome size unavailable for: " + ", ".join(missing_sizes)
                             + " - run `make diagnose` first for the per-1k view."
                             if missing_sizes else "")))
    print(f"wrote {args.out}")
    print(f"  {len(data)} species x {len(arch_cols)} architectures")
    if missing_sizes:
        print(f"  NOTE: no proteome size for {', '.join(missing_sizes)}; "
              "run `make diagnose` to enable the per-1k view for them")


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Fungal channelome - architecture by species</title>
<style>
  .viz-root{
    color-scheme:light;
    --surface-1:#ffffff; --page:#f9f9f9;
    --text-primary:#191919; --text-secondary:#666666;
    --grid:#e7e7e7; --axis:#c2c2c2; --border:rgba(11,11,11,0.10);
    --zero:#f4f4f4;
  }
  @media (prefers-color-scheme: dark){
    :root:where(:not([data-theme="light"])) .viz-root{
      color-scheme:dark;
      --surface-1:#191919; --page:#0b0b0b;
      --text-primary:#efefef; --text-secondary:#9c9c9c;
      --grid:#303030; --axis:#474747; --border:rgba(255,255,255,0.10);
      --zero:#232323;
    }
  }
  :root[data-theme="dark"] .viz-root{
    color-scheme:dark;
    --surface-1:#191919; --page:#0b0b0b;
    --text-primary:#efefef; --text-secondary:#9c9c9c;
    --grid:#303030; --axis:#474747; --border:rgba(255,255,255,0.10);
    --zero:#232323;
  }
  *{box-sizing:border-box}
  body{margin:0;background:var(--page);font-family:system-ui,-apple-system,"Segoe UI",sans-serif}
  .viz-root{background:var(--page);color:var(--text-primary);padding:28px 22px 40px;min-height:100vh}
  h1{font-size:19px;font-weight:600;margin:0 0 4px}
  .sub{font-size:13px;color:var(--text-secondary);margin:0 0 18px;max-width:70ch;line-height:1.5}
  .controls{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin-bottom:16px}
  button{font:inherit;font-size:12.5px;padding:5px 11px;border-radius:7px;cursor:pointer;
    border:1px solid var(--border);background:var(--surface-1);color:var(--text-primary)}
  button[aria-pressed="true"]{background:#257de0;border-color:#257de0;color:#fff}
  .panel{background:var(--surface-1);border:1px solid var(--border);border-radius:10px;
    padding:18px 16px 14px;overflow-x:auto}
  table{border-collapse:separate;border-spacing:2px;font-size:12px;
    font-variant-numeric:tabular-nums}
  th{font-weight:500;color:var(--text-secondary);text-align:left;padding:0 4px;font-size:11.5px}
  th.col{writing-mode:vertical-rl;transform:rotate(180deg);height:78px;
    vertical-align:bottom;padding:4px 0;white-space:nowrap}
  td.sp{white-space:nowrap;padding-right:10px;font-style:italic;color:var(--text-primary)}
  td.meta{white-space:nowrap;color:var(--text-secondary);font-size:11px;
    padding-right:10px;font-style:normal}
  td.num{text-align:right;color:var(--text-secondary);padding-right:4px;font-size:11px}
  .cell{width:34px;height:26px;border-radius:4px;text-align:center;line-height:26px;
    font-size:11px;cursor:default;position:relative}
  .cell.z{background:var(--zero);color:var(--text-secondary);opacity:.55}
  .bar{height:7px;border-radius:3px;background:#257de0;display:inline-block;vertical-align:middle}
  .legend{display:flex;align-items:center;gap:7px;margin-top:14px;font-size:11.5px;
    color:var(--text-secondary);flex-wrap:wrap}
  .sw{width:19px;height:11px;border-radius:2px;border:1px solid var(--border)}
  #tip{position:fixed;pointer-events:none;opacity:0;transition:opacity .09s;
    background:var(--surface-1);color:var(--text-primary);border:1px solid var(--border);
    border-radius:8px;padding:8px 11px;font-size:12px;line-height:1.5;max-width:270px;
    box-shadow:0 4px 14px rgba(0,0,0,.14);z-index:99}
  #tip b{font-weight:600}
  .note{font-size:11.5px;color:var(--text-secondary);margin-top:12px;line-height:1.5;max-width:76ch}
  #tableview{display:none;margin-top:16px}
  #tableview table{border-spacing:0}
  #tableview th,#tableview td{border-bottom:1px solid var(--grid);padding:5px 9px;font-style:normal}
  #tableview td.sp{font-style:italic}
</style></head>
<body><div class="viz-root">
  <h1>Candidate channel architectures across the fungal tree</h1>
  <p class="sub">Rows ordered by candidate pore proteins per 1000 predicted proteins.
  Colour is logarithmic &mdash; counts span two orders of magnitude, and a linear ramp
  would leave almost every cell blank. A domain hit is a <em>candidate</em>, not a
  characterised channel.</p>

  <div class="controls">
    <button id="bCount" aria-pressed="true">Raw counts</button>
    <button id="bRate" aria-pressed="false">Per 1000 proteins</button>
    <span style="flex:1"></span>
    <button id="bTable" aria-pressed="false">Table view</button>
    <button id="bTheme">Toggle dark</button>
  </div>

  <div class="panel">
    <table id="grid"></table>
    <div class="legend" id="legend"></div>
  </div>

  <div id="tableview" class="panel"></div>
  <p class="note" id="note"></p>
  <div id="tip" role="tooltip"></div>

<script>
const D = __PAYLOAD__;
const noteTxt = "__NOTE__";
let mode = "count", showTable = false;

const tip = document.getElementById('tip');
function val(r, c){
  const n = r.counts[c] || 0;
  if (mode === "count") return n;
  if (!r.n_proteins) return null;
  return 1000 * n / r.n_proteins;
}
function maxVal(){
  let m = 0;
  for (const r of D.rows) for (const c of D.archCols){
    const v = val(r, c); if (v !== null && v > m) m = v;
  }
  return m || 1;
}
function ramp(){
  const dark = getComputedStyle(document.documentElement).colorScheme === 'dark'
    || document.documentElement.dataset.theme === 'dark'
    || (!document.documentElement.dataset.theme
        && matchMedia('(prefers-color-scheme: dark)').matches);
  return dark ? D.rampDark : D.rampLight;
}
function colorFor(v, m){
  if (v === null || v === 0) return null;
  const t = Math.log1p(v) / Math.log1p(m);          // log scale
  const R = ramp();
  return R[Math.min(R.length - 1, Math.max(0, Math.round(t * (R.length - 1))))];
}
// Pick label ink by measured contrast rather than by ramp position, so it stays
// correct in both modes and survives any palette swap.
function ink(hex){
  const ch = hex.slice(1).match(/../g).map(h => parseInt(h, 16) / 255)
    .map(v => v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4));
  const L = 0.2126 * ch[0] + 0.7152 * ch[1] + 0.0722 * ch[2];
  return (1.05 / (L + 0.05)) >= ((L + 0.05) / 0.05) ? "#ffffff" : "#0b0b0b";
}
function fmt(v){
  if (v === null) return "-";
  if (mode === "count") return String(v);
  return v < 0.1 ? v.toFixed(2) : v.toFixed(1);
}

function render(){
  const m = maxVal(), maxRate = Math.max(...D.rows.map(r => r.per1k || 0));
  let h = "<thead><tr><th></th><th></th><th></th><th></th>";
  for (const c of D.archCols) h += `<th class="col">${D.short[c]}</th>`;
  h += "</tr></thead><tbody>";
  D.rows.forEach((r, i) => {
    const w = r.per1k ? Math.round(44 * r.per1k / maxRate) : 0;
    h += `<tr><td class="sp">${r.species}</td>`
       + `<td class="meta">${r.ephys}</td>`
       + `<td class="num">${r.per1k === null ? '-' : r.per1k.toFixed(2)}</td>`
       + `<td style="padding-right:12px"><span class="bar" style="width:${w}px"></span></td>`;
    for (const c of D.archCols){
      const v = val(r, c), bg = colorFor(v, m);
      h += `<td><div class="cell${bg ? '' : ' z'}" `
         + `style="${bg ? `background:${bg};color:${ink(bg)}` : ''}" `
         + `data-r="${i}" data-c="${encodeURIComponent(c)}">${fmt(v)}</div></td>`;
    }
    h += "</tr>";
  });
  document.getElementById('grid').innerHTML = h + "</tbody>";

  const R = ramp();
  document.getElementById('legend').innerHTML =
    `<span>low</span>` + [0,3,6,9,12].map(i =>
      `<span class="sw" style="background:${R[i]}"></span>`).join('') +
    `<span>high (log, max ${mode === 'count' ? m : m.toFixed(1)})</span>` +
    `<span style="margin-left:14px"><span class="sw" style="background:var(--zero)"></span> zero</span>` +
    `<span style="margin-left:14px"><span class="bar" style="width:22px"></span> pore candidates per 1k</span>`;

  let t = "<table><thead><tr><th>species</th><th>clade</th><th>septation</th>"
        + "<th>measured</th><th>proteins</th><th>pore</th><th>per 1k</th>"
        + D.archCols.map(c => `<th>${D.short[c]}</th>`).join('')
        + "</tr></thead><tbody>";
  for (const r of D.rows){
    t += `<tr><td class="sp">${r.species}</td><td>${r.clade}</td><td>${r.septation}</td>`
       + `<td>${r.ephys}</td><td>${r.n_proteins || '-'}</td><td>${r.total}</td>`
       + `<td>${r.per1k === null ? '-' : r.per1k.toFixed(2)}</td>`
       + D.archCols.map(c => `<td>${r.counts[c] || 0}</td>`).join('') + "</tr>";
  }
  document.getElementById('tableview').innerHTML = t + "</tbody></table>";
  document.getElementById('note').textContent = noteTxt;
}

document.addEventListener('mouseover', e => {
  const el = e.target.closest('.cell'); if (!el) return;
  const r = D.rows[+el.dataset.r], c = decodeURIComponent(el.dataset.c);
  const n = r.counts[c] || 0;
  const rate = r.n_proteins ? (1000 * n / r.n_proteins).toFixed(2) : '-';
  tip.innerHTML = `<b>${r.species}</b><br>${c}<br>`
    + `${n} protein${n === 1 ? '' : 's'} &middot; ${rate} per 1k<br>`
    + `<span style="color:var(--text-secondary)">${r.clade} &middot; ${r.septation}`
    + ` &middot; measured: ${r.ephys}</span>`;
  tip.style.opacity = 1;
});
document.addEventListener('mousemove', e => {
  if (tip.style.opacity !== '1') return;
  const pad = 14, w = tip.offsetWidth, hh = tip.offsetHeight;
  tip.style.left = Math.min(e.clientX + pad, innerWidth - w - 8) + 'px';
  tip.style.top = Math.min(e.clientY + pad, innerHeight - hh - 8) + 'px';
});
document.addEventListener('mouseout', e => {
  if (e.target.closest('.cell')) tip.style.opacity = 0;
});

function setMode(m){
  mode = m;
  document.getElementById('bCount').setAttribute('aria-pressed', m === 'count');
  document.getElementById('bRate').setAttribute('aria-pressed', m === 'rate');
  render();
}
document.getElementById('bCount').onclick = () => setMode('count');
document.getElementById('bRate').onclick = () => setMode('rate');
document.getElementById('bTable').onclick = e => {
  showTable = !showTable;
  document.getElementById('tableview').style.display = showTable ? 'block' : 'none';
  e.currentTarget.setAttribute('aria-pressed', showTable);
};
document.getElementById('bTheme').onclick = () => {
  const cur = document.documentElement.dataset.theme
    || (matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light');
  document.documentElement.dataset.theme = cur === 'dark' ? 'light' : 'dark';
  render();
};
render();
</script>
</div></body></html>
"""


if __name__ == "__main__":
    main()
