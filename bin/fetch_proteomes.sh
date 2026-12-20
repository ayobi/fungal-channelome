#!/usr/bin/env bash
# Fetch proteomes listed in config/species_manifest.tsv.
#
# NCBI-sourced genomes are pulled automatically with the `datasets` CLI.
# JGI-sourced ones need a (free) JGI account and are listed for manual download
# with their portal codes; JGI's terms and auth flow make scripted bulk download
# more trouble than it is worth for 12 files.
#
#   bin/fetch_proteomes.sh [outdir]
#
# Requires: ncbi datasets CLI
#   conda install -c conda-forge ncbi-datasets-cli
#   # or: curl -o datasets https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets

set -uo pipefail

OUT="${1:-work/proteomes}"
MANIFEST="${MANIFEST:-config/species_manifest.tsv}"
mkdir -p "$OUT" work/tmp

if ! command -v datasets >/dev/null 2>&1; then
  echo "ERROR: 'datasets' CLI not found. Install it, then re-run." >&2
  echo "  conda install -c conda-forge ncbi-datasets-cli" >&2
  exit 1
fi

jgi_list=()
ok=0
fail=0

while IFS=$'\t' read -r species strain clade lifestyle septation ephys ref source notes; do
  [[ -z "${species// }" || "${species:0:1}" == "#" ]] && continue

  slug="$(echo "$species" | tr ' ' '_')"
  dest="$OUT/${slug}.faa"

  if [[ "$source" == jgi:* ]]; then
    jgi_list+=("${species} | portal ${source#jgi:} | strain ${strain}")
    continue
  fi

  # insdc:<accession> - a specific GCA/GCF assembly rather than the species
  # reference. Several Glomeromycotina genomes are mirrored on JGI but were
  # submitted to INSDC by their authors, so they need no JGI account; pinning
  # the accession also stops `datasets` picking a different isolate later.
  acc=""
  if [[ "$source" == insdc:* ]]; then
    acc="${source#insdc:}"
  fi

  if [[ -s "$dest" ]]; then
    echo "[skip] $species already present"
    ok=$((ok+1))
    continue
  fi

  echo "[fetch] $species ..."
  zip="work/tmp/${slug}.zip"

  if [[ -n "$acc" ]]; then
    echo "[fetch]   by accession $acc"
    if ! datasets download genome accession "$acc" \
          --include protein --filename "$zip" --no-progressbar 2>work/tmp/${slug}.err; then
      echo "[FAIL] $species ($acc) - see work/tmp/${slug}.err" >&2
      echo "       if NCBI carries no protein set for this accession, the same" >&2
      echo "       annotation is on Ensembl Fungi as a pep FASTA." >&2
      fail=$((fail+1))
      continue
    fi
  else
  # --reference first: one assembly per species, avoids pulling 200 strains.
  if ! datasets download genome taxon "$species" \
        --reference --include protein --filename "$zip" --no-progressbar 2>work/tmp/${slug}.err; then
    echo "[fetch] no reference assembly for $species, retrying without --reference"
    if ! datasets download genome taxon "$species" \
          --include protein --assembly-level chromosome,scaffold,contig \
          --filename "$zip" --no-progressbar 2>>work/tmp/${slug}.err; then
      echo "[FAIL] $species - see work/tmp/${slug}.err" >&2
      fail=$((fail+1))
      continue
    fi
  fi
  fi

  tmpd="work/tmp/${slug}_x"
  rm -rf "$tmpd"; mkdir -p "$tmpd"
  unzip -qo "$zip" -d "$tmpd" || { echo "[FAIL] unzip $species" >&2; fail=$((fail+1)); continue; }

  # Take the first protein.faa; if several assemblies came back, keep the largest.
  biggest="$(find "$tmpd" -name 'protein.faa' -printf '%s\t%p\n' 2>/dev/null | sort -rn | head -1 | cut -f2)"
  if [[ -z "$biggest" ]]; then
    echo "[FAIL] $species - no protein.faa in download (annotation may be absent)" >&2
    fail=$((fail+1))
    continue
  fi
  cp "$biggest" "$dest"
  n=$(grep -c '^>' "$dest")
  echo "[ok]   $species -> $dest ($n proteins)"
  ok=$((ok+1))
  rm -rf "$tmpd" "$zip"
done < "$MANIFEST"

echo
echo "=== NCBI: $ok fetched/present, $fail failed ==="
if ((${#jgi_list[@]})); then
  echo
  echo "=== Download these from JGI MycoCosm manually (free account needed) ==="
  echo "    https://mycocosm.jgi.doe.gov/<portal>  ->  Download -> Filtered Models proteins"
  echo "    Save as $OUT/Genus_species.faa so scan.py picks up the right name."
  printf '    %s\n' "${jgi_list[@]}"
fi
echo
echo "Next: bin/build_profiles.py, then bin/scan.py, then bin/summarize.py (see Makefile)."
