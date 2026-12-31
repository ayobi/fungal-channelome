#!/usr/bin/env bash
# Collect the version of every tool and database this pipeline used, for the
# Availability section. Run as `make versions`; writes results/versions.txt.
#
# Every lookup is guarded, because a missing tool should produce a line saying
# so rather than an empty file. A blank where a version belongs is worse than
# "not found": it reads as though the question was never asked.
#
# The environment is reported first. Most "not found" results are not a
# missing install, they are the wrong conda environment being active, and
# that is invisible unless the script says which one it ran in.

set -uo pipefail
WORK="${WORK:-work}"
RESULTS="${RESULTS:-results}"
PFAM_URL="${PFAM_URL:-https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release}"

# The Pfam release behind the results in this repository. The Pfam file does not
# state its own release, and the site only names its current one, so the release
# is noted here with the date of our download. It was read from that site on
# 2026-12-23. A file downloaded on any other day is looked up instead.
PFAM_USED_DATE="2026-12-17"
PFAM_USED="39.0 (September 2026)"

missing=0

ask() {                       # ask <label> <command...>
  local label="$1"; shift
  local out
  if out=$("$@" 2>&1 | head -2 | tr '\n' ' '); then
    printf '  %-22s %s\n' "$label" "$(echo "$out" | sed 's/  */ /g; s/ $//')"
  else
    printf '  %-22s not found\n' "$label"
    missing=$((missing + 1))
  fi
}

{
  echo "Tool and database versions"
  echo "generated $(date -u '+%Y-%m-%d %H:%M UTC') on $(uname -sr)"
  echo
  printf '  %-22s %s\n' "conda env" "${CONDA_DEFAULT_ENV:-none}"
  printf '  %-22s %s\n' "python path" "$(command -v python3 || echo none)"
  echo

  ask "python"        python3 --version
  ask "pyhmmer"       python3 -c "import pyhmmer; print(pyhmmer.__version__)"
  ask "numpy"         python3 -c "import numpy; print(numpy.__version__)"

  # pyhmmer does not expose the bundled HMMER version as an attribute, but
  # every profile it writes carries it in the first line. Building a throwaway
  # profile in memory is more reliable than hunting work/ for a file: several
  # files there end in .hmm and are binary, and the real one is absent until
  # make profiles has run.
  hv=$(python3 - <<'EOF' 2>/dev/null
import pyhmmer, io
abc = pyhmmer.easel.Alphabet.amino()
sq = pyhmmer.easel.TextSequence(name=b"x", sequence="ACDEFGHIKLMNPQRSTVWY"*3).digitize(abc)
hmm, _, _ = pyhmmer.plan7.Builder(abc).build(sq, pyhmmer.plan7.Background(abc))
b = io.BytesIO(); hmm.write(b)
print(b.getvalue().split(b"\n")[0].decode())
EOF
)
  if [ -n "$hv" ]; then
    printf '  %-22s %s\n' "HMMER (via pyhmmer)" "$hv"
  else
    printf '  %-22s %s\n' "HMMER" "could not build a probe profile; is pyhmmer installed?"
    missing=$((missing + 1))
  fi

  ask "mmseqs2"       mmseqs version
  ask "veryfasttree"  python3 -c "import importlib.metadata as m; print(m.version('veryfasttree'))"
  ask "busco"         busco --version
  ask "ncbi datasets" datasets --version

  lin=$(find . -name 'short_summary*' 2>/dev/null | head -1)
  if [ -n "$lin" ]; then
    printf '  %-22s %s\n' "busco lineage" \
      "$(grep -o 'lineage dataset is: [^ ]*' "$lin" | head -1 | cut -d' ' -f4-)"
  fi

  echo
  # The Makefile pulls Pfam from current_release, which is not a version.
  # Pfam.version.gz states the release number outright; relnotes.txt is the
  # fallback for older mirrors that lack it.
  pf="$WORK/pfam/Pfam-A.hmm.gz"
  day=""
  [ -f "$pf" ] && day=$(date -u -r "$pf" '+%Y-%m-%d' 2>/dev/null || echo unknown)
  [ -n "$day" ] && printf '  %-22s %s\n' "Pfam downloaded" "$day"

  if [ "$day" = "$PFAM_USED_DATE" ]; then
    printf '  %-22s %s\n' "Pfam release" "$PFAM_USED"
  else
    rel=$(curl -sL --max-time 25 "$PFAM_URL/Pfam.version.gz" 2>/dev/null \
          | gunzip -c 2>/dev/null | grep -i 'release\|date' | head -2 | tr '\n' ' ')
    [ -z "$rel" ] && rel=$(curl -sL --max-time 25 "$PFAM_URL/relnotes.txt" \
          2>/dev/null | grep -im1 release | sed 's/^[[:space:]]*//')
    if [ -n "$rel" ]; then
      printf '  %-22s %s\n' "Pfam at that URL" "$(echo "$rel" | sed 's/  */ /g')"
      echo
      echo "  NOTE: read from $PFAM_URL just now. If 'Pfam downloaded' above is"
      echo "  older than this release, it is NOT the release you scanned with."
      echo "  Pin PFAM_URL to a numbered release before submission."
    else
      printf '  %-22s %s\n' "Pfam release" "could not reach $PFAM_URL"
    fi
  fi

  if [ "$missing" -gt 0 ]; then
    echo
    echo "  $missing tool(s) not found. If they are installed in another conda"
    echo "  environment, the 'conda env' line above says which one this ran in."
  fi
} | tee "$RESULTS/versions.txt"
