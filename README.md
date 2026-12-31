# fungal-channelome

Ion channel gene complements across fungal genomes, keyed to species with
published electrophysiology.

Accompanies the preprint *A lineage-specific ion channel family expansion in
arbuscular mycorrhizal fungi*.

## What it does

Scans annotated fungal proteomes against the Pfam ion channel clan (CL0030) at
gathering thresholds, classifies domain architecture, normalises channel counts
against 20 unrelated ancient domain families, builds a subfamily phylogeny, calls
potassium selectivity filters, and characterises the protein regions that Pfam
does not model.

## Requirements

- Python 3.9+ with `pyhmmer` and `numpy`
- `mmseqs2`, `veryfasttree`, `busco`, and the NCBI `datasets` CLI
- About 1 GB of disk for the Pfam release

```bash
pip install pyhmmer numpy
conda install -c bioconda mmseqs2 veryfasttree busco ncbi-datasets-cli
```

## Running it

```bash
make test          # self-tests; no network, no sequence data needed
make pfam          # download Pfam-A (~630 MB)
make proteomes     # fetch annotated proteomes listed in the manifest
make rescan        # profiles + scan + summarize + diagnose + heatmap
make control       # background families and the expansion index
make busco         # completeness and duplication per proteome
make phylogeny     # subfamily clustering and ML tree
make motifs        # potassium selectivity filter calls
make annotate      # full-Pfam annotation of the largest subfamilies
make dark          # regions Pfam does not model, and whether they match
make context       # where those regions sit, and whether they are family-specific
make architecture  # how the proteins of the radiated family are built
make cterm         # how conserved the C-terminal domain is
make coil          # whether its end looks like a coiled coil
make stats         # recorded vs not recorded, as reported in the paper
make power         # how often that test would find a real difference (Table 2)
make paper         # re-run every step the paper reports and keep the output
```

Each target is described by the comment above it in the `Makefile`.

## Layout

| Path | Contents |
| --- | --- |
| `config/species_manifest.tsv` | species, accession, clade, lifestyle, electrophysiology status and reference |
| `config/channel_families.tsv` | channel families by name, resolved against Pfam at build time |
| `config/control_families.tsv` | 20 unrelated ancient families used as the background |
| `bin/` | one module per analysis stage, each with its own `--self-test` |
| `tests/` | unit tests and a synthetic mini-Pfam integration test |
| `results/` | deposited output tables |

## Reproducibility

Channel families are specified by name and resolved against the installed Pfam
release at build time, so a renamed family fails loudly rather than silently
dropping out. Every analysis module carries a `--self-test` that runs without
network access or sequence data, and `make test` runs all of them plus an
end-to-end integration test against a synthetic mini-Pfam.

## Licence

MIT. See LICENSE.
