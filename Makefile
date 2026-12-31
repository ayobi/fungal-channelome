# Pinned to a numbered release, not current_release: the scan is only
# reproducible against the database it was actually run on.
PFAM_URL := https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0
WORK     := work
RESULTS  := results
CPUS     ?= 4

# Several steps pipe their output into tee. Without pipefail make would call
# a crashed step a success.
SHELL       := /bin/bash
.SHELLFLAGS := -o pipefail -c

.PHONY: all test pfam proteomes profiles scan summarize diagnose heatmap redundancy control phylogeny clades busco reference motifs annotate dark context figures stats power architecture cterm coil paper versions rescan clean

all: summarize

## run both self-tests (no network, no data) - do this first
test:
	python3 tests/test_logic.py
	@echo
	python3 tests/test_integration.py
	@echo
	python3 bin/annotate_family.py --self-test
	@echo
	python3 bin/dark_regions.py --self-test
	@echo
	python3 bin/cluster_context.py --self-test
	@echo
	python3 bin/power_table.py --self-test
	@echo
	python3 bin/cterm_domain.py --self-test
	@echo
	python3 bin/coiled_coil.py --self-test
	@echo
	python3 bin/family_architecture.py --self-test
	@echo
	python3 bin/motifs.py --self-test
	@echo
	python3 bin/figures.py --selftest

## download Pfam-A.hmm and the clan table (~400 MB compressed)
pfam: $(WORK)/pfam/Pfam-A.hmm.gz $(WORK)/pfam/Pfam-A.clans.tsv.gz

$(WORK)/pfam/Pfam-A.hmm.gz:
	mkdir -p $(WORK)/pfam
	curl -L --fail -o $@ $(PFAM_URL)/Pfam-A.hmm.gz

$(WORK)/pfam/Pfam-A.clans.tsv.gz:
	mkdir -p $(WORK)/pfam
	curl -L --fail -o $@ $(PFAM_URL)/Pfam-A.clans.tsv.gz

## fetch proteomes (NCBI automatic, JGI listed for manual download)
proteomes:
	bash bin/fetch_proteomes.sh $(WORK)/proteomes

## build the subset profile library, resolving family names against real Pfam
profiles: pfam
	python3 bin/build_profiles.py \
	  --pfam-hmm $(WORK)/pfam/Pfam-A.hmm.gz \
	  --clans $(WORK)/pfam/Pfam-A.clans.tsv.gz \
	  --families config/channel_families.tsv \
	  --out-dir $(WORK)/profiles

## scan every proteome
scan: $(WORK)/hits.tsv

$(WORK)/hits.tsv:
	python3 bin/scan.py \
	  --hmm $(WORK)/profiles/channelome.hmm \
	  --proteomes $(WORK)/proteomes \
	  --out $(WORK)/hits.tsv \
	  --cpus $(CPUS)

## collapse to architectures and the species matrix
summarize: $(WORK)/hits.tsv
	python3 bin/summarize.py \
	  --hits $(WORK)/hits.tsv \
	  --manifest config/species_manifest.tsv \
	  --out-dir $(RESULTS)

## audit the counts for proteome inflation and fragmented gene models
diagnose: $(RESULTS)/proteins.tsv
	python3 bin/diagnose.py \
	  --proteins $(RESULTS)/proteins.tsv \
	  --proteomes $(WORK)/proteomes \
	  --out $(RESULTS)/diagnosis.tsv

## one radiated subfamily, or a broad complement? (needs mmseqs2; tree is pip-only)
phylogeny: $(WORK)/hits.tsv
	python3 bin/phylogeny.py \
	  --hits $(WORK)/hits.tsv \
	  --proteomes $(WORK)/proteomes \
	  --hmm $(WORK)/profiles/channelome.hmm \
	  --proteins $(RESULTS)/proteins.tsv \
	  --out-dir $(RESULTS) \
	  --cpus $(CPUS)

## name the subfamilies from their own selectivity filters - no reference needed
motifs: $(RESULTS)/domains.afa
	python3 bin/motifs.py \
	  --alignment $(RESULTS)/domains.afa \
	  --annotation $(RESULTS)/tree_annotation.tsv \
	  --top 16 \
	  --out $(RESULTS)/filters.tsv \
	  --members $(RESULTS)/filter_members.tsv

## where the dark clusters sit, and whether they are confined to the family
## (AGAINST=Gigaspora_rosea searches that proteome instead)
context: $(RESULTS)/dark_clusters.tsv
	python3 bin/cluster_context.py \
	  --clusters $(RESULTS)/dark_clusters.tsv \
	  --regions $(RESULTS)/dark_regions.tsv \
	  --annotation $(RESULTS)/tree_annotation.tsv \
	  --proteome-dir $(WORK)/proteomes \
	  --fasta-dir $(RESULTS) \
	  --cluster 1 2 3 4 5 \
	  $(if $(AGAINST),--against $(AGAINST)) \
	  --threads $(CPUS)

## what Pfam CANNOT see: the dark regions, and whether they match each other
dark: $(RESULTS)/tree_annotation.tsv
	python3 bin/dark_regions.py \
	  --annotation $(RESULTS)/tree_annotation.tsv \
	  --hits $(WORK)/hits.tsv \
	  --proteome-dir $(WORK)/proteomes \
	  --out-dir $(RESULTS) \
	  --top 4 \
	  --top-clusters 5 \
	  --control Allomyces_macrogynus__KNE61755.1__0 \
	  --threads $(CPUS)

## what ELSE is in the expanded proteins: full-Pfam accessory-domain annotation
annotate: $(RESULTS)/tree_annotation.tsv
	python3 bin/annotate_family.py \
	  --annotation $(RESULTS)/tree_annotation.tsv \
	  --proteome-dir $(WORK)/proteomes \
	  --pfam $(WORK)/pfam/Pfam-A.hmm.gz \
	  --out-dir $(RESULTS) \
	  --top 5 \
	  --control Allomyces_macrogynus__KNE61755.1__0 \
	  --cpus $(CPUS)

## BUSCO completeness per proteome - the denominator for every absence claim
busco:
	python3 bin/busco_table.py \
	  --proteomes $(WORK)/proteomes \
	  --busco-dir $(WORK)/busco \
	  --diagnosis $(RESULTS)/diagnosis.tsv \
	  --expansion $(RESULTS)/expansion.tsv \
	  --out $(RESULTS)/busco.tsv \
	  --cpus $(CPUS)

## place characterised channels in the subfamily structure: REFS=refs.faa or ACC=X,Y
reference: $(RESULTS)/domains.faa
	python3 bin/place_reference.py \
	  $(if $(REFS),--fasta $(REFS)) $(if $(ACC),--accessions $(ACC)) \
	  --domains $(RESULTS)/domains.faa \
	  --annotation $(RESULTS)/tree_annotation.tsv \
	  --hmm $(WORK)/profiles/channelome.hmm \
	  --out $(RESULTS)/reference_placement.tsv \
	  --cpus $(CPUS)

## read the tree: is each subfamily a real clade, and what sits nearest to it?
clades: $(RESULTS)/domains.nwk
	python3 bin/read_tree.py \
	  --tree $(RESULTS)/domains.nwk \
	  --annotation $(RESULTS)/tree_annotation.tsv \
	  --out $(RESULTS)/clades.tsv

## THE CONTROL: scan matched unrelated families and correct for genome-wide expansion
control: $(WORK)/control_hits.tsv
	python3 bin/background.py \
	  --channel-hits $(WORK)/hits.tsv \
	  --control-hits $(WORK)/control_hits.tsv \
	  --proteins $(RESULTS)/proteins.tsv \
	  --sizes $(WORK)/hits.tsv.proteome_sizes.tsv \
	  --out $(RESULTS)/expansion.tsv

$(WORK)/control_profiles/channelome.hmm: pfam config/control_families.tsv
	python3 bin/build_profiles.py \
	  --pfam-hmm $(WORK)/pfam/Pfam-A.hmm.gz \
	  --clans $(WORK)/pfam/Pfam-A.clans.tsv.gz \
	  --families config/control_families.tsv \
	  --out-dir $(WORK)/control_profiles

$(WORK)/control_hits.tsv: $(WORK)/control_profiles/channelome.hmm
	python3 bin/scan.py \
	  --hmm $(WORK)/control_profiles/channelome.hmm \
	  --proteomes $(WORK)/proteomes \
	  --out $(WORK)/control_hits.tsv \
	  --cpus $(CPUS)

## cluster pore candidates per species to test for assembly redundancy (needs mmseqs2)
redundancy: $(RESULTS)/proteins.tsv
	python3 bin/redundancy.py \
	  --proteins $(RESULTS)/proteins.tsv \
	  --proteomes $(WORK)/proteomes \
	  --out $(RESULTS)/redundancy.tsv

## render results/heatmap.html - species x architecture, open it in a browser
heatmap: $(RESULTS)/matrix.tsv
	python3 bin/heatmap.py \
	  --matrix $(RESULTS)/matrix.tsv \
	  --diagnosis $(RESULTS)/diagnosis.tsv \
	  --out $(RESULTS)/heatmap.html

## collect tool and database versions into results/versions.txt
versions:
	@mkdir -p $(RESULTS)
	@WORK=$(WORK) RESULTS=$(RESULTS) bash bin/versions.sh

## recompute the recorded-vs-not comparison reported in the paper
stats: $(RESULTS)/expansion.tsv
	python3 bin/stats.py \
	  --expansion $(RESULTS)/expansion.tsv \
	  --manifest config/species_manifest.tsv \
	  --busco $(RESULTS)/busco.tsv \
	  --power | tee $(RESULTS)/stats.txt

## how often that test would find a real difference (Table 2, about two minutes)
power: $(RESULTS)/expansion.tsv
	python3 bin/power_table.py \
	  --expansion $(RESULTS)/expansion.tsv \
	  --manifest config/species_manifest.tsv | tee $(RESULTS)/power.txt

## how the proteins of the radiated family are built, in each species
architecture: $(RESULTS)/dark_clusters.tsv
	python3 bin/family_architecture.py \
	  --regions $(RESULTS)/dark_regions.tsv \
	  --clusters $(RESULTS)/dark_clusters.tsv \
	  --segments $(RESULTS)/dark_segments.faa \
	  --proteins $(RESULTS)/proteins.tsv \
	  --proteome-dir $(WORK)/proteomes \
	  --out $(RESULTS)/family_architecture.tsv \
	  | tee $(RESULTS)/family_architecture.txt

## how conserved the C-terminal domain is, and how many of the family have it
cterm: $(RESULTS)/dark_cluster_1.faa
	python3 bin/cterm_domain.py \
	  --fasta $(RESULTS)/dark_cluster_1.faa \
	  --regions $(RESULTS)/dark_regions.tsv \
	  --clusters $(RESULTS)/dark_clusters.tsv \
	  --segments $(RESULTS)/dark_segments.faa \
	  --hmm $(RESULTS)/cterm_domain.hmm | tee $(RESULTS)/cterm_domain.txt

## does the end of the C-terminal domain look like a coiled coil?
coil: $(RESULTS)/dark_cluster_1.faa
	python3 bin/coiled_coil.py \
	  --fasta $(RESULTS)/dark_cluster_1.faa | tee $(RESULTS)/coiled_coil.txt

## re-run every step the paper reports, from the finished scan and tree on,
## and keep what each step prints (about ten minutes)
paper: $(WORK)/hits.tsv $(RESULTS)/domains.nwk
	$(MAKE) -s --no-print-directory redundancy
	$(MAKE) -s --no-print-directory clades   | tee $(RESULTS)/clades.txt
	$(MAKE) -s --no-print-directory motifs   | tee $(RESULTS)/filters.txt
	$(MAKE) -s --no-print-directory annotate | tee $(RESULTS)/annotate.txt
	$(MAKE) -s --no-print-directory dark     | tee $(RESULTS)/dark.txt
	$(MAKE) -s --no-print-directory context  | tee $(RESULTS)/context.txt
	$(MAKE) -s --no-print-directory context AGAINST=Gigaspora_rosea \
	  | tee $(RESULTS)/context_rosea.txt
	$(MAKE) -s --no-print-directory architecture cterm coil stats power
	$(MAKE) -s --no-print-directory figures versions
	cp $(WORK)/hits.tsv $(RESULTS)/hits.tsv
	@echo
	@echo "Done. Everything the paper reports is in $(RESULTS)/."

## draw the publication figures as vector SVG into results/figures
figures: $(RESULTS)/expansion.tsv $(RESULTS)/subfamilies.tsv
	python3 bin/figures.py \
	  --expansion $(RESULTS)/expansion.tsv \
	  --subfamilies $(RESULTS)/subfamilies.tsv \
	  --busco $(RESULTS)/busco.tsv \
	  --manifest config/species_manifest.tsv \
	  --architecture $(RESULTS)/family_architecture.tsv \
	  --out-dir $(RESULTS)/figures

## force a fresh scan after changing config/channel_families.tsv
rescan:
	rm -f $(WORK)/hits.tsv
	$(MAKE) profiles scan summarize diagnose heatmap CPUS=$(CPUS)

clean:
	rm -rf $(WORK)/hits.tsv $(WORK)/hits.tsv.proteome_sizes.tsv $(RESULTS)
