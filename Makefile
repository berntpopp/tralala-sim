# tralala — the stable command interface. Thin wrapper over scripts/check.sh; CI calls the same steps.
.DEFAULT_GOAL := help
SHELL := /bin/bash

MUSL_TARGET := x86_64-unknown-linux-musl
IMAGE ?= ghcr.io/berntpopp/tralala-sim
VERSION := $(shell sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -n1)
BIN := target/release/tralala-sim

.PHONY: help check check-full test test-external lint fmt deny cov schemas musl smoke packs packs-check smoke-packs bench image image-scan \
	release-verify release-patch release-minor release-major

help: ## List targets
	@grep -E '^[a-zA-Z_-]+:.*## ' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  %-16s %s\n", $$1, $$2}'

check: ## Fast gate: fmt lint loc test
	scripts/check.sh

check-full: ## Full gate: fast + doctest docs shear typos deny schemas
	scripts/check.sh full

test: ## Run tests (nextest)
	scripts/check.sh test

test-external: ## Run real PBSIM3 (CLR, HiFi+ccs, ONT), ReSeq2, bwa, minimap2 tests (needs conda/external-tools.yml env, see docs/adapters.md)
	scripts/check.sh external

lint: ## Clippy, warnings are errors
	scripts/check.sh lint

fmt: ## Format all code
	cargo fmt --all

deny: ## cargo-deny: advisories, licences, bans, sources
	scripts/check.sh deny

cov: ## Line coverage with a floor (cargo-llvm-cov)
	scripts/check.sh cov

schemas: ## Validate packs and fixtures against the locus-pack schema (python3 + jsonschema)
	scripts/check.sh schemas

musl: ## Static x86_64 musl release binary
	rustup target add $(MUSL_TARGET)
	cargo build --release --locked --target $(MUSL_TARGET)
	@echo "built target/$(MUSL_TARGET)/release/tralala-sim"

smoke: ## End-to-end run on the toy fixture, no external tools
	cargo build --release --locked
	$(BIN) validate fixtures/toy/toy.pack.json packs-stress/*/pack.json
	$(BIN) simulate --force fixtures/toy/toy.run.toml

# Generated packs (tools/build_pack.py).
PURE_STR := DMD_DMD EDM1-PSACH_COMP FECD3_TCF4 FRA12A_DIP2B FRA2A_AFF3 FRA7A_ZNF713 FTDALS1_C9orf72 GDPAG_GLS \
	HDL2_JPH3 HMNR7_VWA1 JBS_CBL NME_NAXE OPDM5_ABCD3 OPDM_FAM193B OPML1_NUTM2B-AS1 SBMA_AR \
	SCA12_PPP2R2B SCA6_CACNA1A SCA7_ATXN7
# Batch 2 (interrupted_str), plus FRAXE_AFF2, SCA10_ATXN10 and SCA2_ATXN2 after curation (#51, #52, #55).
# NIID_NOTCH2NLC builds for hg38,t2t only (primary hg19 coordinate maps to paralog NOTCH2NLA, #6).
# Not built: CPEO_POLG (held back, #53) and FAME6_TNRC6A (no pathogenic block size, #30): build_pack.EXCLUDED.
INTERRUPTED_STR := CHNG3_MIR7-2 DM1_DMPK DRPLA_ATN1 FRAXE_AFF2 FRAXG_BCLAF3 FRDA_FXN FXS_FMR1 OPDM1_LRP12 \
	OPDM2_GIPC1 OPDM4_RILPL1 SCA10_ATXN10 SCA1_ATXN1 SCA2_ATXN2 SCA36_NOP56 SCA3_ATXN3 SCA4_ZFHX3 \
	SCA51_THAP11 SCA_EP400
HG38_T2T := NIID_NOTCH2NLC
# Batch 3 (polyalanine, GCN codon alphabet); ALS_NIPA1 has a reverse hg19 build (inverted segment).
POLYALA := ALS_NIPA1 BPES_FOXL2 CCHS_PHOX2B EIEE1_ARX HFG_HOXA13-I HFG_HOXA13-II HFG_HOXA13-III HPE5_ZIC2 \
	HSAN-VIII_PRDM12 OPMD_PABPN1 PRTS_ARX SPD1_HOXD13 TOF_TBX1 VACTERLX_ZIC3 XLID_SOX3
# Batch 4 (motif_replacement: reference allele + allele classes, tools/pack_classes.py).
# aFTLD-U_GOLGA8A is a risk locus (association risk, inheritance unknown, curated monoallelic zygosity). FAME6_TNRC6A,
# SCA31_BEAN1 and GOLGA8A classes carry sampling-only sizes where the literature is silent (provenance marks them uncertain, #13).
MOTIF_REPLACEMENT := aFTLD-U_GOLGA8A CANVAS_RFC1 FAME1_SAMD12 FAME2_STARD7 FAME3_MARCHF6 FAME4_YEATS2 FAME6_TNRC6A FAME7_RAPGEF2 \
	FAME8_RAI1 SCA27B_FGF14 SCA31_BEAN1 SCA37_DAB1
# Batch 5 (ordered segments from motifs.segments, tools/pack_segments.py; XYLT1 hg19/hg38 patched from T2T).
# Not built: EPM_CSNK1E (#14), XDP_TAF1 (#13), MRUPAV_PLIN4 (#16); MODY8_CEL (#15) is hand-made.
SEGMENTED := CCD_RUNX2 CJD_PRNP CPUM_TYMS DBQD2_XYLT1 DM2_CNBP EPM1_CSTB OPDM_TBC1D7 RCPS_EIF4A3 SCA17_TBP SCA8_ATXN8OS
# Hand-made packs the smoke can parse (ADTKD_MUC1 and HD_HTT are covered by their own tests); region packs
# live in packs-region/ (they overlap single-tract packs, which a caller's default pack set must not, tralala #33).
HANDMADE_SMOKE := REGION_ARX
GENERATED := $(PURE_STR) $(INTERRUPTED_STR) $(POLYALA) $(MOTIF_REPLACEMENT) $(SEGMENTED)
GENOMES = --genome hg19=$(HG19) --genome hg38=$(HG38) --genome t2t=$(T2T)
GENOMES_HG38_T2T = --genome hg38=$(HG38) --genome t2t=$(T2T)
need-genomes = $(if $(and $(HG19),$(HG38),$(T2T)),,$(error set HG19=, HG38= and T2T= to indexed FASTAs))

packs: ## Rebuild generated packs from the merged drafts (HG19= HG38= T2T= FASTAs with .fai)
	$(need-genomes)
	python3 -I tools/build_pack.py $(GENOMES) $(GENERATED)
	python3 -I tools/build_pack.py --builds hg38,t2t $(GENOMES_HG38_T2T) $(HG38_T2T)

packs-check: ## Rebuild generated packs in memory and compare byte for byte (HG19= HG38= T2T=)
	$(need-genomes)
	python3 -I tools/build_pack.py --check $(GENOMES) $(GENERATED)
	python3 -I tools/build_pack.py --check --builds hg38,t2t $(GENOMES_HG38_T2T) $(HG38_T2T)

# ponytail: pack smoke runs need local genomes; upgrade: cached genome download in CI
smoke-packs: ## Simulate every generated pack on hg19/hg38/T2T and compare with the reference (HG19= HG38= T2T=)
	$(need-genomes)
	cargo build --release --locked
	python3 -I tools/smoke_packs.py --tralala $(BIN) --work "$$(mktemp -d)" $(GENOMES) \
		$(foreach id,$(GENERATED),packs/$(id)/pack.json) $(foreach id,$(HANDMADE_SMOKE),packs-region/$(id)/pack.json)
	python3 -I tools/smoke_packs.py --tralala $(BIN) --work "$$(mktemp -d)" $(GENOMES_HG38_T2T) \
		$(foreach id,$(HG38_T2T),packs/$(id)/pack.json)
	python3 -I tools/smoke_packs.py --tralala $(BIN) --work "$$(mktemp -d)" --genome hg38=$(HG38) packs-stress/*/pack.json

# ponytail: ExpansionHunter only; upgrade: long-read callers (LongTR, straglr, strkit) on minimap2 BAMs
bench: ## ExpansionHunter on run/sweep dirs vs truth.vcf -> TSV (RUNS= dirs, REF= genome FASTA; SLURM: scripts/bench-slurm.sh)
	$(if $(and $(RUNS),$(REF)),,$(error set RUNS= run or sweep dirs with aligned BAMs and REF= the genome FASTA))
	python3 -I tools/bench.py call $(RUNS) --reference $(REF) --tsv bench.tsv
	python3 -I tools/bench.py summary bench.tsv

image: ## Build the container image
	docker build -t $(IMAGE):$(VERSION) .

image-scan: image ## Lint the Dockerfile and scan the image
	hadolint Dockerfile
	trivy image --exit-code 1 --severity HIGH,CRITICAL --ignore-unfixed $(IMAGE):$(VERSION)

# ── Releases: plain vX.Y.Z tags; pushing the tag triggers .github/workflows/release.yml ──
define bump
	@echo "Release: $(VERSION) -> $(1)"
	@sed -i '0,/^version = ".*"/s//version = "$(1)"/' Cargo.toml
	@sed -i -e 's/^version: .*/version: $(1)/' -e "s/^date-released: .*/date-released: \"$$(date +%F)\"/" CITATION.cff
	@sed -i 's/^{% set version = ".*" %}/{% set version = "$(1)" %}/' conda/recipe/meta.yaml
	@cargo update --workspace --quiet
	@git add Cargo.toml Cargo.lock CITATION.cff conda/recipe/meta.yaml
	@git commit -m "chore: bump version to $(1)"
	@git tag -a "v$(1)" -m "Release v$(1)"
	@echo "Tagged v$(1). Now run: git push && git push --tags"
endef

release-verify: ## Check that Cargo.toml, CITATION.cff and conda/recipe/meta.yaml versions agree
	@CFF=$$(sed -n 's/^version: //p' CITATION.cff); \
	CONDA=$$(sed -n 's/^{% set version = "\(.*\)" %}/\1/p' conda/recipe/meta.yaml); \
	if [ "$$CFF" = "$(VERSION)" ] && [ "$$CONDA" = "$(VERSION)" ]; then echo "versions in sync: $(VERSION)"; \
	else echo "version mismatch: Cargo.toml $(VERSION), CITATION.cff $$CFF, conda/recipe/meta.yaml $$CONDA" >&2; exit 1; fi

release-patch: release-verify ## Bump patch version, commit, tag
	$(call bump,$(shell echo $(VERSION) | awk -F. '{print $$1"."$$2"."$$3+1}'))

release-minor: release-verify ## Bump minor version, commit, tag
	$(call bump,$(shell echo $(VERSION) | awk -F. '{print $$1"."$$2+1".0"}'))

release-major: release-verify ## Bump major version, commit, tag
	$(call bump,$(shell echo $(VERSION) | awk -F. '{print $$1+1".0.0"}'))
