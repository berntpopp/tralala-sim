# tralala — the stable command interface. Thin wrapper over scripts/check.sh; CI calls the same steps.
.DEFAULT_GOAL := help
SHELL := /bin/bash

MUSL_TARGET := x86_64-unknown-linux-musl
IMAGE ?= ghcr.io/berntpopp/tralala-sim
VERSION := $(shell sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -n1)
BIN := target/release/tralala

.PHONY: help check check-full test test-external lint fmt deny cov schemas musl smoke image image-scan \
	release-verify release-patch release-minor release-major

help: ## List targets
	@grep -E '^[a-zA-Z_-]+:.*## ' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  %-16s %s\n", $$1, $$2}'

check: ## Fast gate: fmt lint loc test
	scripts/check.sh

check-full: ## Full gate: fast + doctest docs shear typos deny schemas
	scripts/check.sh full

test: ## Run tests (nextest)
	scripts/check.sh test

test-external: ## Run real PBSIM3 + ReSeq2 tests (needs conda/external-tools.yml env, see docs/adapters.md)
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
	@echo "built target/$(MUSL_TARGET)/release/tralala"

smoke: ## End-to-end run on the toy fixture, no external tools
	cargo build --release --locked
	$(BIN) validate fixtures/toy/toy.pack.json
	$(BIN) simulate --force fixtures/toy/toy.run.toml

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
	@cargo update --workspace --quiet
	@git add Cargo.toml Cargo.lock CITATION.cff
	@git commit -m "chore: bump version to $(1)"
	@git tag -a "v$(1)" -m "Release v$(1)"
	@echo "Tagged v$(1). Now run: git push && git push --tags"
endef

release-verify: ## Check that Cargo.toml and CITATION.cff versions agree
	@CFF=$$(sed -n 's/^version: //p' CITATION.cff); \
	if [ "$$CFF" = "$(VERSION)" ]; then echo "versions in sync: $(VERSION)"; \
	else echo "version mismatch: Cargo.toml $(VERSION), CITATION.cff $$CFF" >&2; exit 1; fi

release-patch: release-verify ## Bump patch version, commit, tag
	$(call bump,$(shell echo $(VERSION) | awk -F. '{print $$1"."$$2"."$$3+1}'))

release-minor: release-verify ## Bump minor version, commit, tag
	$(call bump,$(shell echo $(VERSION) | awk -F. '{print $$1"."$$2+1".0"}'))

release-major: release-verify ## Bump major version, commit, tag
	$(call bump,$(shell echo $(VERSION) | awk -F. '{print $$1+1".0.0"}'))
