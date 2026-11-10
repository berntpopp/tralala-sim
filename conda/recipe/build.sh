#!/bin/bash -euo
# Native (glibc) build; conda supplies the sysroot via stdlib('c'). --locked uses the committed lockfile.
export CARGO_HOME="$(pwd)/.cargo"
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml
cargo install --locked --no-track --path crates/tralala --root "${PREFIX}"
