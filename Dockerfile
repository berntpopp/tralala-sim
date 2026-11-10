# syntax=docker/dockerfile:1
# Static musl build of tralala in a distroless image. External simulators are not included.
FROM rust:1.99.1-alpine@sha256:44819b27be4c97b0e4d7203bd2e02c4820f97700211b6a37fb4c246a2de59383 AS build
WORKDIR /src
# rust-toolchain.toml is not copied: the image already is the pinned toolchain.
COPY Cargo.toml Cargo.lock ./
COPY .cargo .cargo
COPY crates crates
COPY packs packs
COPY schemas schemas
RUN cargo build --release --locked --target x86_64-unknown-linux-musl

FROM gcr.io/distroless/static-debian13:nonroot@sha256:25ac8f0c3b2334a9eb05452266bd4697864a8c8ef0ef71e5e6480d7f92868329
COPY --from=build /src/target/x86_64-unknown-linux-musl/release/tralala /usr/local/bin/tralala
USER nonroot
ENTRYPOINT ["/usr/local/bin/tralala"]
