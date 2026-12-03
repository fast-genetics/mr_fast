# mr_fast, built from source. docker build -f container/Dockerfile -t mr_fast .
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock rust-toolchain.toml ./
COPY crates ./crates
# selftest has cases of the bundled answer key compiled in
COPY tests/golden ./tests/golden
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/mr_fast /usr/local/bin/mr_fast
ENTRYPOINT ["mr_fast"]
