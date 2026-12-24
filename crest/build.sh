#!/bin/bash
# build.sh: needs an isolated tool chain; TOOLCHAIN = directory with rustup/, cargo/ and the venv v/ (requirements/cpu.lock + crest/requirements/perf.lock)
T=${TOOLCHAIN:?set TOOLCHAIN}; export RUSTUP_HOME=$T/rustup CARGO_HOME=$T/cargo CARGO_TARGET_DIR=$T/target PATH=$T/cargo/bin:$T/v/bin:$PATH VIRTUAL_ENV=$T/v RUSTFLAGS="-C target-cpu=native"
cd "$(dirname "$0")/rust" && maturin develop --release -j 8 "$@"
