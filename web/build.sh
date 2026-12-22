#!/bin/sh
# Builds the WebAssembly module and copies the example and the logo into web/pkg.
# Needs: cargo install wasm-bindgen-cli --version <the wasm-bindgen version in Cargo.lock>
set -eu
cd "$(dirname "$0")/.."
# Vector instructions: supported by Chrome, Firefox and Safari releases since March 2023.
RUSTFLAGS="-C target-feature=+simd128" cargo build --release --locked --package rust4site-wasm --target wasm32-unknown-unknown
rm -rf web/pkg
wasm-bindgen --target web --no-typescript --out-dir web/pkg target/wasm32-unknown-unknown/release/rust4site_wasm.wasm
cp crates/rust4site/tests/data/mhc_clustal.aln crates/rust4site/tests/data/1lk2.pdb web/pkg/
mkdir web/pkg/logo
cp assets/logo/favicon.svg assets/logo/logo-light.svg assets/logo/logo-dark.svg web/pkg/logo/
