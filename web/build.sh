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
# The first page shows the example protein with its grades, before anything is calculated there.
cargo run --release --locked --quiet --package rust4site -- web/pkg/mhc_clustal.aln -q Input_pdb_SEQRES_A -p web/pkg/1lk2.pdb -c A -o web/pkg/example
rm web/pkg/example.tsv web/pkg/example.json web/pkg/example.grades web/pkg/example.nwk
mkdir web/pkg/logo
cp assets/logo/favicon.svg assets/logo/logo-light.svg assets/logo/logo-dark.svg web/pkg/logo/
