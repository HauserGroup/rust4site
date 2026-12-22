# Rules for changes

rust4site is small. Prefer deleting to adding, and one way to do each thing. The rules follow
[CurveBook](https://github.com/HauserGroup/curvebook), which explains the reasons at length.

## Layout

- `crates/rust4site`: library and command line tool. `run` in `lib.rs` is the only entry point.
- `crates/rust4site-wasm`: browser bindings. No calculations here.
- `web`: plain HTML, CSS and JavaScript modules. No framework, bundler or npm.

## Calculations

- One engine. `modern` and `classic` are values of `Settings`; no code asks which one is running.
- Every numerical module cites its paper.
- Never hide a `NaN`: `x.max(0.0)` turns it into 0. Compare first, or return an error.
- Tolerances are relative to the scale of the values.
- Report what ran, not what was asked for: matrix, alpha, log likelihood, tree source, warnings.

## Errors

- Shipped code returns `Error`. No panics, `unwrap` or `unsafe`.
- A message says what happened, where (sequence, line, column), and how to fix it.
- Every parser checks its limits before it allocates.

## Tests

- Expected values come from an independent program or a closed form, never from our own output.
  Reference values live in `tests/oracles` with the script that made them.
- Do not loosen a tolerance to make a test pass. Find the cause.
- Tests of errors check the exact variant.

## Web page

- No requests to other sites: no CDN, fonts or analytics. The one exception is GreenFold, only when the
  user presses Fetch Alignment, and only with the protein name. The page's security policy enforces the list.
- Color never carries meaning alone: grades are also digits, and low confidence is also `*`.
- Strong color is for grades. The accent comes from the same palette, and is the only other one.
- Everything works by keyboard and in light and dark mode.
- Text from files goes in with `textContent`, never `innerHTML`.

## License

This repository is GPL-3.0-or-later. CurveBook is MIT or Apache-2.0 and takes no GPL code, so code
from here must not be copied into CurveBook.

## Before you finish

```sh
cargo fmt --check && cargo clippy --all-targets -- -D warnings && cargo test
web/build.sh && cargo build --release && node web/check.mjs
```
