// Compares the WebAssembly build with the native command line tool on the example.
// Run after `web/build.sh` and `cargo build --release`: node web/check.mjs
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { mkdtempSync, readFileSync, rmSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import { analyze, initSync, inspect_alignment } from "./pkg/rust4site_wasm.js";

const here = (path) => fileURLToPath(new URL(path, import.meta.url));
const TOLERANCE = 1e-6;
initSync({ module: readFileSync(here("pkg/rust4site_wasm_bg.wasm")) });

const alignment = readFileSync(here("pkg/mhc_clustal.aln"), "utf8");
const query = "Input_pdb_SEQRES_A";
const folder = mkdtempSync(join(tmpdir(), "rust4site-"));
let compared = 0;

function same(ours, native, path) {
  if (typeof native === "number") {
    compared += 1;
    assert.ok(Math.abs(ours - native) <= TOLERANCE * Math.max(1, Math.abs(native)), `${path}: ${ours} in WebAssembly, ${native} native`);
  } else if (native !== null && typeof native === "object") {
    assert.deepEqual(Object.keys(ours), Object.keys(native), path);
    for (const key of Object.keys(native)) same(ours[key], native[key], `${path}.${key}`);
  } else if (!path.endsWith(".tree")) {
    // The tree is text with every branch length in it; its effect shows in the numbers.
    assert.equal(ours, native, path);
  }
}

try {
  for (const algorithm of ["modern", "classic"]) {
    const stages = new Set();
    const request = JSON.stringify({ alignment, query, algorithm, matrix: "LG", structure: readFileSync(here("pkg/1lk2.pdb"), "utf8"), chain: "A" });
    const { report, mapped: { mapping } } = JSON.parse(analyze(request, (stage) => stages.add(stage)));
    assert.deepEqual([...stages], ["tree", "fit", "rates"]);
    assert.equal(mapping.identity, 1);
    const prefix = join(folder, algorithm);
    execFileSync(here("../target/release/rust4site"), [here("pkg/mhc_clustal.aln"), "-q", query, "-a", algorithm, "-o", prefix]);
    same(report, JSON.parse(readFileSync(`${prefix}.json`, "utf8")), algorithm);
  }
} finally {
  rmSync(folder, { recursive: true });
}
assert.throws(() => inspect_alignment(""), (error) => JSON.parse(error).input === "alignment");
console.log(`WebAssembly and native agree on ${compared} numbers (tolerance ${TOLERANCE}).`);
