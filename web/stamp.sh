#!/bin/sh
# Adds a version to the addresses of the page's own files: web/stamp.sh <folder> <version>
# Browsers keep each file for ten minutes. Without this, a new page can run with an old script.
set -eu
cd "$1"
stamp() {
  # A pattern that no longer matches must stop the deployment.
  grep -qE "$2" "$1" || { echo "stamp.sh: nothing to stamp in $1" >&2; exit 1; }
  sed -E "s#$2#\\1?v=$3\\2#g" "$1" > "$1.new"
  mv "$1.new" "$1"
}
stamp index.html '(="[a-zA-Z0-9_./-]+\.[jcs][sv][sg]?)(")' "$2"
stamp app.js '("worker\.js)(")' "$2"
stamp worker.js '(rust4site_wasm\.js)(")' "$2"
stamp pkg/rust4site_wasm.js '(rust4site_wasm_bg\.wasm)(["'"'"'])' "$2"
