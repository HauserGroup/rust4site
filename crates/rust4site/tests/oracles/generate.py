# /// script
# requires-python = ">=3.11"
# ///
"""Regenerate rate4site.json from the original C++ program.

    uv run generate.py path/to/rate4site

Build rate4site from github.com/Rostlab/ConSurf (commit 16be890), folder
"3rd party software/rate4site.3.2.source_slow/sourceMar09":

    make CXXFLAGS="-O3 -std=gnu++98 -fpermissive -w -DDOUBLEREP"
"""

import json
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE.parent / "data"
CASES = [
    ("mhc_clustal.aln", "Input_pdb_SEQRES_A", "jtt", "j"),
    ("mhc_clustal.aln", "Input_pdb_SEQRES_A", "wag", "w"),
    ("mhc_clustal.aln", "Input_pdb_SEQRES_A", "dayhoff", "d"),
    ("mhc_clustal.aln", "Input_pdb_SEQRES_A", "mtrev", "r"),
    ("mhc_clustal.aln", "Input_pdb_SEQRES_A", "cprev", "c"),
    ("1lk2.fasta", "2vaa", "jtt", "j"),
]
ROW = re.compile(r"^\s+(\d+)\s+(\w)\s+(\S+)\s+\[\s*(\S+?),\s*(\S+?)\]\s+(\S+)\s+(\d+)/(\d+)")


def short_names(tree: str, alignment: Path) -> str:
    """rate4site keeps whole FASTA headers as names; rust4site uses the text before the first space."""
    headers = [line[1:].strip() for line in alignment.read_text().splitlines() if line.startswith(">")]
    for header in sorted(headers, key=len, reverse=True):
        tree = tree.replace(header, header.split()[0])
    return tree


def run(binary: Path, case: tuple[str, str, str, str]) -> dict:
    alignment, query, matrix, flag = case
    with tempfile.TemporaryDirectory() as tmp:
        args = ["-ib", "-a", query, "-s", str(DATA / alignment), "-zn", f"-M{flag}", "-bn"]
        files = ["-l", "log", "-o", "scores", "-x", "tree", "-y", "raw"]
        subprocess.run([binary, *args, *files], cwd=tmp, check=True, capture_output=True, stdin=subprocess.DEVNULL)
        scores = Path(tmp, "scores").read_text()
        rows = [m.groups() for line in scores.splitlines() if (m := ROW.match(line))]
        return {
            "alignment": alignment,
            "query": query,
            "matrix": matrix,
            "arguments": " ".join(args[:3] + args[5:]),
            "alpha": float(re.search(r"alpha parameter (\S+)", scores)[1]),
            "tree": short_names(Path(tmp, "tree").read_text().strip(), DATA / alignment),
            "residues": "".join(r[1] for r in rows),
            "score": [float(r[2]) for r in rows],
            "score_low": [float(r[3]) for r in rows],
            "score_high": [float(r[4]) for r in rows],
            "sd": [float(r[5]) for r in rows],
            "sequences_with_residue": [int(r[6]) for r in rows],
        }


def main() -> None:
    binary = Path(sys.argv[1]).resolve()
    with ThreadPoolExecutor(4) as pool:
        cases = list(pool.map(lambda case: run(binary, case), CASES))
    out = {
        "generator": "generate.py",
        "program": "rate4site 3.2 (Rostlab/ConSurf 16be890, source_slow, -DDOUBLEREP)",
        "precision": "scores are printed by rate4site with 4 significant digits",
        "cases": cases,
    }
    (HERE / "rate4site.json").write_text(json.dumps(out) + "\n")


main()
