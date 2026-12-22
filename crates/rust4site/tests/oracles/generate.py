# /// script
# requires-python = ">=3.11"
# ///
"""Regenerate rate4site.json from two versions of rate4site, and ConSurf's own grading.

    uv run generate.py path/to/3.0.0/rate4site path/to/bundled/rate4site path/to/consurf.py

3.0.0 is the reference for the classic algorithm. Source: github.com/BenTalLab/rate4site_colab
(commit 6588dea). A fresh clone has file times that make it ask for old autotools, so:

    touch aclocal.m4 && sleep 1 && touch configure config.h.in && sleep 1
    find . -name Makefile.in -exec touch {} + && ./configure CXXFLAGS="-O2 -fpermissive -w"
    make ACLOCAL=: AUTOCONF=: AUTOMAKE=: AUTOHEADER=:

The older version bundled with ConSurf is the reference for the lower end of the intervals, which
3.0.0 puts one rate category too low. It has no LG, and stops the search for alpha sooner, so only
matrices where both versions find the same alpha are used. Source: github.com/Rostlab/ConSurf
(commit 16be890), folder "3rd party software/rate4site.3.2.source_slow/sourceMar09":

    make CXXFLAGS="-O3 -std=gnu++98 -fpermissive -w -DDOUBLEREP"

The grades by both extremes come from the function `assign_colors_according_to_r4s_layers` of the
ConSurf notebook, applied to the scores of 3.0.0. Source: github.com/BenTalLab/consurf (commit
c6d4651), file consurf.py. That repository has no license, so only the resulting grades are kept here.
"""

import ast
import io
import json
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE.parent / "data"
MHC = ("mhc_clustal.aln", "Input_pdb_SEQRES_A")
CASES = [
    ("3.0.0", *MHC, "jtt", "j"),
    ("3.0.0", *MHC, "wag", "w"),
    ("3.0.0", *MHC, "dayhoff", "d"),
    ("3.0.0", *MHC, "mtrev", "r"),
    ("3.0.0", *MHC, "cprev", "c"),
    ("3.0.0", *MHC, "lg", "l"),
    ("3.0.0", "1lk2.fasta", "2vaa", "jtt", "j"),
    ("bundled", *MHC, "jtt", "j"),
    ("bundled", *MHC, "wag", "w"),
    ("bundled", *MHC, "mtrev", "r"),
    ("bundled", "1lk2.fasta", "2vaa", "jtt", "j"),
]
ROW = re.compile(r"^\s+(\d+)\s+(\w)\s+(\S+)\s+\[\s*(\S+?),\s*(\S+?)\]\s+(\S+)\s+(\d+)/(\d+)")


def short_names(tree: str, alignment: Path) -> str:
    """rate4site keeps whole FASTA headers as names; rust4site uses the text before the first space."""
    headers = [line[1:].strip() for line in alignment.read_text().splitlines() if line.startswith(">")]
    for header in sorted(headers, key=len, reverse=True):
        tree = tree.replace(header, header.split()[0])
    return tree


def run(binaries: dict[str, Path], consurf: Path, case: tuple[str, str, str, str, str]) -> dict:
    program, alignment, query, matrix, flag = case
    with tempfile.TemporaryDirectory() as tmp:
        args = ["-ib", "-a", query, "-s", str(DATA / alignment), "-zn", f"-M{flag}", "-bn"]
        files = ["-l", "log", "-o", "scores", "-x", "tree", "-y", "raw"]
        subprocess.run([binaries[program], *args, *files], cwd=tmp, check=True, capture_output=True, stdin=subprocess.DEVNULL)
        scores = Path(tmp, "scores").read_text()
        rows = [m.groups() for line in scores.splitlines() if (m := ROW.match(line))]
        return {
            "program": program,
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
            "grades_by_both_extremes": consurf_grades(consurf, Path(tmp, "scores")) if program == "3.0.0" else None,
        }


def consurf_grades(source: Path, scores: Path) -> dict:
    """Runs only the grading function of the notebook. Its color index 0 to 8 is grade 9 to 1."""
    name = "assign_colors_according_to_r4s_layers"
    tree = ast.parse(source.read_text())
    function = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name][-1:]
    rows: list[dict] = []
    scope = {
        "re": re,
        "LOG": io.StringIO(),
        "form": {"ALGORITHM": "Bayes"},
        "vars": {"gradesPE_Output": rows, "r4s_out": str(scores)},
        "bayesInterval": 3,
        "ColorScale": {i: 9 - i for i in range(9)},
    }
    exec(compile(ast.Module(function, []), str(source), "exec"), scope)
    scope[name]()
    return {
        "score": [r["COLOR"] for r in rows],
        "low": [9 - r["INTERVAL_LOW_COLOR"] for r in rows],
        "high": [9 - r["INTERVAL_HIGH_COLOR"] for r in rows],
        "low_confidence": [r["ISD"] == 1 for r in rows],
    }


def main() -> None:
    binaries = {"3.0.0": Path(sys.argv[1]).resolve(), "bundled": Path(sys.argv[2]).resolve()}
    consurf = Path(sys.argv[3]).resolve()
    with ThreadPoolExecutor(4) as pool:
        cases = list(pool.map(lambda case: run(binaries, consurf, case), CASES))
    out = {
        "generator": "generate.py",
        "programs": {
            "3.0.0": "rate4site 3.0.0 (BenTalLab/rate4site_colab 6588dea)",
            "bundled": "rate4site 3.2 (Rostlab/ConSurf 16be890, source_slow, -DDOUBLEREP)",
            "grades_by_both_extremes": "consurf.py (BenTalLab/consurf c6d4651)",
        },
        "precision": "scores are printed by rate4site with 4 significant digits",
        "cases": cases,
    }
    (HERE / "rate4site.json").write_text(json.dumps(out) + "\n")


main()
