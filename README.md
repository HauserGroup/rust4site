# rust4site

Conservation scores for each residue of a protein, from an alignment of its homologs. A new
implementation in Rust of the method behind [ConSurf](https://github.com/Rostlab/ConSurf) and its
engine, rate4site. It comes as a web page, a command line tool and a library.

You provide the alignment (FASTA, A3M, Clustal or Stockholm). rust4site does not search for homologs
or align them. A tree (Newick) and a structure (PDB) are optional.

## Web page

**<https://hausergroup.github.io/rust4site/>**

The page runs the calculation in the browser, and your files are not sent anywhere. To run it on your
own computer:

```sh
rustup target add wasm32-unknown-unknown
cargo install --locked wasm-bindgen-cli --version 0.2.130   # the version in Cargo.lock
web/build.sh
python3 -m http.server --directory web
```

Then open <http://localhost:8000>.

## Command line

```sh
cargo install --path crates/rust4site
rust4site alignment.fasta > scores.tsv
rust4site alignment.fasta --query MY_PROTEIN --pdb structure.pdb --chain A --out result
```

The second form writes `result.tsv`, `.json`, `.grades` (the ConSurf layout), `.nwk`, and a `.pdb`
with the grades in the B-factor column. `rust4site --help` lists the options.

## Library

```rust
use rust4site::{Msa, Options, run};

let msa = Msa::parse(&text)?;
let report = run(&msa, &Options::default(), &mut |_stage, _share| {})?;
for site in &report.sites {
    println!("{}{} {:.3} {}", site.residue, site.position, site.score, site.grade);
}
```

## Reading the results

- **Score**: the evolutionary rate of the site, standardized over the query. Low is conserved.
- **Grade**: 9 is conserved, 1 is variable. The scale is set by the most conserved site of the protein,
  so do not compare scores or grades between proteins.
- **\***: low confidence. Fewer than 6 sequences have a residue there, or the 25% to 75% interval
  spans 4 grades or more.

## Method

1. Maximum likelihood distances between all pairs of sequences, then a neighbor joining tree. Or your tree.
2. The shape of the gamma distribution of rates is fitted to the alignment.
3. Each site gets the posterior mean of its rate (empirical Bayes), with a 25% to 75% interval.

Two settings are yours to choose.

**Matrix**: LG (default), WAG, JTT, Dayhoff, mtREV or cpREV.

**Algorithm**: the same code with different settings.

| | Modern (default) | Classic |
|---|---|---|
| Gamma shape | fitted to convergence | the search range and tolerance of rate4site, which stops early |
| Branch lengths | fitted by maximum likelihood | left as neighbor joining gave them, as ConSurf does |
| Rate categories for the scores | 64 | 16, which puts a ceiling on fast sites |

Modern takes longer: seconds for tens of sequences, and around half a minute for 300 sequences of
300 residues.

## Compared with rate4site

The tests compare the classic algorithm with rate4site, built from the source in the ConSurf
repository, on two alignments and with the five matrices that it knows.

- **On the same tree**, scores, standard deviations and intervals agree to the digits that rate4site prints.
- **With its own tree**, rust4site differs slightly, because rate4site stops its search for each pairwise
  distance early (tolerance 0.01) and rust4site does not. In these tests the largest difference in a
  score is 0.09 with WAG, and below 0.015 with the other matrices.

Some behavior of the ConSurf scripts is left out on purpose:

- Asking for LG ran JTT without saying so. Here the matrix that ran is in every output.
- A separate slow program was needed for large alignments, to avoid underflow. Likelihoods are rescaled here.
- Transition probabilities came from a Chebyshev approximation. They come from an eigendecomposition here.

The score file that ships with the ConSurf example has the same scores as the source, but its lower
interval bounds are one rate category lower. It appears to come from another version of rate4site.

## Development

```sh
cargo test
web/build.sh && cargo build --release && node web/check.mjs   # WebAssembly gives the native result
```

`AGENTS.md` has the rules for changes. `crates/rust4site/tests/oracles/generate.py` rebuilds the
reference values.

## License

GPL-3.0-or-later. Included work by others:

- `crates/rust4site/src/math.rs` is adapted from [CurveBook](https://github.com/HauserGroup/curvebook), MIT license.
- `web/vendor` has [3Dmol.js](https://3dmol.org), BSD 3-clause license.
- The grade colors are `managua` from [Scientific colour maps](https://doi.org/10.5281/zenodo.24343380)
  by Fabio Crameri, MIT license, taken from the R package scico by Thomas Lin Pedersen, MIT license.
  They stay readable with color vision deficiency. See also Crameri F, Shephard GE, Heron PJ (2020)
  The misuse of colour in science communication. *Nature Communications* 11:5444,
  [doi:10.1038/s41467-020-19160-7](https://doi.org/10.1038/s41467-020-19160-7). The web page also
  offers the original ConSurf colors, for comparison with published figures.
- The example alignment and structure come from the ConSurf repository. Each matrix in
  `crates/rust4site/data` names its paper.

Please cite the method papers in `CITATION.cff`.
