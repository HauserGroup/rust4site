# <picture><source srcset="assets/logo/logo-dark.svg" media="(prefers-color-scheme: dark)"><img src="assets/logo/logo-light.svg" alt="rust4site" width="300"></picture>

Conservation scores for each residue of a protein, from an alignment of its homologs. A new
implementation in Rust of the method behind [ConSurf](https://github.com/Rostlab/ConSurf) and its
engine, rate4site. It comes as a web page, a command line tool and a library.
It is an independent implementation, not made or endorsed by the ConSurf or Rate4Site authors.

You provide the alignment (FASTA, A3M, Clustal or Stockholm). rust4site does not search for homologs
or align them. For human proteins, the web page can fetch a precomputed alignment from
[GreenFold](https://greenfold.dsdd.one), which is free for non-commercial use. A tree (Newick) and a structure (PDB) are optional.

## Web page

**<https://hausergroup.org/rust4site/>**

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
- **Grade**: 9 is conserved, 1 is variable. The most extreme sites of the protein set the scale,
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
| Gamma shape | fitted to convergence | the search range and tolerance of rate4site 3.0.0, which stops early |
| Branch lengths | fitted by maximum likelihood | left as neighbor joining gave them, as ConSurf does |
| Rate categories for the scores | 64 | 16, which puts a ceiling on fast sites |
| Width of the grades | set by the most conserved site below the average score and by the most variable site above it, as in current ConSurf | set by the most conserved site alone, as in older ConSurf, so more sites get grade 1 |

Modern takes longer: seconds for tens of sequences, and around half a minute for 300 sequences of
300 residues.

## Compared with rate4site

The classic algorithm follows [rate4site 3.0.0](https://github.com/BenTalLab/rate4site_colab), the
version that the ConSurf notebook uses. The tests compare the two for all six matrices.

- **On the same tree**, scores, standard deviations, grades and the upper ends of the intervals agree to
  the digits that rate4site prints.
- **The lower ends of the intervals** differ. rate4site 3.0.0 reports the rate category below the one
  that holds the 25% point, and rust4site reports the one that holds it. The rate4site intervals are
  wider, so more sites count as low confidence there. rust4site agrees with the older rate4site
  bundled with ConSurf here.
- **With its own tree**, rust4site differs slightly, because rate4site stops its search for each pairwise
  distance early (tolerance 0.01) and rust4site does not. In these tests no score differs by more than
  0.02, with one exception: when two ways to join sequences are nearly tied, the programs can choose
  differently. That happens with WAG and LG on the example, where a few sites differ by up to 0.09 and 0.29.

Results from the older bundled version can differ in more places, because it stops the search for the
gamma shape even earlier.

Some behavior of the older ConSurf code is left out on purpose:

- Asking for LG ran JTT without saying so. Here the matrix that ran is in every output.
- A separate slow program was needed for large alignments, to avoid underflow. Likelihoods are rescaled here.
- Transition probabilities came from a Chebyshev approximation. They come from an eigendecomposition here.

## Development

```sh
cargo test
web/build.sh && cargo build --release && node web/check.mjs   # WebAssembly gives the native result
```

`AGENTS.md` has the rules for changes. `crates/rust4site/tests/oracles/generate.py` rebuilds the
reference values.

## Citing

Please cite rust4site (`CITATION.cff`) together with the method:

- Pupko T, Bell RE, Mayrose I, Glaser F, Ben-Tal N (2002) Rate4Site. *Bioinformatics* 18(suppl 1):S71-S77,
  [doi:10.1093/bioinformatics/18.suppl_1.S71](https://doi.org/10.1093/bioinformatics/18.suppl_1.S71)
- Mayrose I, Graur D, Ben-Tal N, Pupko T (2004) Empirical Bayesian site rates. *Mol Biol Evol* 21:1781-1791,
  [doi:10.1093/molbev/msh194](https://doi.org/10.1093/molbev/msh194)
- Ashkenazy H and others (2016) ConSurf 2016. *Nucleic Acids Res* 44:W344-W350,
  [doi:10.1093/nar/gkw408](https://doi.org/10.1093/nar/gkw408)
- Yariv B and others (2023) The "face-lifted" ConSurf. *Protein Sci* 32:e4582,
  [doi:10.1002/pro.4582](https://doi.org/10.1002/pro.4582)
- With a structure, also Glaser F and others (2003) *Bioinformatics* 19:163-164,
  [doi:10.1093/bioinformatics/19.1.163](https://doi.org/10.1093/bioinformatics/19.1.163), and Landau M and
  others (2005) *Nucleic Acids Res* 33:W299-W302, [doi:10.1093/nar/gki370](https://doi.org/10.1093/nar/gki370)

Cite the matrix you used too. Every output names its paper. If the web page fetched your alignment, cite
GreenFold (Data Science for Drug Design, University of Copenhagen, <https://greenfold.dsdd.one/>) with the
service version and date in the output.

## License

GPL-3.0-or-later. Included work by others:

- `crates/rust4site/src/math.rs` is adapted from [CurveBook](https://github.com/HauserGroup/curvebook), MIT license.
- `web/vendor` has [3Dmol.js](https://3dmol.org), BSD 3-clause license.
  Rego N, Koes D (2015) *Bioinformatics* 31:1322-1324, [doi:10.1093/bioinformatics/btu829](https://doi.org/10.1093/bioinformatics/btu829).
- The grade colors are `managua` from [Scientific colour maps](https://doi.org/10.5281/zenodo.24343380)
  by Fabio Crameri, MIT license, taken from the R package scico by Thomas Lin Pedersen, MIT license.
  They stay readable with color vision deficiency. See also Crameri F, Shephard GE, Heron PJ (2020)
  The misuse of colour in science communication. *Nature Communications* 11:5444,
  [doi:10.1038/s41467-020-19160-7](https://doi.org/10.1038/s41467-020-19160-7). The web page also
  offers the original ConSurf colors, for comparison with published figures.
- The example alignment and structure come from the ConSurf repository. Each matrix in
  `crates/rust4site/data` names its paper.

