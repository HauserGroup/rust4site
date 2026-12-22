//! Command line interface.

use clap::Parser;
use rust4site::{Algorithm, Error, Matrix, Msa, Options, Structure, output, run};
use std::fs;
use std::io::{ErrorKind, Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

/// Conservation scores for each site of a protein, from an alignment of its homologs.
#[derive(Parser)]
#[command(version)]
struct Arguments {
    /// Alignment in FASTA, A3M, Clustal or Stockholm format
    alignment: PathBuf,
    /// Name of the sequence to report on [default: the first]
    #[arg(short, long)]
    query: Option<String>,
    /// LG, WAG, JTT, Dayhoff, mtREV or cpREV
    #[arg(short, long, default_value = "LG")]
    matrix: Matrix,
    /// modern, or classic to compare with rate4site 3.0.0 as ConSurf runs it
    #[arg(short, long, default_value = "modern")]
    algorithm: Algorithm,
    /// Tree in Newick format [default: build one]
    #[arg(short, long)]
    tree: Option<PathBuf>,
    /// Structure in PDB format
    #[arg(short, long, requires = "out")]
    pdb: Option<PathBuf>,
    /// Chain of the structure [default: the first]
    #[arg(short, long, requires = "pdb")]
    chain: Option<char>,
    /// Write PREFIX.tsv, .json, .grades, .nwk (and .pdb) instead of printing a table
    #[arg(short, long, value_name = "PREFIX")]
    out: Option<PathBuf>,
}

fn read(path: &Path) -> Result<String, String> {
    const LIMIT: u64 = 128 * 1024 * 1024;
    let fail = |e| format!("Cannot read {}: {e}", path.display());
    let mut text = String::new();
    fs::File::open(path).map_err(fail)?.take(LIMIT + 1).read_to_string(&mut text).map_err(fail)?;
    if text.len() as u64 > LIMIT { Err(format!("{} is larger than {LIMIT} bytes.", path.display())) } else { Ok(text) }
}

/// Writes next to the target and renames, so an interrupted run leaves no half-written result.
fn write(prefix: &Path, extension: &str, text: &str) -> Result<(), String> {
    let mut target = prefix.as_os_str().to_owned();
    target.push(".");
    target.push(extension);
    let mut temporary = target.clone();
    temporary.push(format!(".tmp{}", std::process::id()));
    fs::write(&temporary, text).and_then(|()| fs::rename(&temporary, &target)).map_err(|e| {
        let _ = fs::remove_file(&temporary);
        format!("Cannot write {}: {e}", Path::new(&target).display())
    })
}

fn execute(arguments: &Arguments) -> Result<(), String> {
    let text = |e: Error| e.to_string();
    let msa = Msa::parse(&read(&arguments.alignment)?).map_err(text)?;
    let options = Options {
        query: arguments.query.clone(),
        matrix: arguments.matrix,
        algorithm: arguments.algorithm,
        tree: arguments.tree.as_deref().map(read).transpose()?,
        alignment_source: None,
    };
    // Read the structure first, so a bad file fails before the long calculation.
    let structure = arguments.pdb.as_deref().map(|p| Structure::parse(&read(p)?).map_err(text)).transpose()?;
    let report = run(&msa, &options, &mut |_, _| {}).map_err(text)?;
    let mapping = match &structure {
        Some(s) => {
            let chain = arguments.chain.or_else(|| s.chain_ids().first().copied()).unwrap_or('A');
            Some(s.map(&report, chain).map_err(text)?)
        }
        None => None,
    };
    for warning in report.warnings.iter().chain(mapping.iter().flat_map(|m| &m.warnings)) {
        eprintln!("Warning: {warning}");
    }
    let table = output::tsv(&report);
    let Some(prefix) = &arguments.out else {
        return match std::io::stdout().write_all(table.as_bytes()) {
            Err(e) if e.kind() != ErrorKind::BrokenPipe => Err(format!("Cannot print the table: {e}")),
            _ => Ok(()),
        };
    };
    write(prefix, "tsv", &table)?;
    write(prefix, "json", &output::json(&report).map_err(text)?)?;
    write(prefix, "grades", &output::consurf_grades(&report, mapping.as_ref()))?;
    write(prefix, "nwk", &format!("{}\n", report.tree))?;
    if let (Some(structure), Some(mapping)) = (&structure, &mapping) {
        write(prefix, "pdb", &structure.with_grades(mapping))?;
    }
    Ok(())
}

fn main() -> ExitCode {
    match execute(&Arguments::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}
