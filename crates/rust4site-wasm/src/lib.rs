//! Browser bindings. Text and JSON go in, JSON comes out; nothing is kept between calls.
//!
//! Failures are JSON too: `{"input": ..., "message": ...}`, so the page can show each message next
//! to the input that caused it.

use rust4site::{Error, Mapping, Msa, Options, Report, Stage, Structure, output, run, select_homologs};
use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
enum Input {
    Alignment,
    Query,
    Tree,
    Structure,
    /// Not caused by one input.
    Run,
}

#[derive(Debug, Serialize)]
struct Failure {
    input: Input,
    message: String,
}

impl From<Error> for Failure {
    fn from(error: Error) -> Self {
        let input = match &error {
            Error::UnknownQuery { .. } | Error::EmptyQuery { .. } => Input::Query,
            Error::BadTree { .. } | Error::TreeNameNotInAlignment { .. } | Error::SequenceNotInTree { .. } => Input::Tree,
            Error::BadStructure { .. } | Error::UnknownChain { .. } | Error::StructureMismatch { .. } => Input::Structure,
            Error::UnknownMatrix { .. } | Error::UnknownAlgorithm { .. } | Error::Numerical { .. } => Input::Run,
            _ => Input::Alignment,
        };
        Self { input, message: error.to_string() }
    }
}

impl From<serde_json::Error> for Failure {
    fn from(error: serde_json::Error) -> Self {
        Self { input: Input::Run, message: format!("The page and the calculation do not understand each other ({error}). Reload the page.") }
    }
}

impl From<Failure> for JsValue {
    fn from(failure: Failure) -> Self {
        Self::from_str(&serde_json::to_string(&failure).unwrap_or(failure.message))
    }
}

/// Structure failures all belong to the structure input, including a file that is too large.
fn structure_failure(error: Error) -> Failure {
    Failure { input: Input::Structure, message: error.to_string() }
}

#[derive(Serialize)]
struct AlignmentSummary<'a> {
    format: &'static str,
    names: &'a [String],
    columns: usize,
}

#[derive(Deserialize)]
struct Deep {
    alignment: String,
    /// Name to give to the first sequence.
    query: String,
}

#[derive(Serialize)]
struct Selected {
    alignment: String,
    found: usize,
    suitable: usize,
    kept: usize,
}

#[derive(Deserialize)]
struct Request {
    alignment: String,
    /// Where the alignment came from, when the page fetched it.
    source: Option<String>,
    query: Option<String>,
    matrix: String,
    algorithm: String,
    tree: Option<String>,
    structure: Option<String>,
    chain: Option<char>,
}

#[derive(Serialize)]
struct Response {
    report: Report,
    mapping: Option<Mapping>,
    /// Set when the scores are fine but do not fit the structure, so a long run is not lost.
    structure_failure: Option<Failure>,
    files: Files,
}

#[derive(Serialize)]
struct Files {
    tsv: String,
    json: String,
    grades: String,
    nwk: String,
    pdb: Option<String>,
}

fn summarize_alignment(text: &str) -> Result<String, Failure> {
    let msa = Msa::parse(text)?;
    Ok(serde_json::to_string(&AlignmentSummary { format: msa.format(), names: msa.names(), columns: msa.columns() })?)
}

fn select_request(request: &str) -> Result<String, Failure> {
    let deep: Deep = serde_json::from_str(request)?;
    let picked = select_homologs(&deep.alignment, &deep.query)?;
    Ok(serde_json::to_string(&Selected { alignment: picked.alignment, found: picked.found, suitable: picked.suitable, kept: picked.kept })?)
}

fn analyze_request(request: &str, progress: &mut dyn FnMut(Stage, f64)) -> Result<String, Failure> {
    let request: Request = serde_json::from_str(request)?;
    let options = Options {
        query: request.query,
        matrix: request.matrix.parse()?,
        algorithm: request.algorithm.parse()?,
        tree: request.tree,
        alignment_source: request.source,
    };
    let msa = Msa::parse(&request.alignment)?;
    // Before the long calculation, so a bad file is reported at once.
    let structure = request.structure.as_deref().map(Structure::parse).transpose().map_err(structure_failure)?;
    let report = run(&msa, &options, progress)?;

    let mapped = structure.as_ref().map(|s| {
        let chain = request.chain.or_else(|| s.chain_ids().first().copied()).unwrap_or('A');
        s.map(&report, chain)
    });
    let (mapping, structure_failure) = match mapped {
        Some(Ok(mapping)) => (Some(mapping), None),
        Some(Err(error)) => (None, Some(structure_failure(error))),
        None => (None, None),
    };
    let files = Files {
        tsv: output::tsv(&report),
        json: output::json(&report)?,
        grades: output::consurf_grades(&report, mapping.as_ref()),
        nwk: format!("{}\n", report.tree),
        pdb: structure.as_ref().zip(mapping.as_ref()).map(|(s, m)| s.with_grades(m)),
    };
    Ok(serde_json::to_string(&Response { report, mapping, structure_failure, files })?)
}

#[wasm_bindgen]
extern "C" {
    /// A JavaScript function that takes the stage name and the share of it that is done.
    pub type Progress;
    #[wasm_bindgen(method, catch)]
    fn call(this: &Progress, this_argument: &JsValue, stage: &str, share: f64) -> Result<(), JsValue>;
}

/// Format, sequence names and number of columns.
#[wasm_bindgen]
pub fn inspect_alignment(text: &str) -> Result<String, JsValue> {
    Ok(summarize_alignment(text)?)
}

/// Picks homologs from a deep alignment. Takes and gives JSON.
#[wasm_bindgen]
pub fn select(request: &str) -> Result<String, JsValue> {
    Ok(select_request(request)?)
}

/// Chain names of a PDB file, as a JSON list.
#[wasm_bindgen]
pub fn inspect_structure(text: &str) -> Result<String, JsValue> {
    let structure = Structure::parse(text).map_err(structure_failure)?;
    Ok(serde_json::to_string(&structure.chain_ids()).map_err(Failure::from)?)
}

/// Runs the calculation.
#[wasm_bindgen]
pub fn analyze(request: &str, progress: &Progress) -> Result<String, JsValue> {
    let mut report_progress = |stage: Stage, share: f64| {
        let name = match stage {
            Stage::Tree => "tree",
            Stage::Fit => "fit",
            Stage::Rates => "rates",
        };
        // A page that fails to draw progress should not stop the calculation.
        let _ = progress.call(&JsValue::NULL, name, share);
    };
    Ok(analyze_request(request, &mut report_progress)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};

    const ALIGNMENT: &str = ">a\nACDEFGHIKL\n>b\nACDEFGHIRL\n>c\nSCDQFGHIKM\n>d\nACNEYGHVKL\n";

    fn analyze(changes: &Value) -> Result<Value, Failure> {
        let mut request = json!({"alignment": ALIGNMENT, "matrix": "LG", "algorithm": "modern"});
        for (key, value) in changes.as_object().unwrap() {
            request[key] = value.clone();
        }
        analyze_request(&request.to_string(), &mut |_, _| {}).map(|text| serde_json::from_str(&text).unwrap())
    }

    #[test]
    fn failures_name_the_input_that_caused_them() {
        let input = |changes: Value| analyze(&changes).unwrap_err().input;
        assert_eq!(input(json!({"alignment": ""})), Input::Alignment);
        assert_eq!(input(json!({"query": "z"})), Input::Query);
        assert_eq!(input(json!({"tree": "(a,b,"})), Input::Tree);
        assert_eq!(input(json!({"structure": "nothing"})), Input::Structure);
        assert_eq!(input(json!({"matrix": "z"})), Input::Run);
    }

    #[test]
    fn selecting_names_the_query() {
        let picked: Value = serde_json::from_str(&select_request(&json!({"alignment": ALIGNMENT, "query": "P1"}).to_string()).unwrap()).unwrap();
        assert!(picked["alignment"].as_str().unwrap().starts_with(">P1\nACDEFGHIKL\n"));
        assert_eq!(picked["found"], 4);
        assert_eq!(select_request(r#"{"alignment": "", "query": "P1"}"#).unwrap_err().input, Input::Alignment);
    }

    #[test]
    fn scores_survive_a_structure_that_does_not_fit() {
        let pdb: String = (1..12).map(|i| format!("ATOM  {i:5}  CA  TRP A{i:4}      10.000  10.000  10.000  1.00  0.00\n")).collect();
        let response = analyze(&json!({"structure": pdb})).unwrap();
        assert_eq!(response["structure_failure"]["input"], "structure");
        assert_eq!(response["report"]["sites"].as_array().unwrap().len(), 10);
        assert_eq!(response["files"]["pdb"], Value::Null);
    }
}
