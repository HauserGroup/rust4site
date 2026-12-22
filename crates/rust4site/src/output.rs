//! Text exports of a [`Report`].

use crate::{Mapping, Report, Site};
use std::fmt::Write;

fn variety(site: &Site) -> String {
    site.variety.iter().map(|(letter, count)| format!("{letter}:{count}")).collect::<Vec<_>>().join(",")
}

/// Full precision, one row per site, with the settings that ran in `#` lines.
pub fn tsv(report: &Report) -> String {
    let mut text = String::new();
    // Writing to a String cannot fail.
    let _ = writeln!(
        text,
        "# rust4site {} | query {} | matrix {} | algorithm {:?} | alpha {} | log likelihood {} | tree {} | grades set by {}",
        report.version,
        report.query,
        report.matrix.name(),
        report.algorithm,
        report.alpha,
        report.log_likelihood,
        report.tree_source,
        report.settings.grade_rule.name()
    );
    let _ = writeln!(text, "# Matrix: {}", report.matrix_reference);
    if let Some(source) = &report.alignment_source {
        let _ = writeln!(text, "# Alignment: {source}");
    }
    for warning in &report.warnings {
        let _ = writeln!(text, "# Warning: {warning}");
    }
    text.push_str("position\tcolumn\tresidue\tgrade\tlow_confidence\tscore\tscore_low\tscore_high\trate\trate_sd\tsequences_with_residue\tvariety\n");
    for s in &report.sites {
        let _ = writeln!(
            text,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.position,
            s.column,
            s.residue,
            s.grade,
            s.low_confidence,
            s.score,
            s.score_low,
            s.score_high,
            s.rate,
            s.rate_sd,
            s.sequences_with_residue,
            variety(s)
        );
    }
    text
}

/// The `consurf.grades` layout, for tools that already read it.
pub fn consurf_grades(report: &Report, mapping: Option<&Mapping>) -> String {
    let mut text = String::from(
        "\t Amino Acid Conservation Scores\n\t===============================\n\n\
         - POS: position in the query, without gaps.\n\
         - SEQ: residue of the query.\n\
         - 3LATOM: matching residue, number and chain in the structure, or - when there is none.\n\
         - SCORE: standardized rate. Low is conserved.\n\
         - COLOR: grade from 1 (variable) to 9 (conserved). An asterisk marks low confidence.\n\
         - CONFIDENCE INTERVAL: 25% and 75% posterior quantiles of the score.\n\
         - CONFIDENCE INTERVAL COLORS: grades of those two quantiles.\n\
         - MSA DATA: sequences with a residue in this column, out of all sequences.\n\
         - RESIDUE VARIETY: residues in this column, most common first.\n\n\
         \x20POS\t SEQ\t    3LATOM\tSCORE\t\tCOLOR\tCONFIDENCE INTERVAL\tCONFIDENCE INTERVAL COLORS\tMSA DATA\tRESIDUE VARIETY\n\
         \x20   \t    \t        \t(normalized)\t        \t               \n",
    );
    for s in &report.sites {
        let residue = mapping.and_then(|m| m.residues.iter().find(|r| r.position == s.position).map(|r| format!("{}{}:{}", r.name, r.id, m.chain)));
        let letters: Vec<String> = s.variety.iter().map(|(letter, _)| letter.to_string()).collect();
        let _ = writeln!(
            text,
            "{:4}\t{:>4}\t{:>10}\t{:6.3}\t\t{:3}{}\t{:6.3},{:6.3}\t\t\t{:5},{}\t\t\t{:>8}\t{}",
            s.position,
            s.residue,
            residue.as_deref().unwrap_or("-"),
            s.score,
            s.grade,
            if s.low_confidence { "*" } else { "" },
            s.score_low,
            s.score_high,
            s.grade_low,
            s.grade_high,
            format!("{}/{}", s.sequences_with_residue, report.sequences),
            letters.join(",")
        );
    }
    text.push_str("\n\n* Low confidence: fewer than 6 sequences have a residue here, or the interval spans 4 grades or more.\n");
    let _ = writeln!(text, "Widths of the grades set by: {}.", report.settings.grade_rule.name());
    let _ = writeln!(text, "Matrix: {}", report.matrix_reference);
    if let Some(source) = &report.alignment_source {
        let _ = writeln!(text, "Alignment: {source}");
    }
    text
}

pub fn json(report: &Report) -> Result<String, crate::Error> {
    serde_json::to_string_pretty(report).map_err(|e| crate::Error::numerical("writing JSON", e))
}
