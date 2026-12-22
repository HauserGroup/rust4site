//! Errors that name what went wrong, where, and what to do about it.

use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// Input is larger than the parser accepts.
    TooLarge {
        what: &'static str,
        found: usize,
        limit: usize,
    },
    EmptyAlignment,
    /// A line that does not fit the detected format.
    BadLine {
        format: &'static str,
        line: usize,
        reason: &'static str,
    },
    BadCharacter {
        sequence: String,
        position: usize,
        character: char,
    },
    UnequalLengths {
        sequence: String,
        found: usize,
        expected: usize,
    },
    DuplicateName {
        sequence: String,
    },
    TooFewSequences {
        found: usize,
        required: usize,
    },
    UnknownQuery {
        query: String,
    },
    EmptyQuery {
        query: String,
    },
    /// Every column is invariant, so relative rates are undefined.
    NoVariation,
    BadTree {
        position: usize,
        reason: &'static str,
    },
    /// Leaf in the tree without a sequence in the alignment.
    TreeNameNotInAlignment {
        name: String,
    },
    /// Sequence in the alignment without a leaf in the tree.
    SequenceNotInTree {
        name: String,
    },
    UnknownMatrix {
        name: String,
    },
    UnknownAlgorithm {
        name: String,
    },
    BadStructure {
        reason: &'static str,
    },
    UnknownChain {
        chain: String,
        available: String,
    },
    /// The chain and the query are different proteins.
    StructureMismatch {
        chain: String,
        identity_percent: usize,
    },
    Numerical {
        step: &'static str,
        detail: String,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooLarge { what, found, limit } => {
                write!(f, "The {what} is too large: {found}, and the limit is {limit}. Use fewer or shorter sequences.")
            }
            Self::EmptyAlignment => write!(f, "The alignment has no sequences. Provide FASTA, A3M, Clustal or Stockholm text."),
            Self::BadLine { format, line, reason } => {
                write!(f, "Line {line} of the {format} alignment {reason}. Fix that line or export the alignment again.")
            }
            Self::BadCharacter { sequence, position, character } => {
                write!(
                    f,
                    "Sequence \"{sequence}\" has the character '{character}' at position {position}. Use one-letter amino acid codes and '-' for gaps."
                )
            }
            Self::UnequalLengths { sequence, found, expected } => {
                write!(
                    f,
                    "Sequence \"{sequence}\" has {found} columns but the first sequence has {expected}. Align the sequences before uploading them."
                )
            }
            Self::DuplicateName { sequence } => {
                write!(f, "The name \"{sequence}\" is used more than once. Give every sequence its own name (the text before the first space).")
            }
            Self::TooFewSequences { found, required } => {
                write!(f, "The alignment has {found} sequences. At least {required} are needed to build a tree.")
            }
            Self::UnknownQuery { query } => write!(f, "No sequence is named \"{query}\". Choose a name that is in the alignment."),
            Self::EmptyQuery { query } => write!(f, "The query \"{query}\" is only gaps. Choose another query sequence."),
            Self::NoVariation => write!(f, "No column in the alignment varies, so relative rates cannot be estimated. Add more distant homologs."),
            Self::BadTree { position, reason } => write!(f, "The tree {reason} (character {position}). Provide one tree in Newick format."),
            Self::TreeNameNotInAlignment { name } => {
                write!(f, "The tree has \"{name}\", which is not in the alignment. Use the same names in both files.")
            }
            Self::SequenceNotInTree { name } => write!(f, "The sequence \"{name}\" is missing from the tree. Use the same names in both files."),
            Self::UnknownMatrix { name } => write!(f, "There is no matrix named \"{name}\". Use LG, WAG, JTT, Dayhoff, mtREV or cpREV."),
            Self::UnknownAlgorithm { name } => write!(f, "There is no algorithm named \"{name}\". Use modern or classic."),
            Self::BadStructure { reason } => write!(f, "The structure {reason}. Provide a file in PDB format."),
            Self::UnknownChain { chain, available } => write!(f, "The structure has no protein chain \"{chain}\". Available chains: {available}."),
            Self::StructureMismatch { chain, identity_percent } => {
                write!(f, "Chain {chain} matches only {identity_percent}% of the query. Choose the chain or query that belong together.")
            }
            Self::Numerical { step, detail } => {
                write!(f, "The calculation failed while {step} ({detail}). Please report this with the alignment that caused it.")
            }
        }
    }
}

impl std::error::Error for Error {}

impl Error {
    pub(crate) fn numerical(step: &'static str, detail: impl fmt::Display) -> Self {
        Self::Numerical { step, detail: detail.to_string() }
    }
}
