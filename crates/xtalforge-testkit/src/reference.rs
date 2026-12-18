//! Reference fixture loader and input-digest verification (Task 24.0.2).

use serde::Deserialize;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::path::Path;

/// One recorded input file.
#[derive(Debug, Clone, Deserialize)]
pub struct ReferenceInput {
    /// Repository-relative path.
    pub path: String,
    /// Lowercase SHA-256 of the file.
    pub sha256: String,
}

/// The provenance envelope of a committed reference fixture.
#[derive(Debug, Clone, Deserialize)]
pub struct ReferenceFile {
    /// Generator script, relative to the repository root.
    pub generator: String,
    /// Tool and library versions the generator recorded.
    pub tool_versions: BTreeMap<String, String>,
    /// Command line that produced the fixture.
    pub command: String,
    /// Input files and their digests.
    pub inputs: Vec<ReferenceInput>,
    /// Deterministic creation date.
    pub created: String,
    /// Deterministic machine label.
    pub machine: String,
    /// Named tolerances used by the consumers.
    pub tolerances: BTreeMap<String, f64>,
    /// Domain-specific case list.
    pub cases: Vec<serde_json::Value>,
    /// Additional domain-specific top-level fields.
    #[serde(flatten)]
    pub extra: BTreeMap<String, serde_json::Value>,
}

impl ReferenceFile {
    /// Reads and parses a fixture.
    ///
    /// # Errors
    ///
    /// Returns a message when the file cannot be read or parsed.
    pub fn load(path: impl AsRef<Path>) -> Result<Self, String> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path)
            .map_err(|error| format!("cannot read {}: {error}", path.display()))?;
        serde_json::from_str(&text)
            .map_err(|error| format!("cannot parse {}: {error}", path.display()))
    }

    /// Verifies every recorded input digest below `root`.
    ///
    /// # Errors
    ///
    /// Returns a message for a missing input, an unreadable file or a digest
    /// mismatch (a changed corpus file fails loudly, by design).
    pub fn verify_inputs(&self, root: impl AsRef<Path>) -> Result<(), String> {
        let root = root.as_ref();
        for input in &self.inputs {
            let path = root.join(&input.path);
            let bytes = std::fs::read(&path)
                .map_err(|error| format!("cannot read input {}: {error}", path.display()))?;
            let digest = hex(&Sha256::digest(&bytes));
            if digest != input.sha256 {
                return Err(format!(
                    "input digest mismatch for {}: recorded {}, found {}; \
                     regenerate the reference and review the diff",
                    input.path, input.sha256, digest
                ));
            }
        }
        Ok(())
    }

    /// Looks up a named tolerance.
    ///
    /// # Errors
    ///
    /// Returns a message when the fixture does not record the tolerance.
    pub fn tolerance(&self, name: &str) -> Result<f64, String> {
        self.tolerances
            .get(name)
            .copied()
            .ok_or_else(|| format!("reference does not record the tolerance `{name}`"))
    }
}

fn hex(bytes: &[u8]) -> String {
    let mut text = String::with_capacity(bytes.len() * 2);
    for byte in bytes {
        use std::fmt::Write;
        let _ = write!(text, "{byte:02x}");
    }
    text
}
