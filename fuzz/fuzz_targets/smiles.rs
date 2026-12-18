//! SMILES parser and sketch builder.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_build::parse_smiles(text);
        let _ = xtalforge_build::from_smiles(text);
    }
});
