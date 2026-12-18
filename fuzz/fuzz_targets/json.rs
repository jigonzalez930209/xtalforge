//! Structure document, structure JSON and pymatgen JSON parsers.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_core::StructureDocument::from_json(text);
        let _ = serde_json::from_str::<xtalforge_core::Structure>(text);
        let _ = xtalforge_io::read_pmg_json(text);
    }
});
