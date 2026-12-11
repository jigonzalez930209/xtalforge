#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_io::read_structure(text, "poscar");
        let _ = xtalforge_core::StructureDocument::from_json(text);
    }
});
