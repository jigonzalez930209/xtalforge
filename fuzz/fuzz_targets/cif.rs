//! CIF and streaming CIF parsers.
#![no_main]

use std::io::Cursor;

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_io::read_cif(text);
        let _ = xtalforge_io::read_cif_all(text);
        let _ = xtalforge_io::read_cif_stream(Cursor::new(text.as_bytes()));
    }
});
