//! Quantum ESPRESSO input and output parsers.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_io::read_pwscf(text);
        let _ = xtalforge_engines::parse_qe(text);
        let _ = xtalforge_engines::parse_qe_xml(text);
        let _ = xtalforge_engines::parse_qe_bands(text);
        let _ = xtalforge_engines::parse_qe_projwfc(text);
    }
});
