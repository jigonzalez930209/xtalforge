//! Zeo++ output parsers.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_analysis::parse_zeo_channels(text);
        let _ = xtalforge_analysis::parse_zeo_volume(text);
    }
});
