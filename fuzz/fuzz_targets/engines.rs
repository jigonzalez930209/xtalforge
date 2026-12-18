//! GULP and LAMMPS engine output parsers.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_engines::parse_gulp(text);
        let _ = xtalforge_engines::parse_lammps(text);
        let _ = xtalforge_engines::parse_lammps_log(text);
        let _ = xtalforge_engines::parse_lammps_dump(text);
        let _ = xtalforge_engines::parse_lammps_dump_with_types(text, &["C", "O"]);
    }
});
