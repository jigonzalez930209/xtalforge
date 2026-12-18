//! LAMMPS data, dump, log and trajectory parsers.
#![no_main]

use std::io::Cursor;

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_io::read_lammps(text);
        let _ = xtalforge_io::read_lammps_dump(text);
        let _ = xtalforge_io::read_lammps_dump_with_types(text, &["C", "O"]);
        let _ = xtalforge_io::read_trajectory(text);
        let _ = xtalforge_engines::parse_lammps(text);
        let _ = xtalforge_engines::parse_lammps_log(text);
        let _ = xtalforge_engines::parse_lammps_dump(text);
        let _ = xtalforge_engines::parse_lammps_dump_with_types(text, &["C", "O"]);
        let mut stream = xtalforge_io::stream::LammpsStream::new(Cursor::new(text.as_bytes()));
        while let Ok(Some(_)) = stream.next_frame() {}
    }
});
