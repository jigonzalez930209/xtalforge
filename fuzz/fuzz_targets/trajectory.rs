//! Trajectory parser.
#![no_main]

use std::io::Cursor;

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_io::read_trajectory(text);
        let _ = xtalforge_io::read_trajectory_xyz(text);
        let _ = xtalforge_io::read_xdatcar(text);
        let _ = xtalforge_io::read_geo_end(text);
        let _ = xtalforge_io::XyzIndex::new(text);
        let mut stream = xtalforge_io::stream::XyzStream::new(Cursor::new(text.as_bytes()));
        while let Ok(Some(_)) = stream.next_frame() {}
    }
});
