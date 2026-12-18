//! VASP output readers and engine parsers.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = xtalforge_io::read_outcar(text);
        let _ = xtalforge_io::read_outcar_structure(text);
        let _ = xtalforge_io::read_vasprun(text);
        let _ = xtalforge_io::read_vasprun_structure(text);
        let _ = xtalforge_engines::parse_vasp_outcar(text);
        let _ = xtalforge_engines::parse_vasp_vasprun(text);
        let _ = xtalforge_engines::parse_vasp_doscar(text);
        let _ = xtalforge_engines::parse_vasp_oszicar(text);
        let _ = xtalforge_engines::parse_vasp_procar(text);
        let _ = xtalforge_engines::parse_vasp_eigenval(text);
    }
});
