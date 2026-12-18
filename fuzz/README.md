# Fuzz targets (Tasks 24.0.10 and 24.14.2)

One target per parser lives in `fuzz_targets/`: the structure formats (CIF,
mCIF, mmCIF, POSCAR, XYZ/extxyz, PDB, SDF/MOL, CSSR, GEN, LAMMPS data/dump,
SHELX, CUBE, CGD, MOL2), engine inputs and outputs (VASP, QE, CP2K, CASTEP,
LAMMPS, GULP), Zeo++ outputs, SMILES, YAML/JSON workflows, the structure JSON
schema and project archives. The directory is outside the workspace so a
normal `cargo build` never pulls the nightly-only libFuzzer runtime.

```bash
rustup toolchain install nightly
cargo install cargo-fuzz
cargo +nightly fuzz list
cargo +nightly fuzz run cif -- -max_total_time=600
```

The `full` validation tier runs every target for ten minutes
(`scripts/reference/fuzz.sh`). A crash is copied into the owning crate's
`tests/` directory as a regression test before the target is fixed.

The committed `corpus/` directories seed the initial targets with small valid
files; cargo-fuzz adds derived inputs to `fuzz/target/`. The smoke run used to
close Task 24.14.2 builds every target and runs a bounded campaign of each.
