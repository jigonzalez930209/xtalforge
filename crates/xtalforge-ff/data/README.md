# Embedded force-field data

`uff.json.gz` holds the 218 UFF/UFF4MOF rows ported from Crystal-Builder
`xtal/ff/uff/params.py` (Rappé 1992, Addicoat 2014, Coupry 2016). The
published crate decompresses it on first use, after verifying its SHA-256
checksum (Task 15.3.2):

```bash
gzip -dc uff.json.gz | sha256sum
```

The manifest constant lives in `../src/uff/params.rs`; the provenance entry is
in `THIRD_PARTY.md` at the repository root.

`eeq2019.json` stays embedded uncompressed: it is 5 KiB, so gzip would save
about 3 KiB and the table is small enough to parse directly on first use.

## Charge parameters (Task 24.7.9)

- `qeq.json`: QEq electronegativity, hardness and Gaussian screening radius
  from Rappé and Goddard, J. Phys. Chem. 95 (1991) 3358, factual parameters as
  distributed in Open Babel 3.1.1 `qeq.txt` (103 elements).
- `eqeq.json`: NIST ionisation energies and electron affinities plus the EQeq
  authors' charge-centre table, factual values only. The GPL reference
  program is used only to generate reference numbers under
  `tests/reference/materials/charges.json`; no program code is copied.
- `eeq2019.json`: EEQ2019 parameters from grimme-lab/multicharge as tabulated
  in sci-form (Apache-2.0/MIT); see `THIRD_PARTY.md`.
