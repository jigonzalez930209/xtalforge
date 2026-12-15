# Recorded remote HTTP responses

These files are the response bodies used by the `ci` fetcher validation
(Task 24.12.5). They are copied verbatim; the tests compare the parsed
structures with the catalogue CIFs.

| File | Provider | Source | Licence |
|---|---|---|---|
| `cod-1000041.cif` | COD | `http://www.crystallography.net/cod/1000041.cif` (2026-12-15) | CC0 |
| `cod-1000043.cif` | COD | `http://www.crystallography.net/cod/1000043.cif` (2026-12-15) | CC0 |
| `optimade-mp-149.json` | OPTIMADE (Materials Project) | `https://optimade.materialsproject.org/v1/structures?filter=id%3D%22mp-149%22` (2026-12-15) | CC BY 4.0 |
| `materials-project-mp-149.json` | Materials Project summary schema | Recorded response shape built from the public OPTIMADE `mp-149` entry above; the live API endpoint requires an API key | CC BY 4.0 |

The COD responses are the same public entries whose structures are already
committed in `tests/materials/` and `tests/corpus/`; the OPTIMADE and
Materials Project entries describe the diamond-Si structure in
`tests/corpus/simple/Si.cif`.
