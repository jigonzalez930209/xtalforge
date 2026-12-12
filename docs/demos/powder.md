# Powder pipeline demo

Run the full powder workflow in the browser on the synthetic rutile Cu Kα
pattern: peak finding, indexing, the leading-cell table, Le Bail, Pawley and
Rietveld. The panel calls the same `xtalforge-wasm` functions that the CLI,
Python and Rust APIs use, and shows the JSON result for every stage.

<script setup>
import PowderDemo from '../.vitepress/components/PowderDemo.vue'
</script>

<PowderDemo />

## What the stages do

1. **Peaks** — detects and refines the lines in the pattern.
2. **Indexing** — searches the metric families and ranks the candidate cells.
3. **Leading cells** — groups the cells by systematic-absence class and ranks
   them by a Pawley fit.
4. **Le Bail** — extracts the reflection intensities with fixed positions.
5. **Pawley** — refines the cell, zero shift and profile width with free
   intensities.
6. **Rietveld** — refines the structure on top of the Pawley cell: scale,
   background, zero, cell, width, positions and ADPs.

The same commands are available on the other surfaces:

```bash
xtalforge powder index rutile-cuka.xy --structure TiO2.cif
xtalforge powder lebail rutile-cuka.xy --structure TiO2.cif
xtalforge powder pawley rutile-cuka.xy --structure TiO2.cif
xtalforge powder rietveld rutile-cuka.xy --structure TiO2.cif --positions --adps --zero --cell --width
xtalforge powder automatic rutile-cuka.xy --structure TiO2.cif
```

Every command accepts `--json` and returns the same field names as the panel.
The pipeline is documented in [Powder pipeline](/algorithms/powder) and the
API in [Powder refinement](/api/powder).
