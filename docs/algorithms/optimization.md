# Optimization, scans and equations of state

## Degrees of freedom

`RelaxMode::Asymmetric` is the default for a non-P1 structure: the variables
are the asymmetric sites, the calculator works on the expanded P1 cell, and
the forces are projected back onto the symmetry-allowed displacements. The
space group is preserved on every step. `RelaxMode::P1` is the ordinary
Cartesian relaxation.

`OptimizeOptions.cell` adds the strain components as variables (averaged over
the point group: a cubic cell keeps one free strain, a triclinic cell six), so
the cell relaxes with the atoms. `CellFreedom` holds selected lengths, angles
or the volume while the shape relaxes, and `OptimizeOptions.pressure` adds the
external pressure term. `OptimizeOptions.fixed_atoms` freezes the listed
atoms.

## Minimizers

![FIRE and L-BFGS](/diagrams/optimization.svg)


- **FIRE** (`Minimizer::Fire`): molecular dynamics with the velocity steered
  downhill, an adaptive time step and a force criterion.
- **L-BFGS** (`Minimizer::Lbfgs`): a limited-memory quasi-Newton method with a
  line search and restarts.

Both stop on `force_tolerance` (eV/Angstrom), `energy_tolerance` (eV) or
`max_steps`. `OptimizationResult { structure, energy, max_force, steps,
converged }` is deterministic. `apply_optimized_geometry` writes the result
back onto the original representation.

## Constraints and scans

`ScanCoordinate` covers a distance, angle or torsion between single atoms
(P1 site indices, minimum image through the lattice), cell parameters and
collective variables such as a centroid endpoint or linear combination.
`Constraint` holds a coordinate near its target with a quadratic penalty.

`relaxed_scan_with` steps the coordinate, constrains it, relaxes everything
else starting from the previous point, and returns
`ScanPoint { target, achieved, energy, max_force, steps, converged,
structure }` for every value. It takes `RunControl` for cancellation and
progress, records an optional trajectory, and can checkpoint to disk and
resume an interrupted scan. `relaxed_scan` is the same run without a control.
The analytic torsion check in `validation_scan_torsion.rs` confirms both
L-BFGS and FIRE follow `0.5 (1 - cos(2 phi))` within 0.05 degrees and 1e-4 eV.
An invalid axis (non-P1 structure, empty values, a degenerate angle) is a
typed error.

The optimizers stop on `force_tolerance`, `energy_tolerance` or `max_steps`.

## Equation of state

`fit_eos(points, EosForm)` fits energy-volume points with Birch-Murnaghan or
Murnaghan and returns `EosFit { v0, e0, b0, b0_prime, rms }`. `b0` is in eV per
Angstrom cubed internally and converted to GPa at the boundary. The points
normally come from a constant-volume scan in which the shape and atoms are
free.
