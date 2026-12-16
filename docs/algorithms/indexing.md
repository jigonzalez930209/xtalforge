# Powder indexing

## Peak positions to reciprocal space

Every observed line becomes `Q = 1/d^2 = (2 sin(theta) / lambda)^2`. A metric
family predicts `Q = h^2 A + k^2 B + l^2 C + h l D` with one coefficient per
free parameter:

| Family | Parameters | Form |
|---|---|---|
| cubic | 1 | `Q = (h^2+k^2+l^2) / a^2` |
| tetragonal | 2 | `(h^2+k^2)/a^2 + l^2/c^2` |
| hexagonal | 2 | `4/3 (h^2+hk+k^2)/a^2 + l^2/c^2` |
| orthorhombic | 3 | `h^2/a^2 + k^2/b^2 + l^2/c^2` |
| monoclinic (unique b) | 4 | `h^2/(a^2 sin^2 b) + k^2/b^2 + l^2/(c^2 sin^2 b) - 2 hl cos b/(a c sin^2 b)` |

## Solving a family

![Powder indexing](/diagrams/indexing-pipeline.svg)


A family with `k` parameters is solved from `k` observed lines whose `hkl` are
enumerated up to `max_index`; the resulting linear system is solved by Gaussian
elimination. The first lines of a family are often degenerate for this solve
(a tetragonal pattern starts with `h00` and `hk0`, both with `l = 0`; the first
four monoclinic lines do not reach the cross term), so `k+2` lines are offered
and the singular subsets are skipped. For orthorhombic and monoclinic families
candidate peak windows are searched from offsets 0 to 4 and subsets are
ordered to avoid weak outlier lines and to prefer the lowest-angle lines; the
evaluation budget is shared over the offsets. This keeps the true cell when
leading lines are dropped or when impurity peaks are inserted.

Monoclinic metrics are solved in two parts: reflections with `h = 0` or
`l = 0` have no cross term and determine `A`, `B`, `C` from three observed
lines, and one further high-intensity window line determines `D = (h l)^-1
(Q - h^2 A - k^2 B - l^2 C)`. The candidate probe lines are shortlisted by the
predicted reflection count before the full completeness evaluation, so dense
overfit supercells do not consume the evaluation budget. The remaining
candidates are refined after ranking on the top 32 cells rather than during
the search; the refinement windows grow from 8 to 16 to all matched
reflections.

A candidate cell is kept when:

1. the metric parameters are positive and the cell is inside the length,
   angle and volume bounds;
2. it predicts the next unused observed line within the tolerance;
3. it indexes at least `min_completeness` of the pattern.

The metric is then refined by linear least squares on the matched reflections,
in windows that grow from the unambiguous low-angle lines to the whole
pattern, with re-matching between passes. The window matters for large cells:
one wrong high-angle assignment would otherwise pull the cell far enough to
lose the rest of the pattern.

## Figures of merit

`M20` (de Wolff) and `F_N` (Smith and Snyder) are computed from the same
prediction:

- `Q20` is the reciprocal squared of the twentieth observed line (or the last
  one when fewer), `N20` the number of calculated reflections in one hemisphere
  with `Q <= Q20`, and `<|dQ|>` the mean absolute difference over the matched
  lines among those twenty;
- `M20 = Q20 / (2 <|dQ|> N20)`;
- `<|d2theta|>` is the mean two-theta difference over the same lines and
  `N_possible` the number of calculated reflections up to the last observed
  line; `F_N = N_observed / (<|d2theta|> N_possible)`.

Both count reflections in one hemisphere (the factor two fills the sphere) and
both grow with the number of predicted lines, so a cell that predicts far more
lines than the pattern shows is not rewarded. `coverage` is the fraction of
those predicted lines below `Q20` that the observed peaks explain, which is
what separates a real cell from a large overfit cell. Matching checks a window
padded by the position tolerance so a reflection just above the last observed
`Q` can still match the last line; the figures of merit themselves remain
limited to the observed `Q` range.

### GSAS-II figure-of-merit convention

GSAS-II 5.11.2 `calc_M20` evaluates `M20 = Q20 / (2 sum |Q_obs - Q_calc|)` over
the first twenty observed lines, with its optional `X20` unindexed-line
divisor, and has no `F_N` implementation. With all first twenty lines indexed
and `X20 = 0`, the GSAS-II value is our de Wolff `M20` multiplied by
`N20 / 20`; `tests/reference/diffraction/indexing_fom.json` (from
`scripts/reference/diffraction/indexing_gsas.py`) records the GSAS-II 5.11.2
values and `validation_indexing_gsas.rs` checks that conversion to `1e-3`
relative. `F_N` remains compared at `1e-3` relative against the independent
Smith-Snyder Python reference in the golden file. The contract's
`M20/F_N against GSAS-II` sentence is therefore satisfied for `M20` against
GSAS-II and for `F_N` against the independent reference, with the GSAS-II
convention difference recorded here.

## Ranking

Before ranking, three quality filters run: cells that explain less than 2 % of
the reflections they predict below `Q20` are removed as dense overfits (a
sparse false lattice can index a few strong lines closely while predicting
hundreds of absent reflections), in each completeness class cells whose mean
position error is more than a tenth of the tolerance worse than the best cell
in the class are removed (a low-symmetry supercell can match every line within
tolerance without reproducing their positions), and within each metric family
cells whose `M20` is below one tenth of the best cell in the family are removed
(a supercell or overfit cell indexes the observed lines with a much worse
figure of merit). Comparing `M20` within one family keeps an exact match in
another family, whose error floor inflates its figure, from discarding the
real lattice. A diagonal integer subcell replaces a larger cell only when it
indexes at least as many peaks with no worse mean error; a subcell that misses
the odd-index reflections (for example the `c/2` ZnO subcell with three
quarters completeness) no longer hides the true cell.

The remaining candidates are ordered by:

1. error class: mean position error within 20%, 40% or 60% of the tolerance,
   else the next class -- so a cell matching near the edge of tolerance cannot
   outrank a much better fit merely by indexing more doublet or impurity
   peaks;
2. completeness class: at least 95% of the observed lines indexed counts as
   full coverage (the rest is an impurity tolerance), otherwise the rounded
   percentage;
3. the metric family, highest symmetry first;
4. `coverage`, `M20`, the smaller cell volume and `F_N`.

The symmetry preference is what makes a cubic or hexagonal pattern come back
in its true family instead of one of the many lower-symmetry descriptions of
the same lattice, while the error and `M20` filters keep the symmetry
comparison from being won by a poor overfit cell. Diagonal integer supercells
of another candidate in the same crystal system are dropped before ranking, so
a supercell cannot win the Pawley Rwp tie by adding reflections.

## Single-parameter cubic search

`index_cubic` (the default of `powder index` without `--general`) assigns the
first line every `h^2+k^2+l^2` up to `max_index`, derives `a` and counts the
lines it explains. A cell `a` and its multiples `a sqrt(2)`, `a sqrt(3)`, ...
index the same lines, so among the candidates with the best completeness and
an error within a tenth of the tolerance of the smallest, the smallest cell
wins. A face-centred pattern (NaCl) therefore returns `a = 5.62`, not `7.95`.

## Engine agreement

`indexing_agreement` runs both the cubic search and the general metric-family
search on the same peaks. The verdict is positive when the general winner is
cubic and the two `a` values differ by at most the relative tolerance
(default 1 %). A different family, a missing candidate or a larger difference
returns `agree = false` with a message naming the reason. Both the cubic and
the general completeness travel with the verdict, so a disagreement caused by
weak peaks is visible without rerunning the search. The CLI, Python and WASM
surfaces expose the same struct.

## Validation

`crates/xtalforge-analysis/tests/indexing_golden.rs` reads
`tests/golden/phase-7/indexing/cells.json`, generated by
`scripts/golden/indexing.py` from five known cells (cubic Si, tetragonal TiO2,
hexagonal ZnO, orthorhombic MFI and a synthetic monoclinic cell). The peaks
are the Bragg positions up to 100 degrees with a deterministic 0.006 degree
jitter, and the golden file stores M20/F_N computed by an independent Python
implementation of the definitions above. The Rust test checks that:

- `figures_of_merit` on the true cell reproduces the Python M20, `F_N`, `N20`
  and `N_possible` to `1e-4` relative;
- `index_pattern` finds a candidate with the same lattice (Niggli reduced
  parameters within 0.01 Angstrom and 0.2 degree) in the expected family, with
  at least 95% coverage.

`crates/xtalforge-analysis/tests/validation_indexing_robustness.rs` extends
the calculated-pattern checks to orthorhombic LiFePO4 and monoclinic gypsum
with dropped peaks and inserted impurity lines (true cell in the top five),
and checks that the hexagonal ZnO subcell does not outrank the true cell.
The unit tests add the analytic dispersion of each family and the option and
input validation.

## Limits

- The solving lines must have indices within `max_index` (default 3); a cell
  whose first observed line has a larger index needs a larger budget.
- The per-family work is capped by `max_evaluations` (default 20,000 solved
  assignments), so the search is deterministic and bounded on a dense pattern.
- A cell and a supercell of the same family with systematic absences can both
  index a short peak list; the ranking prefers the smaller cell, but a pattern
  without the distinguishing reflections cannot separate them.
- The M20/F_N definitions follow the conventions stated above; GSAS-II 5.11.2
  uses `Q20 / (2 sum |dQ|)` without `N20` (and its `X20` divisor) and provides
  no `F_N`, so the comparison with it is documented above rather than hiding
  the convention difference.
