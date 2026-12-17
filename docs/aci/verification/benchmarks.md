# Benchmark record

The regression suite passed on merge commit `fa5f5e1`, which incorporates upstream `d0b8a60`. The following results apply to that implementation and Python 3.12.

| Check | Coverage | Result |
| --- | --- | --- |
| ACI packages | Both editions and section tests | 316 passed |
| Repository suite | Includes the ACI tests | 11,011 passed |
| Ruff 0.12.10 | Source and tests | Lint and format checks passed |

## Independent numerical comparison

A separate rectangular-section implementation was evaluated on synthetic inputs for ACI 318-19. The independent calculation is external to this repository. The tolerances were 2 × 10⁻⁹ relative or 10⁻⁶ absolute in the comparison units. The following differences are computational agreement only.

| Quantity | Comparisons | Maximum absolute difference |
| --- | ---: | ---: |
| Concentric nominal strength | 24 | < 5 × 10⁻¹⁰ lbf |
| Nominal axial force | 214 | < 10⁻⁹ lbf |
| Moment about mid-depth | 214 | < 7 × 10⁻⁹ lbf in. |
| Strength reduction factor | 214 | < 3 × 10⁻¹⁶ |
| Solved neutral-axis depth | 144 | < 2 × 10⁻¹⁴ in. |
| Critical perimeter | 9 | 0 in. |
| Two-way concrete resistance | 9 | < 3 × 10⁻¹⁴ psi |
| Moment reversal envelope | 18 | < 2 × 10⁻¹³ psi |

The column grid used 16 in. width, 20 or 30 in. depth, 3, 4, 5, 7, 8 or 9 ksi concrete and 60 or 80 ksi steel. Each layer had two bars, 1.00 in² each at 2 in. from the top and 0.75 in² each at 2 in. from the bottom. Two of 216 trial states intersected a bar and were excluded because the reference used the bar centroid. The [semicircle test](columns.md) covers partial displacement separately.

The shear grid used a 20 by 24 in. column, 4000 psi concrete and effective depths of 8, 15 and 30 in. Interior, edge and corner cases were checked under 30,000 lbf shear and ±500,000 lbf in. transferred moment in each direction separately. These comparisons do not establish biaxial member capacity or verify reinforced punching.
