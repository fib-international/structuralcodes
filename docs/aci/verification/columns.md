# Column benchmarks

## Concentric compression

For a 400 mm square tied column, 3200 mm² steel, f′c = 30 MPa and fy = 420 MPa, Eq. (22.4.2.2) in both editions gives Po = 0.85 × 30 × (160000 − 3200) + 420 × 3200 = 5342.4 kN. The reduced tied-column limit is 0.65 × 0.80 × Po = 2778.048 kN. Counting gross concrete plus steel would add 81.6 kN before reduction.

## Cut through a circular bar

For a bar of radius r cut through its centre, the compressed area is πr²/2 and its first moment about the centre is 2r³/3. The test `test_cut_through_bar` in `tests/test_aci318_19/test_section.py` checks force, both moments and recovery of c. The hole and translation test checks that the moment reference follows the gross centroid.

## Combined compression and bending

For the [edition comparison](../examples/columns/interaction.md), c = 140 mm gives εt = 0.003(360/140 − 1) = 0.004714. Nominal compression is 1078.34 kN. The lower and balanced endpoints are 441.26 and 1660.66 kN. Table 21.2.2 gives φ = 0.87044. The ACI 318-25 interpolation limits it to 0.76939. Compare at the same nominal state before applying the reduction.
