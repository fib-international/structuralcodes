# Shear and moment transfer

## One-way shear

For nonprestressed members use ACI 318-19 Table 22.5.5.1(c) when minimum shear reinforcement is absent. Check the reinforcement provided before using (a) or (b). In `Vc_detailed` the default selects (c). The axial contribution uses positive compression and is capped at 0.05 f′c. The implementation limits the concrete square-root term to 100 in the inch-pound equation. The higher-strength exception needs separate evaluation.

Check the §9.6.3.1 minimum web reinforcement trigger independently of the strength comparison. The [beam example](../examples/beams/shear.md) demonstrates a case where they give different answers. Review [edition differences](../edition-differences.md) for the 2025 floor.

## Two-way shear

For an unreinforced critical perimeter use the average effective depth of the two layers. Evaluate candidate perimeters under §22.6.4.1, including changes in thickness. Section 22.6.4.3 removes the opening shadow when the distance from the column periphery is less than 4h. The [opening example](../examples/slabs/openings.md) gives a geometric check.

Use the reduced perimeter for direct stress Vu/(bo d). Transfer the signed eccentric shear moments to its centroid before calling `vu_extrema`. The x and y arguments denote directions of increasing stress. Resolve physical moments into this convention first. When the product term is nonzero, the two stress gradients are coupled. The implementation evaluates all segment endpoints and reports both signs. Use `vu_max` for the absolute envelope.

For Table 22.6.5.2 compare the governing demand with φvc. Where shear reinforcement is present, the concrete contribution and outer section require different checks.
