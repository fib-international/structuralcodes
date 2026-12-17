# Shear and moment transfer

## One-way shear

For nonprestressed members use ACI 318-19 Table 22.5.5.1(c) when minimum shear reinforcement is absent. Check the reinforcement provided before using (a) or (b). In `Vc_detailed` the default selects (c). The axial contribution uses positive compression and is capped at 0.05 f′c. The implementation limits the concrete square-root term to 100 in the inch-pound equation. The higher-strength exception needs separate evaluation.

Check the §9.6.3.1 minimum web reinforcement trigger independently of the strength comparison. The [beam example](../examples/beams/shear.md) demonstrates a case where they give different answers. Review [edition differences](../edition-differences.md) for the 2025 floor.

## Two-way shear

For an unreinforced critical perimeter use the average effective depth of the two layers. Evaluate candidate perimeters under §22.6.4.1, including changes in thickness. Section 22.6.4.3 removes the opening shadow when the distance from the column periphery is less than 4h. The [opening example](../examples/slabs/openings.md) gives a geometric check.

Use the reduced perimeter for direct stress Vu/(bo d). Transfer the signed eccentric shear moments to its centroid before calling `vu_extrema`. The x and y arguments denote directions of increasing stress. Resolve physical moments into this convention first. When the product term is nonzero, the two stress gradients are coupled. The implementation evaluates all segment endpoints and reports both signs. Use `vu_max` for the absolute envelope.

For Table 22.6.5.2 compare the governing demand with φvc. Where shear reinforcement is present, the concrete contribution and outer section require different checks.

## Reinforced punching under ACI 318-19

Use the [reinforced shear functions](../../api/codes/aci318_19/two_way_shear.md) for uniform-depth nonprestressed slabs. Let R be the square root of the numerical value of concrete strength in psi, converted as a stress to MPa. The reinforced functions restrict concrete strength to 10,000 psi and design steel stress to 60 ksi. These are implementation limits. Verify the applicable steel specification and permitted design value under §§20.2.2.4, 20.4 and 22.6.3.

For Table 22.6.6.1, multiply R by the lightweight and size factors and by the applicable coefficient. At the column with headed studs use the least of 3, 2 + 4/β and 2 + αs d/bo. Use 2 at the outer section and for stirrups. Retain the size factor throughout. This implementation takes no credit for the optional relief in §22.6.6.2.

At the inner section the required nominal contribution is max(0, vu/φ − vc). Equations (22.6.7.2) and (22.6.8.2) give vs = Av fyt/(bo s). Count only the effective area on one peripheral line. Check vu against both φ(vc + vs) and the separate Table 22.6.6.3 ceiling of 8φR for studs or 6φR for stirrups. A computed steel area cannot resolve a ceiling violation. Check stirrup depth eligibility under §22.6.7.1 and detailing under §8.7.6 independently.

For uniform stud rails, §8.7.7 limits the first offset to d/2 and the parallel gap on the nearest line to 2d. The normal pitch limit changes from 3d/4 to d/2 above 6φR. The minimum height equals the slab thickness less the specified flexural and base rail covers and half the tension bar diameter. The fit check only rules out a rail reaching the opposite slab surface. Confirm head cover, actual clearances, material conformity and placement independently.

At the outer polygon use φvc alone. Recalculate the net shear and signed moments for each section. The envelope construction offsets each straight hull side by d/2. It gives one candidate under §22.6.4.2. Check competing perimeters and thickness transitions independently. Supply opening polygons separately from the slab boundary. Inspect the full rail paths for interference because the geometry function receives only their tips.

The [worked examples](../examples/slabs/stud-rails.md) demonstrate the discrete extent search and an asymmetric section.
