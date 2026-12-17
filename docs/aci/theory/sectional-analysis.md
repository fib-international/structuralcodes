# Section equilibrium

The [section API](../../api/sections/aci.md) solves one orientation of a nonprestressed section. The following conventions apply to the ACI 318-19 and ACI 318-25 calculations under Sections 22.2 to 22.4.

Measure depth from the top of the polygon. At a trial neutral-axis depth c, the compression block extends to the lesser of β₁c and the section height. Table 22.2.2.4.3 gives β₁ = 0.85 through 4000 psi, reducing by 0.05 per 1000 psi to 0.65 at 8000 psi. Enforce the applicable minimum concrete strength separately.

For a bar at depth d, tensile strain is 0.003(d/c − 1). With compression positive for forces, use steel stress clamped to ±fy after multiplying this strain by −Es. The nominal compression force is

$$
P_n = 0.85 f'_c (A_b - \sum_i A_{i,b}) + \sum_i A_i f_{s,i}.
$$

Here $A_b$ is gross block area, $A_i$ is bar area and $A_{i,b}$ is the area of the bar within the block. Use the actual first moment of the displaced circular segment. Removing a whole bar at its centre would introduce a jump during root finding.

The solver brackets and solves the nominal axial residual. Report both centroidal moments. Positive compression at positive y increases Mx, while positive compression at positive x decreases My. Zero axial force does not imply zero transverse moment for an unsymmetric layout. For another compression direction rotate the entire section and transform the result back.
