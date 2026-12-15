# Strength reduction and axial limits

Use unreduced material strengths in the nominal equilibrium calculation. Apply φ once to the resulting actions. The [column example](../examples/columns/interaction.md) shows how the same nominal state can produce different design values.

Under Table 21.2.2 in both editions, the implementation uses εty = fy/Es. The compression-controlled value φcc is 0.65 for the default category and 0.75 for qualifying spirals. Interpolate linearly from φcc at εty to 0.90 at εty + 0.003. Check confinement qualification independently.

## Additional ACI 318-25 limit

Section 21.2.2.3 limits the strain-based result between $P_0^* = 0.1 f'_c A_g$ and the balanced nominal force $P_{n,bal}$ when the latter is greater. Within that interval take the smaller of the table value and

$$
0.90 - (0.90 - \phi_{cc})\frac{P_n - P_0^*}{P_{n,bal}-P_0^*}.
$$

The standalone 2025 function needs `Pn`, `Pn_bal` and `fcAg` for this check. The section solver calculates these inputs. For ACI 318-19 use the strain table without this interpolation limit.

## Axial ceiling

For a tied column use 0.80Po and for a qualifying spiral column use 0.85Po under Table 22.4.2.1. The solver reports the nominal ceiling separately. The `design` tuple reduces the capped axial force and both moments. Solve at nominal force before constructing the design interaction curve. Compare factored actions at matching design axial load.
