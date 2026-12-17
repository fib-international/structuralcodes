# Flexural benchmarks

For the [slab strip](../examples/slabs/flexure.md), the two bars provide 128π = 402.124 mm². With f′c = 27.58 MPa, fy = 420 MPa and b = 305 mm, ACI 318-19 §22.2 gives

$$
a = \frac{128\pi(420)}{0.85(27.58)(305)} = 23.621\ \mathrm{mm}.
$$

The tension steel yields. The lever arm is 227 − a/2 mm. The nominal moment is 128π × 420 × (227 − a/2) = 36.344 kN m. With φ = 0.90 the resistance is 32.709 kN m.

The cross-check in `tests/test_aci318_25/test_one_way_slab_example.py` runs both editions. It compares the public Marin bending-strength calculation and the dedicated ACI solver against the same area. The Marin path must reach −0.003 top strain with less than 0.01 N axial imbalance.

The separate `test_reinforcement_extremes` test in `tests/test_aci318_19/test_section.py` exercises light reinforcement and nonyielding tension steel. The latter case cannot use the yielded-steel shortcut.
