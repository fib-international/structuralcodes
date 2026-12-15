# Punching shear benchmarks

The [opening example](../examples/slabs/openings.md) checks both length and centroid. The tests in `tests/test_aci318_19/test_critical_section.py` also cover an opening exactly 4h from the column, multiple openings and free edges.

## Corner reversal

Use a 400 mm square column flush with the negative x and y edges and d = 200 mm. With zero vertical reaction and +100 kN m transferred in the x direction, the effective perimeter has two 500 mm sides. Its centroid is (175, 175) mm from the column centre.

The model gives Jx = Jy = 5.54167 × 10⁹ mm⁴ and Jxy = −3.125 × 10⁹ mm⁴. Solving the coupled equations gives x and y gradients of approximately 0.026459 and 0.014921 MPa/mm. Relative to the centroid, the inner corner is (125, 125) mm and the governing free end is (−375, 125) mm.

The respective stresses are +5.172 and −8.057 MPa. Reversing the moment switches the signs while the envelope remains 8.057 MPa. This synthetic case tests sign handling in `test_signed_envelope`. It does not establish the applicability of the coupled model to every slab configuration.

## Reinforced sections

Run the following tests in the 2019 suite.

| Test module | Independent check |
| --- | --- |
| test_punching.py | Hand values in psi for both systems, the controlling coefficient, lightweight concrete, size effect and factored ceilings. |
| test_outer_section.py | Closed-form octagon length, edge and corner truncation, unequal tips, overlapping opening shadows, physical voids beyond 4h and reversal. |
| test_stud_rails.py | Area on a single line, spacing transition, height, excess demand and bounded search with a nonmonotonic outer check. |

The [interior example](../examples/slabs/stud-rails.md) compares two consecutive line counts against an analytical perimeter. The corner example isolates reversal after an opening shifts the centroid. Neither example verifies construction tolerances, product qualification or minimum perimeter selection for arbitrary footprints.
