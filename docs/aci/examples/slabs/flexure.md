# Slab strip at nominal strength

A 305 mm wide strip with two 16 mm bars gives 36.344 kN m nominal resistance. This example checks the flexural resultant under ACI 318-19 Sections 22.2 and 22.3. It assumes a 254 mm overall depth, 227 mm effective depth, 27.58 MPa concrete and 420 MPa steel.

~~~python
from math import isclose, pi
from shapely.geometry import box
from structuralcodes.codes import aci318_19 as aci
from structuralcodes.sections import ACISection

bars = [(100, 27, 64 * pi), (205, 27, 64 * pi)]
section = ACISection(box(0, 0, 305, 254), bars, fc=27.58, fy=420)
point = section.solve()
closed = aci.Mn_singly_reinforced(128 * pi, 420, 27.58, 305, 227)
assert point.edition == "318-19"
assert abs(point.Pn) < 0.01
assert isclose(point.Mx, closed, rel_tol=1e-9)
assert aci.As_max_check(point.eps_t, 420)
assert isclose(point.design[1] / 1e6, 32.7094, abs_tol=0.0001)
~~~

The reduced moment is 32.709 kN m. Check minimum reinforcement, cover, spacing, development and serviceability separately. See the [numerical derivation](../../verification/flexure.md).
