# ACI section strength

`ACISection` uses ACI 318-19 unless the caller specifies `edition="318-25"`. The selection is independent of the global material factory setting. See the [2019](../codes/aci318_19/index.md) and [2025](../codes/aci318_25/index.md) member guides.

For an existing compound geometry, use `ACISection.from_geometry(geometry)`. The concrete and all point bars must use the same ACI edition. The constructor reads specified strengths and steel modulus independently of the selected analysis laws.

For each neutral-axis depth c, the calculation clips the gross polygon at a depth of β₁c from its highest point. It applies 0.85 f′c on the compressed concrete. A circular segment correction removes the area and first moment of each bar within the block. The steel strain at depth d is 0.003(d/c − 1), positive in tension. Steel stress is limited to ±fy. The solver brackets the requested nominal axial force and checks the final force residual.

```python
from math import pi
from shapely.geometry import box
from structuralcodes.sections import ACISection

bars = [(100, 27, 64 * pi), (205, 27, 64 * pi)]
strip = ACISection(box(0, 0, 305, 254), bars, fc=27.58, fy=420)
point = strip.solve()
assert abs(point.Pn) < 0.01
assert abs(point.Mx / 1e6 - 36.3438) < 0.0001
```

The example gives nominal moment in N mm and converts it to kN m. The solver fixes the compression direction. For unsymmetric reinforcement the moment about the second axis can be nonzero. To examine a different direction, rotate both the polygon and bar coordinates and transform the moments back to the original axes. This is not a solver for a prescribed biaxial load vector.

For Section 21.2.2.3 of ACI 318-25, the solver calculates balanced nominal compression using the extreme tension bar and fy/Es. The axial cap follows Table 22.4.2.1 for qualifying tied or spiral columns. Pure axial strength is available through `Po`. A finite neutral axis may not attain that value.

Use elastic materials for service calculations. The Whitney law is limited to the nominal compression profile. Its tangent is zero. ACI concrete supplies Ec separately for gross stiffness in BeamSection. A gross surface with point steel in BeamSection uses additive areas. The section strength calculation handles displaced concrete independently.

```{eval-rst}
.. autoclass:: structuralcodes.sections.ACISection
   :members:

.. autoclass:: structuralcodes.sections.ACIServiceProperties
   :members:

.. autoclass:: structuralcodes.sections.ACIStrength
   :members:
```
