# Tied column at a prescribed neutral axis

Compare the two editions at the same nominal point on a 400 mm square tied section. Use 4000 psi concrete, 60 ksi reinforcement and Es = 29,000 ksi. Each 1600 mm² layer is represented by four equal bars. The compression block fully covers the top layer at c = 140 mm.

~~~python
from math import isclose
from shapely.geometry import box
from structuralcodes.codes import aci318_19 as aci
from structuralcodes.sections import ACISection

psi = aci.PSI_TO_MPA
bars = [(x, y, 400) for x in (50, 150, 250, 350) for y in (40, 360)]
for edition, expected in [("318-19", 0.87044335), ("318-25", 0.76938731)]:
    column = ACISection(
        box(0, 0, 400, 400), bars, fc=4000 * psi, fy=60000 * psi,
        Es=29e6 * psi, edition=edition
    )
    point = column.at_depth(140)
    assert isclose(point.Pn / 1000, 1078.34, abs_tol=0.01)
    assert isclose(point.phi, expected, abs_tol=1e-7)
    assert isclose(column.solve(point.Pn).c, 140)
~~~

The [axial limit](../../theory/strength-reduction.md) reduces the 2025 result. A single interaction point does not establish member capacity. Check slenderness and second-order effects separately.
