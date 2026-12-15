# Columns

## Axial load and flexure

Use [section strength](../../sections/aci.md) for a short, nonprestressed section with developed bars. Select the edition explicitly when comparing results. The example evaluates one point for a tied column at a nominal compressive load of 1 MN.

```python
from shapely.geometry import box
from structuralcodes.sections import ACISection

bars = [(x, y, 500) for x in (50, 350) for y in (50, 350)]
column = ACISection(box(0, 0, 400, 400), bars, fc=30, fy=420, edition="318-19")
point = column.solve(Pn=1_000_000)
design_axial, design_mx, design_my = point.design
```

The requested force is nominal. Compare a factored demand to a reduced interaction curve at the same **design** axial force. The [strength reduction factors](strength_reduction.md) apply once. Slenderness, second-order effects and confinement qualification require separate checks.
