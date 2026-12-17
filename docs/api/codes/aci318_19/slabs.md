# Slabs

## One-way slabs

See [deflection of a slab strip](../../../aci/examples/slabs/deflection.md) for a calculated serviceability check.

Check [thickness, spacing and shear section location](one_way_slab.md), [flexure](flexure.md) and [one-way shear](shear.md). The offset from the support requires all three conditions in Section 7.4.3.2. Use the service stress for the crack-control spacing check.

## Openings and free edges

Use [critical_section_rectangular](aci19-critical-section) with opening polygons in the column-centred frame and the overall thickness h. Section 22.6.4.3 applies the opening reduction inside 4h. Evaluate the applicable candidate perimeters and check the minimum perimeter under Section 22.6.4.1.

## Punching shear

For [slabs without shear reinforcement](aci19-members-without-shear-reinforcement), d is the mean of the effective depths in the two directions. The example checks an interior column under concentric shear. It reports demand and reduced resistance in MPa.

```python
from structuralcodes.codes import aci318_19 as aci

d = 250.0
section = aci.critical_section_rectangular(400, 400, d)
vc = aci.vc_two_way(30, d, section.length, 1, aci.alpha_s("interior"))
demand = aci.vu_max(500_000, section, d)
resistance = aci.phi_shear() * vc
```

## Headed studs

Use the [worked example](../../../aci/examples/slabs/stud-rails.md) to check the inner section, obtain the effective steel area required on each line and search uniform layouts against the outer section. See the [reinforced shear API](aci19-reinforced).

## Moment transfer

Transfer signed moments to the reduced perimeter centroid once. Supply the shear-transferred portions in the span directions. [Moment transfer](aci19-moment-transfer) returns the signed extremes with locations through `vu_extrema` and the larger absolute value through `vu_max`. The product term for an asymmetric perimeter extends the commentary model.

The functions do not design drop panels, downstand or edge beams, or shear reinforcement. A change in thickness can require an additional perimeter.
