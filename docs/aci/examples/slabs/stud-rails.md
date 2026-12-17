# Headed studs at an interior column

Six lines at 100 mm pitch are the first layout to satisfy the calculated strength and spacing checks for this example. The outer perimeter controls. The calculation assumes perpendicular assemblies, a uniform slab and concentric factored shear of 680 kN on both sections. No distributed load acts between the sections.

The column is 400 mm square. Each face has two rails aligned with its ends. Each line contributes eight effective 12.7 mm shanks. Use normalweight concrete with a specified strength of 3600 psi and a design stud yield strength of 400 MPa. The assumed effective depth of 200 mm averages the two directions.

~~~python
from math import pi, isclose
from structuralcodes.codes import aci318_19 as aci

fc = 3600 * aci.PSI_TO_MPA
d, force = 200, 680_000
inner = aci.critical_section_rectangular(400, 400, d)
vu = aci.vu_max(force, inner, d)
plain = aci.vc_two_way(fc, d, inner.length, 1, 40)
assert vu > 0.75 * plain

start = aci.StudRail(
    av=8 * pi * 12.7**2 / 4, fyt=400, first=100, spacing=100,
    lines=2, parallel_gap=400, height=195,
)

def evaluate(rail):
    reach = 200 + rail.extent
    tips = [(i*x, j*y) for i in (-1, 1) for j in (-1, 1)
            for x, y in [(reach, 200), (200, reach)]]
    section = aci.outer_critical_section(400, 400, d, tips)
    return aci.check_stud_rails(
        rail, vu=vu, vu_outer=aci.vu_max(force, section, d),
        fc=fc, d=d, bo=inner.length, beta=1, alpha_s=40,
        h=250, flexural_cover=25, rail_cover=25, bar_diameter=20,
    )

assert aci.required_stud_rail(start, 5, evaluate) is None
rail, check = aci.required_stud_rail(start, 8, evaluate)
assert rail.extent == 600 and not check.violations
assert isclose(check.outer_ratio, 0.96859547, rel_tol=1e-7)
assert isclose(check.inner_capacity, 2.19756, rel_tol=1e-5)
~~~

## Hand check

The 2400 mm inner perimeter gives 1.417 MPa demand against 1.241 MPa unreinforced design resistance. With studs, nominal concrete resistance falls to 180 psi. The required steel area per line is 389 mm². The supplied 1013 mm² gives a reduced combined resistance of 2.198 MPa, below the 2.482 MPa ceiling.

For a face projection L in mm, the hull has four 400 mm sides and four diagonals of length √2 L. Offsetting its eight sides by 100 mm adds 1600 tan(π/8) mm to the perimeter. The reduced outer resistance is 90 psi or 0.621 MPa.

| Projection (mm) | Outer perimeter (mm) | Demand / resistance |
| ---: | ---: | ---: |
| 500 | 5091 | 1.076 |
| 600 | 5657 | 0.969 |

The assumed covers and tension bar diameter give a minimum assembly height of 190 mm. Check head clearance, actual cover, anchorage and available placement space separately. The example does not qualify a product or establish compliance of the whole connection.

## Corner with an opening

This second example checks a geometric reduction and load reversal. The supplied moments in N mm are already the shear-transferred components about the effective section centroid. The opening removes 100 mm from the positive x face. Zero net shear isolates the reversal.

~~~python
from math import isclose
from shapely.geometry import box
from structuralcodes.codes import aci318_19 as aci

tips = [(400, -200), (400, 200), (200, 400), (-200, 400)]
slab = box(-225, -225, 1000, 1000)
full = aci.outer_critical_section(400, 400, 200, tips, slab=slab)
cut = aci.outer_critical_section(
    400, 400, 200, tips, slab=slab, h=250,
    openings=[box(600, -60, 700, 60)],
)
assert isclose(full.length - cut.length, 100)
forward = aci.vu_max(0, cut, 200, 3e6, 1e6)
reverse = aci.vu_max(0, cut, 200, -3e6, -1e6)
assert isclose(forward, reverse)
~~~

For nonzero shear, recompute eccentricity at each centroid and evaluate both signs explicitly. See the [equations and assumptions](../../theory/shear.md).
