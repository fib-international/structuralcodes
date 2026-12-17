# Slab opening beside an interior column

An opening centred on the positive x axis reduces the 2400 mm perimeter to 2250 mm. Under ACI 318-19 §22.6.4.3, the opening starts 200 mm from a 400 mm square column. This is less than four times the 250 mm slab depth. At x = 300 mm the rays through (400, ±100) remove 150 mm.

~~~python
from math import isclose
from shapely.geometry import box
from structuralcodes.codes import aci318_19 as aci

opening = box(400, -100, 500, 100)
perimeter = aci.critical_section_rectangular(
    400, 400, 200, openings=[opening], h=250
)
assert isclose(perimeter.length, 2250)
x, y = aci.critical_section_centroid(perimeter)
assert isclose(x, -20) and abs(y) < 1e-8
~~~

The centroid shifts 20 mm away from the opening. Include that shift when resolving loads. This calculation considers one candidate perimeter. See [slab checks](../../../api/codes/aci318_19/slabs.md) for the selection limits.
