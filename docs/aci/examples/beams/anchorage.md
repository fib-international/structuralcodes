# Beam bars at a support

For the assumed No. 8 bar, the detailed straight development calculation gives 762 mm and a Class B lap requires 990.6 mm. The tabular route gives 1270 mm for straight development. The difference comes from explicit cover and transverse confinement credit in the detailed equation.

## Straight development and overlap

Consider Grade 60 uncoated reinforcement in normalweight concrete with a specified strength of 3600 psi. Assume 38.1 mm clear cover, 76.2 mm clear spacing and two bars on the splitting plane. The transverse steel crossing that plane provides 127 mm² every 200 mm. Assume bottom casting and no reduction for excess steel.

The transverse index is 12.7 mm. The smaller of the cover to bar centre and half the centre spacing is 50.8 mm. The confinement term reaches the 2.5 ceiling. With a 1 in. nominal diameter and a concrete square root of 60 in the inch-pound equation, the detailed development length is (3/40) × 60000 / (60 × 2.5) = 30 in.

~~~python
from math import isclose
from structuralcodes.codes import aci318_19 as aci

bar = aci.BarDevelopment(number=8, grade=60, fc=3600 * aci.PSI_TO_MPA)
index = aci.transverse_index(area=127, spacing=200, count=2)
detail = aci.BondDetail(cover=38.1, clear_spacing=76.2, Ktr=index)
assert isclose(bar.tension(detail), 1270)
assert isclose(bar.tension(detail, method="detailed"), 762)
lap = aci.tension_lap(bar, detail, method="detailed")
assert isclose(lap, 990.6)
assert isclose(aci.noncontact_limit(lap), 152.4)
assert isclose(bar.compression(), 508)
assert isclose(aci.compression_lap(bar), 762)
~~~

The lap assumes the stated cover, spacing and confinement apply throughout the splice, with the correct number of developed bars on the splitting plane. Recalculate them for the actual layout. For the compression case, straight development is governed by 20 bar diameters and overlap by 30. These are separate force cases.

## Alternative terminations in tension

For the same bar, assume separate details terminating in a column core with 76.2 mm side cover and 152.4 mm centre spacing. For the head assume a qualified product providing four times the nominal bar area in net bearing. These inputs give unit location and confinement factors and a concrete factor of 0.84. The hook and head use different reference points.

~~~python
from math import isclose
from structuralcodes.codes import aci318_19 as aci

bar = aci.BarDevelopment(8, 60, 3600 * aci.PSI_TO_MPA)
hook = aci.standard_hook(
    bar, 90, side_cover=76.2, spacing=152.4, inside_core=True, end_cover=75,
)
head = aci.headed_development(
    bar, net_bearing_area=4 * bar.area, clear_cover=60,
    side_cover=76.2, spacing=152.4, qualified=True,
    beam_column_joint=True, inside_core=True,
)
assert isclose(hook.development, 25.4 * 60000 * 0.84 / (55 * 60))
assert isclose(hook.bend_diameter, 152.4)
assert isclose(hook.extension, 304.8)
assert isclose(head, 284.48)
~~~

The hook requires about 388 mm to the outside of the bend. The head requires 284.48 mm to the bearing face. Verify fit, cover to the head, joint reinforcement, applicable member provisions and available length before selecting either detail. See [edition changes](../../edition-differences.md).
