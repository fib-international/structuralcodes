# Bar development and anchorage

The [2019 detailing API](../../api/codes/aci318_19/development.md) calculates required development and splice lengths for single cast-in deformed bars. It does not qualify a connection. Check critical sections, termination locations, reinforcement continuity and available space separately.

## Inputs and units

Select a US bar number from 3 through 11, 14 or 18, and a US grade designation of 40, 60, 80 or 100. Grade 60 uses 60,000 psi in the empirical equations. Do not pass an MPa strength as a grade. Concrete strength is in MPa, dimensions in mm and areas in mm². Select eligible bar materials for the particular member under Chapter 20.

Section 25.4.1 limits the concrete square root to 100 in the inch-pound equations. Development receives no strength reduction factor. The implementation uses full yield development throughout and takes no optional reduction under §25.4.10.

## Straight bars

Table 25.4.2.3 accounts for bar size in its coefficients. The detailed method instead uses the size factor under Table 25.4.2.5. Both account for grade, casting position, coating and lightweight concrete. The product of coating and casting factors is limited to 1.7. For horizontal bars set top_cast when the depth of fresh concrete below exceeds 304.8 mm.

For Eq. (25.4.2.4a) use the governing distance from bar centre to a surface or half centre spacing. The implementation adds half a diameter to clear cover and half a diameter to half the clear spacing. Use equivalent governing inputs only where this geometry represents the splitting plane. Ktr requires the effective transverse area, spacing and number of bars on that plane. Grades 80 and 100 at centre spacing under 152.4 mm require at least half a bar diameter of Ktr under §§25.4.2.2 and 25.5.1.5. Check actual spacing and confinement of splice groups separately.

Straight compression uses §25.4.9. The optional 0.75 factor requires qualifying reinforcement under Table 25.4.9.3. The minimum is 203.2 mm. Hooks and heads provide no development credit in compression.

## Hooks and heads

The hook calculation combines Table 25.3.1 dimensions with §25.4.3. Development to the outside of the bend, inside bend diameter and straight extension are distinct. At a discontinuous end supply the top or bottom cover as end_cover to activate §25.4.3.4. Omitting it assumes that condition does not apply. Count only qualifying confinement after checking orientation, extent and spacing.

Headed bars require confirmation of §20.2.1.6, normalweight concrete and the size, bearing, cover and spacing checks of §25.4.4.1. Measure development to the bearing face. Check the head itself for concrete cover and clearances. Tie credit requires qualifying parallel reinforcement in a beam-column joint. Independently verify §25.4.4.6 for negative moment bars ending at a joint.

## Lap splices

Class B is the default. Claim Class A under Table 25.5.2.1 only after confirming that provided steel is at least twice required throughout the lap, at most half is spliced within the required length and member rules permit it. Apply the class factor before the 304.8 mm minimum. For different sizes compare the larger bar development with the smaller bar lap. Use matching grades and concrete. The noncontact spacing limit applies to transverse centre spacing in flexural members. Check contact groups and adjacent bars against §25.2.

Compression laps follow §25.5.5. The length increases by one third below 3000 psi. Above Grade 80 the implementation conservatively includes a Class B tension check. Only a compression splice to No. 11 or smaller admits a No. 14 or No. 18 bar. No column-specific reduction is taken.

The [worked example](../examples/beams/anchorage.md) and tests cover the size breaks, strength and confinement limits, hook and head eligibility, splice class boundaries and unequal bars. Bundles, shotcrete, welded wire, special seismic details, mechanical splices, post-installed bars and Chapter 17 anchors require separate review.
