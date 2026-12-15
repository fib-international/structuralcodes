# Material properties and units

Use MPa, mm, mm², N and N mm in both ACI packages. Convert a moment from kN m to N mm by multiplying by 10⁶. Keep full precision through the strength comparison.

## Empirical coefficients

The inch-pound editions of ACI 318-19 and ACI 318-25 provide the coefficient basis. For a term k√f′c expressed in psi, divide the specified MPa strength by `PSI_TO_MPA`, take the square root, apply k and convert the result back to MPa. Multiplying the resulting stress by an area in mm² gives N. Using the inch-pound coefficient directly on an MPa strength overstates that term.

For §19.2.2.1(a), `Ec` uses concrete density converted from kg/m³ to lb/ft³ and the 90 to 160 lb/ft³ range. The default is 2320 kg/m³. The §19.2.3.1 modulus of rupture uses the concrete lightweight factor λ. Keep it separate from the shear size factor λs.

## Reinforcement

The grade lookup uses rounded MPa designations. For an inch-pound benchmark, specify the original stress multiplied by `PSI_TO_MPA`. For example, 60 ksi converts to about 413.69 MPa, whereas the grade lookup gives 420 MPa. Record the basis before comparing yield strain or tension control. Check application-specific limits in §20.2.2.4.

See [2019 concrete](../../api/codes/aci318_19/material_concrete.md) and [2019 reinforcement](../../api/codes/aci318_19/material_reinforcement.md).
