# Beams

For cracked inertia, continuous-span averaging and time-dependent deflection, see [serviceability](serviceability.md).

For straight bars, hooks, heads and lap splices see the [anchorage example](../../../aci/examples/beams/anchorage.md).

## Flexure

Use [rectangular flexure](flexure.md) for the stated layer assumptions. The minimum beam reinforcement function assumes a rectangular section. For a statically determinate beam with a tension flange, Section 9.6.1.2 requires the smaller of flange width and twice the web width. Check the exception in Section 9.6.1.3 separately.

Use [section strength](../../sections/aci.md) for elastic compression reinforcement, irregular polygons or individual bars. Check tension control and reinforcement limits before accepting the member.

## Shear

Use [one-way shear](shear.md) with the actual longitudinal reinforcement ratio. Check minimum web reinforcement before selecting the reinforced branch. The functions assume the caller has checked permitted steel grades for the application.
