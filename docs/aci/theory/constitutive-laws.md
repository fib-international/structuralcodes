# Constitutive laws and stiffness

Choose the material response to suit the calculation. The following distinctions apply to the nonprestressed checks in ACI 318-19 and ACI 318-25.

| Calculation | Model | Limitation |
| --- | --- | --- |
| Gross elastic stiffness | Ec from §19.2.2.1 or an explicit modulus | A gross surface plus point bars in BeamSection uses additive areas. Cracking and sustained-load effects require additional analysis. |
| Nominal strength | Equivalent rectangular block from §22.2.2.4 | The block depth relation assumes 0.003 extreme compression strain. Its zero tangent cannot represent uncracked stiffness. |
| Steel at nominal strength | Elastic response capped at ±fy under §20.2.2.1 | Steel stress follows the bar-centre strain. The dedicated solver assumes development and one grade. |
| Curvature history | A continuous response law appropriate to the material | A strength block cannot supply a physical load history. Independently establish the suitability of any alternative concrete law. |

A cracked tension zone carries zero concrete tensile stress and may develop tensile strain. Treating zero stress as a zero strain limit can make an unloaded state appear to satisfy equilibrium. The [slab regression](../verification/flexure.md) checks both the extreme strain and the resultant.
