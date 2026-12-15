(api-aci318_25)=
# ACI 318-25

Review the [edition differences](../../../aci/edition-differences.md) before adapting examples from the [ACI engineering guide](../../../aci/README.md).

Choose a member below or browse the equations by topic. Use MPa, mm, N and N mm. The empirical equations use inch-pound coefficients internally.

The 2025 package adds the optional one-way shear lower bound and the combined axial and bending limit on the strength reduction factor. Shared functions link to their 2019 implementations.

**Size effect.** The default follows the 2019 radical pending clarification of the supplied 2025 printing. Pass `size_effect="318-25-printed"` to `lambda_s`, `Vc_detailed` or `vc_two_way` to omit the radical. At 762 mm effective depth, the default gives 0.7071 against 0.5000 as printed. Record the selected basis. The optional one-way floor is a separate decision.

:::{toctree}
:caption: By member

Slabs <slabs>
Beams <beams>
Columns <columns>
:::

:::{toctree}
:caption: By topic

Material properties for concrete <material_concrete>
Material properties for reinforcement steel <material_reinforcement>
Strength reduction factors <strength_reduction>
Flexural strength <flexure>
One-way shear strength <shear>
Two-way shear strength <two_way_shear>
One-way slab design rules <one_way_slab>
:::
