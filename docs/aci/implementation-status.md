# Implementation register

Each row describes an available calculation under ACI 318-19 and the corresponding ACI 318-25 behaviour. **Partial** means the function requires additional checks before use in member design. **Planned** identifies an absent capability. The register covers the ACI packages on this branch.

| Provision and status | ACI 318-19 implementation | ACI 318-25 difference | Regression evidence and limits |
| --- | --- | --- | --- |
| 19.2, partial | [Ec, fr and lightweight factor](../api/codes/aci318_19/material_concrete.md) | Shared expressions | `test_concrete_material_properties.py`. Density range and aggregate categories only. |
| 20.2, partial | [Reinforcement](../api/codes/aci318_19/material_reinforcement.md) | Shared grade lookup | `test_reinforcement_material_properties.py`. Verify permitted grade and application independently. |
| 21.2, partial | [Strain-dependent φ](../api/codes/aci318_19/strength_reduction.md) | Additional §21.2.2.3 ceiling | [Column checks](verification/columns.md). Confinement category supplied by caller. |
| 22.2 to 22.4, partial | [Nominal section resistance](../api/sections/aci.md) | Same nominal mechanics | `test_section.py`. One compression direction and one steel grade. |
| 7.3 to 7.7, partial | [One-way slabs](../api/codes/aci318_19/one_way_slab.md) | Shared helpers | `test_one_way_slab.py`. Requires support and service stress inputs. |
| 9.6 and 22.3, partial | [Rectangular flexure](../api/codes/aci318_19/flexure.md) | Shared helpers | [Flexure checks](verification/flexure.md). Check flange conditions separately. |
| 9.6.3 and 22.5, partial | [Beam shear](../api/codes/aci318_19/shear.md) | Optional concrete floor and selectable size equation | `test_shear.py` and `test_editions.py`. Check exception eligibility first. |
| 8.4.4 and 22.6.4 to 22.6.5, partial | [Rectangular perimeters and moment transfer](../api/codes/aci318_19/two_way_shear.md) | Selectable size equation | [Punching checks](verification/punching-shear.md). Caller selects the minimum applicable perimeter. |
| 8.7.7 and 22.6.6 to 22.6.8, partial | [Headed studs, outer perimeter and stirrup stresses](examples/slabs/stud-rails.md) | Matching tables, size effect under review. API available for 2019 only. | Uniform stud strength and spacing, candidate outer sections. Verify anchorage, fit, stirrup detailing and changes in thickness separately. |
| 24.2, partial | [Cracked section and one-way deflection](examples/slabs/deflection.md) | Cantilever limit length differs. | Analytical tests cover positive and negative bending. Excludes two-way, staged and prestressed response. |
| 25.3 to 25.5, partial | [Straight bars, hooks, heads and laps](examples/beams/anchorage.md) | Hook and head equations differ. New group breakout provisions. | Individual cast-in deformed bars. Verify actual fit, member restrictions and product eligibility separately. |

Tests are under `tests/test_aci318_19/` and `tests/test_aci318_25/`. Several shared-equation tests still live in the 2025 suite. Run both. See the [benchmark record](verification/benchmarks.md) for the tested revision and the [roadmap](roadmap.md) for the next checks.
