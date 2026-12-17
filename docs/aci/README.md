# ACI 318 engineering guide

Start with **ACI 318-19** for new examples and regression cases. Select the edition required for the project before using any results. The library covers selected nonprestressed section and member checks. The [implementation register](implementation-status.md) identifies the limits of each check.

## Find a calculation

| Member | ACI 318-19 workflow | ACI 318-25 reference |
| --- | --- | --- |
| Slabs | [One-way design, openings and punching](../api/codes/aci318_19/slabs.md) | [Slabs](../api/codes/aci318_25/slabs.md) |
| Beams | [Flexure and shear](../api/codes/aci318_19/beams.md) | [Beams](../api/codes/aci318_25/beams.md) |
| Columns | [Axial force and moment](../api/codes/aci318_19/columns.md) | [Columns](../api/codes/aci318_25/columns.md) |

For a first calculation, run the [slab strip example](examples/slabs/flexure.md). For existing geometry, see [ACISection](../api/sections/aci.md). Before switching editions, review the [size-effect equation and axial limit](edition-differences.md).

:::{toctree}
:maxdepth: 1
:caption: Implementation

implementation-status
architecture
edition-differences
engineering-decisions
roadmap
upstream-compatibility
:::

:::{toctree}
:maxdepth: 1
:caption: Engineering basis

theory/material-properties
theory/constitutive-laws
theory/sectional-analysis
theory/strength-reduction
theory/shear
theory/serviceability
theory/development
:::

:::{toctree}
:maxdepth: 1
:caption: Worked examples

examples/slabs/flexure
examples/slabs/openings
examples/slabs/stud-rails
examples/slabs/deflection
examples/beams/shear
examples/beams/anchorage
examples/columns/interaction
:::

:::{toctree}
:maxdepth: 1
:caption: Verification

verification/methodology
verification/benchmarks
verification/flexure
verification/columns
verification/punching-shear
:::
