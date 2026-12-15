# Architecture and interfaces

The public entry points are [ACI 318-19](../api/codes/aci318_19/index.md), [ACI 318-25](../api/codes/aci318_25/index.md) and [ACISection](../api/sections/aci.md). Member guides assemble the checks by engineering task. Python modules group the equations by topic, following the existing Eurocode packages.

## Where to make a change

| Responsibility | Implementation | Contract |
| --- | --- | --- |
| Common code provisions | `structuralcodes/codes/aci318_19/` | Functions accept SI values and expose nominal strengths unless specifically identified as a design check. |
| Edition changes | `structuralcodes/codes/aci318_25/` | Reuse matching 2019 functions. Keep changed limits in the 2025 package and add a test that distinguishes the two editions. |
| Material factories | `structuralcodes/materials/concrete/` and `reinforcement/` | The selected material edition supplies properties and constitutive law parameters. Strengths remain unreduced. |
| Section response | `structuralcodes/sections/_aci.py` | Clip the section, integrate concrete and steel, solve nominal equilibrium, then apply edition-specific limits. |
| Gross elastic properties | `Material.gross_modulus` and `BeamSection` | Default materials use the tangent at zero. ACI concrete supplies Ec independently of the stress block. |

Direct construction of `ACISection` defaults to 2019. The library's general material factory still requires a design code. `ACISection.from_geometry` infers the edition from one ACI concrete surface and checks that its point bars match. It rejects mixed steel properties and initial strains or stresses.

Keep worked examples and test inputs synthetic. A code revision should update the register, its engineering basis and a reproducible check in the same change.
