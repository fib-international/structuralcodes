# Edition differences

Select the required package explicitly. The common notation uses N, mm and MPa. The edition comparison below applies to the implemented checks only.

| Check | ACI 318-19 | ACI 318-25 |
| --- | --- | --- |
| Nominal rectangular compression block | `0.85 fc` over `β₁ c` | Same |
| Combined axial force and bending | Table 21.2.2 | Additional §21.2.2.3 upper limit on φ |
| One-way shear, §22.5.5.1.1 | Upper bound only | Optional floor for eligible members, enabled by default |
| Size effect, Eq. (22.5.5.1.3) | Square root | The supplied printing omits the radical. The package keeps the 2019 expression by default pending clarification. |

## Quantify the size-effect choice

For d in inches, let r = 2/(1 + d/10). The 2019 expression is min(1, √r). The supplied 2025 printing gives min(1, r). At 762 mm (30 in.), the factors are 0.7071 and 0.5000. Where the term governs, the radical gives 41.4% more resistance. The effect on one-way shear can differ because of the floor and axial load.

In the 2025 package, pass `size_effect="318-25-printed"` to `lambda_s`, `Vc_detailed` or `vc_two_way` to evaluate the printed expression. The flag changes only the size equation. For 2019 calculations use the 2019 package directly.

Use `apply_lower_bound=False` in the 2025 detailed shear calculation where Sections 18.6.5.2 or 18.7.6.2.1 apply. Net axial tension already disables the floor. Record the selected edition, equation and floor eligibility with each comparison.

## Reinforced two-way shear

The reviewed ACI 318-19 and ACI CODE-318-25 printings agree on the following provisions for nonprestressed slabs.

| Provisions | Comparison |
| --- | --- |
| §8.7.7 and Table 8.7.7.1.2 | Same assembly height rule, first offset, pitch transition and parallel spacing. |
| §20.4.1 and §§22.6.2 to 22.6.4 | Same ASTM A1044 reference, mean depth, material limit references, polygon offset and opening cutoff. |
| Tables 22.6.6.1 and 22.6.6.3 | Same concrete coefficients and separate limits for studs and stirrups. |
| §§22.6.6.2, 22.6.7 and 22.6.8 | Same conditional size-effect exception, stirrup depth conditions and steel contribution equations. |

The size factor in Table 22.6.6.1 depends on the disputed printing of Eq. (22.5.5.1.3). The [reinforced workflow](examples/slabs/stud-rails.md) is exposed only in the 2019 package. Do not use these results as a 2025 compliance check.

## Serviceability

The supplied inch-pound printings of ACI 318-19 and ACI CODE-318-25 agree on the nonprestressed effective inertia rules in §§24.2.3.5 to 24.2.3.7 and the additional sustained deflection calculation in §24.2.4.1. Both use the gross concrete section for cracking. The elastic section properties are available with either edition.

Chapter 2 defines cantilever length by its clear projection. Table 24.2.2 in the reviewed 2025 printing adds a footnote doubling that length for the limit comparison only. For a 1500 mm projection and the sensitive attachment criterion the 2019 helper gives 3.125 mm. The 2025 table gives 6.25 mm. Use the actual 1500 mm in the elastic calculation in both cases. The [member functions](../api/codes/aci318_19/serviceability.md) implement 2019.

Check [ACI document errata](https://www.concrete.org/publications/documenterrata.aspx) for the adopted printing. The full correction files required sign-in and were not verified for this comparison.
