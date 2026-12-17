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

## Reinforcing bar development and lap splices

The [bar detailing functions](../api/codes/aci318_19/development.md) implement ACI 318-19. The following comparison covers the reviewed inch-pound printings.

| Provision | Effect of ACI CODE-318-25 |
| --- | --- |
| §§25.4.1 and 25.4.2 | Straight tension equations and principal factors remain. Check new post-installed bar qualification and development of transverse reinforcement across splitting planes. |
| §25.4.3 | The hook expression changes from diameter to the 1.5 power with divisor 55 to a linear diameter term with divisor 50. Size, cover and confinement rules change. The two minima remain. |
| §25.4.4 | The headed bar divisor changes from 75 to 90. Grades 80 and 100 need net bearing of at least six bar areas. The parallel tie factor changes, including an eight-diameter spacing threshold. |
| §§25.4.9 and 25.4.10 | Basic compression equations remain. Check eligibility for reduced straight embedment separately. |
| §25.4.11 | A new group breakout check applies to tension bars terminating in an anchorage region, with specified joint exceptions. Individual development length alone cannot establish compliance. |
| §§25.5.1, 25.5.2 and 25.5.5 | Principal lap multipliers, size limits and unequal-size comparisons remain. Review member restrictions independently. Mechanical splices have separate revised provisions. |

See the [STRUCTURE technical review](https://www.structuremag.org/article/aci-318-25-changes-to-anchorage-and-reinforcing-bar-provisions/) for the relationship between group breakout and anchorage. Use the adopted code and current errata for design.
