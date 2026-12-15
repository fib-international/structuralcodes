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
