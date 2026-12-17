# Verification method

Use ACI 318-19 as the baseline. For each rule, identify the edition, clause, units, input assumptions and exclusions. Derive at least one numerical target independently of the production function. Add an eligibility boundary and a case that should fail. For a shared rule, run the same physical inputs through both packages.

## Section checks

Compare the force residual, neutral-axis position, strain regime, moment reference point and reduction factor. Agreement in moment alone can conceal a yield-state comparison or a sign error. Compare like quantities before rounding. The dedicated solver uses compression-positive axial force. The generic section calculator uses its own axes and sign convention.

## Shear checks

Use the printed inch-pound expression before converting to SI. Exercise each branch, including net axial tension, minimum reinforcement eligibility, openings at the cutoff distance and reverse moment. For an asymmetric perimeter check both signs, the centroid and the moment equilibrium.

## Reproduce the regression suite

Run from the repository root with the project dependencies and pytest installed.

~~~sh
python -m pytest -q tests/test_aci318_19 tests/test_aci318_25
python -m pytest -q
~~~

The [benchmark record](benchmarks.md) distinguishes the public tests from development comparisons with an independent calculation. Neither constitutes an engineering design check for a particular structure.
