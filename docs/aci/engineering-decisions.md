# Engineering decisions

## Edition selection

ACI 318-19 is the reference implementation for new checks and examples. Compare the corresponding 2025 provision before sharing a function. A changed constant, limit, applicability condition or safety factor requires an edition-specific test.

## Nominal strength and stiffness

ACI 318-19 and ACI 318-25 Sections 22.2 and 22.4 use a compression block and strain compatibility for the implemented nominal check. The block has zero tangent. Using that tangent for uncracked stiffness would eliminate the concrete contribution. Keep the elastic modulus separate and verify gross stiffness through the public section calculator.

## Reinforcement displacement

The concrete polygon includes the bar footprints. Remove the portion of each bar within the compression block, including its first moment. This keeps the force continuous as the block crosses the bar. A fully compressed section with yielded bars must recover the net concrete area in Eq. (22.4.2.2).

## Asymmetric punching perimeters

Both editions require linear variation of shear stress about the critical-section centroid under §8.4.4.2.3. The coupled product term extends the commentary expression to unsymmetric perimeters. Retain signed extrema as well as the absolute envelope. Recheck the extension if a published reference supplies a different model.

## Open interpretation

The status of ACI 318-25 Eq. (22.5.5.1.3) remains unresolved. The supplied 2019 and 2025 PDFs show different equations on PDF pages 407 and 446 respectively. Record an authoritative clarification or [ACI erratum](https://www.concrete.org/publications/documenterrata.aspx) before changing the default. Preserve both numerical cases as regression tests.
