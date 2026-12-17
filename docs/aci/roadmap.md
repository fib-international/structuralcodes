# Development roadmap

Prioritize ACI 318-19. Each addition needs a clause reference, a worked example, an independent numerical check, a boundary test and a comparison with the 2025 provision.

1. **Slabs and punching shear.** Extend the [uniform stud check](examples/slabs/stud-rails.md) to changes of thickness at drop panels, variable reinforcement per line and full stirrup detailing. Compare competing perimeter shapes at discontinuities.
2. **Beams and columns.** Extend fixed-direction section checks to a prescribed moment direction. Test unsymmetric reinforcement and axial limits. Treat member slenderness and second-order effects as separate calculations.
3. **Serviceability and detailing.** Benchmark the [one-way service model](theory/serviceability.md) against published continuous-member examples. Extend it to variable stiffness and two-way action. Extend [single-bar checks](theory/development.md) to bundles and member-specific splice restrictions.
4. **Additional members.** Add wall and foundation guides when their governing checks have executable examples. Distinguish downstand beams and edge beams from the existing free-edge punching geometry.

Before extending either package, check the [implementation register](implementation-status.md) and the [edition decisions](engineering-decisions.md).
