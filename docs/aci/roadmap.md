# Development roadmap

Prioritize ACI 318-19. Each addition needs a clause reference, a worked example, an independent numerical check, a boundary test and a comparison with the 2025 provision.

1. **Slabs and punching shear.** Extend the current unreinforced perimeter checks to headed studs, stirrups and the outer critical section. Test an interior support, a corner with moment reversal and a perimeter reduced by an opening. Include changes of thickness at drop panels before claiming coverage.
2. **Beams and columns.** Extend fixed-direction section checks to a prescribed moment direction. Test unsymmetric reinforcement and axial limits. Treat member slenderness and second-order effects as separate calculations.
3. **Serviceability and detailing.** Establish cracked inertia, sustained-load deflection and development length checks before assembling broader member workflows.
4. **Additional members.** Add wall and foundation guides when their governing checks have executable examples. Distinguish downstand beams and edge beams from the existing free-edge punching geometry.

Before extending either package, check the [implementation register](implementation-status.md) and the [edition decisions](engineering-decisions.md).
