# ACI 318-25 implementation

Reuse the [2019 package](../aci318_19/README.md) for unchanged provisions. Keep edition-specific limits in this package. See the [edition comparison](../../../docs/aci/edition-differences.md) before changing defaults.

The combined compression limit belongs in `_strength_reduction.py`. The optional one-way shear floor belongs in `_shear.py`. Pass the selected size equation through both shear paths. Preserve tests for the radical and the supplied printed equation while the interpretation remains open.

Run both edition suites. The [slab integration test](../../../tests/test_aci318_25/test_one_way_slab_example.py) exercises the public bending-strength calculator for each edition.
