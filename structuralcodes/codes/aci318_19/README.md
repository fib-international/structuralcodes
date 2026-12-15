# ACI 318-19 implementation

Start here for shared ACI equations. The [engineering guide](../../../docs/aci/README.md) links the [implementation register](../../../docs/aci/implementation-status.md), worked examples and benchmarks.

Use `_units.py` for SI conversion, `_flexure.py` for rectangular helpers and `_strength_reduction.py` for the strain table. The nominal polygon solver lives in [sections](../../sections/_aci.py). Keep `_critical_section.py` and `_moment_transfer.py` independent of project load extraction.

For a new provision, add the public export, describe the domain and units, check the 2025 wording and test both packages. The [edition tests](../../../tests/test_aci318_19/test_editions.py) cover differences that a shared implementation could obscure.
