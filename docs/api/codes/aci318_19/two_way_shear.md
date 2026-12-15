(api-aci318_19-two-way-shear)=
# Two-way shear strength

(aci19-members-without-shear-reinforcement)=
## Members without shear reinforcement

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.alpha_s
```

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.vc_two_way
```

(aci19-reinforced)=
## Members with shear reinforcement

See the [worked examples](../../../aci/examples/slabs/stud-rails.md) and [assumptions](../../../aci/theory/shear.md). Stresses are in MPa and lengths in mm.

~~~{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.punching_demand

.. autoclass:: structuralcodes.codes.aci318_19.PunchingDemand

.. autofunction:: structuralcodes.codes.aci318_19.vc_outer

.. autofunction:: structuralcodes.codes.aci318_19.vs_two_way

.. autofunction:: structuralcodes.codes.aci318_19.outer_critical_section

.. autoclass:: structuralcodes.codes.aci318_19.StudRail

.. autoclass:: structuralcodes.codes.aci318_19.StudCheck

.. autofunction:: structuralcodes.codes.aci318_19.check_stud_rails

.. autofunction:: structuralcodes.codes.aci318_19.required_stud_rail
~~~

(aci19-critical-section)=
## Critical section

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.critical_section_rectangular
```

(aci19-moment-transfer)=
## Moment transfer

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.gamma_f
```

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.gamma_v
```

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.critical_section_centroid
```

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.Jc
```

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.Jxy
```

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.vu_extrema

.. autofunction:: structuralcodes.codes.aci318_19.vu_max
```
