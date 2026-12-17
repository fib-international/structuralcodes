# One-way serviceability

Use [ACISection](../../sections/aci.md) to obtain the elastic properties for the selected face. The [slab example](../../../aci/examples/slabs/deflection.md) combines these functions for ACI 318-19. The [engineering basis](../../../aci/theory/serviceability.md) explains the assumed load history.

## Immediate response

~~~{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.effective_inertia

.. autofunction:: structuralcodes.codes.aci318_19.average_inertia

.. autofunction:: structuralcodes.codes.aci318_19.uniform_deflection
~~~

## Sustained response and limits

~~~{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.sustained_factor

.. autofunction:: structuralcodes.codes.aci318_19.long_term_multiplier

.. autofunction:: structuralcodes.codes.aci318_19.deflection_history

.. autofunction:: structuralcodes.codes.aci318_19.deflection_limit

.. autoclass:: structuralcodes.codes.aci318_19.DeflectionHistory
~~~
