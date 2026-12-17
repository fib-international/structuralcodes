# Reinforcing bar development and lap splices

Use these ACI 318-19 checks for individual cast-in US deformed bars. See the [calculation basis](../../../aci/theory/development.md) and [beam example](../../../aci/examples/beams/anchorage.md). The results are required lengths. Measure available embedment separately on each side of the critical section.

## Straight bars

~~~{eval-rst}
.. autoclass:: structuralcodes.codes.aci318_19.BarDevelopment
   :members:

.. autoclass:: structuralcodes.codes.aci318_19.BondDetail

.. autofunction:: structuralcodes.codes.aci318_19.transverse_index
~~~

## Anchorage in tension

~~~{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.standard_hook

.. autoclass:: structuralcodes.codes.aci318_19.HookDetail

.. autofunction:: structuralcodes.codes.aci318_19.headed_development
~~~

## Lap splices

~~~{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_19.tension_lap_class

.. autofunction:: structuralcodes.codes.aci318_19.tension_lap

.. autofunction:: structuralcodes.codes.aci318_19.compression_lap

.. autofunction:: structuralcodes.codes.aci318_19.noncontact_limit
~~~
