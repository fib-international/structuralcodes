# One-way shear strength

One-way shear strength functions according to ACI 318-25, Ch. 22.5.

## Size effect

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.lambda_s
```

## Concrete shear contribution

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.Vc_detailed
```

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.Vc_simplified
```

## Steel shear contribution

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.Vs
```

## Nominal shear strength

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.Vn
```

## Cross-section check

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.check_cross_section
```

## Minimum shear reinforcement area and concrete resistance

The force comparison checks concrete resistance only. Check the minimum transverse reinforcement trigger in Section 9.6.3.1 separately.

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.beam_min_shear_required

.. autofunction:: structuralcodes.codes.aci318_25.Av_min_per_s
```

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.exceeds_concrete_shear_strength
```

## Maximum stirrup spacing

```{eval-rst}
.. autofunction:: structuralcodes.codes.aci318_25.max_stirrup_spacing
```
