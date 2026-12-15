"""ACI 318-25 concrete material."""

from structuralcodes.codes import aci318_25

from ._concreteACI318_19 import ConcreteACI318_19


class ConcreteACI318_25(ConcreteACI318_19):  # noqa: N801
    """ACI 318-25 concrete with unreduced strengths."""

    _code = aci318_25
