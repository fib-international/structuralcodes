"""ACI 318-25 reinforcement material."""

from structuralcodes.codes import aci318_25

from ._reinforcementACI318_19 import ReinforcementACI318_19


class ReinforcementACI318_25(ReinforcementACI318_19):  # noqa: N801
    """ACI 318-25 reinforcement with unreduced strengths."""

    _code = aci318_25
