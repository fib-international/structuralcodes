"""Nonprestressed two-way shear with reinforcement, ACI 318-19 §22.6."""

import math
from typing import Literal, NamedTuple

from ._shear import _sqrt_fc, lambda_s
from ._two_way_shear import _SQRT_FC_LIMIT_PSI
from ._units import PSI_TO_MPA


class PunchingDemand(NamedTuple):
    """Concrete and required steel stresses and factored limit (MPa)."""

    vc: float
    vs_required: float
    vu_limit: float
    within_limit: bool


def _positive(**values: float) -> None:
    for name, value in values.items():
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f'{name} must be finite and positive')


def _root(fc: float) -> float:
    # Restrict this implementation to the range without root truncation.
    _positive(fc=fc)
    if fc > _SQRT_FC_LIMIT_PSI**2 * PSI_TO_MPA:
        raise ValueError('Reinforced shear supports up to 10000 psi')
    return _sqrt_fc(fc)


def vc_outer(fc: float, d: float, lambda_concrete: float = 1.0) -> float:
    """Return nominal outer concrete stress (MPa), Table 22.6.6.1(a,e).

    Use fc in MPa and average effective depth d in mm. Retain size effect
    even when the optional §22.6.6.2 exception might apply.
    """
    _positive(d=d)
    if not 0 < lambda_concrete <= 1:
        raise ValueError('Lightweight factor must be in (0, 1]')
    return 2 * lambda_concrete * lambda_s(d) * _root(fc)


def punching_demand(
    vu: float,
    fc: float,
    d: float,
    bo: float,
    beta: float,
    alpha_s: float,
    *,
    reinforcement: Literal['stud', 'stirrup'],
    lambda_concrete: float = 1.0,
    phi: float = 0.75,
) -> PunchingDemand:
    """Check inner stress against Tables 22.6.6.1 and 22.6.6.3.

    Supply absolute peak factored stress vu and fc in MPa, d and bo in
    mm, long/short support aspect ratio beta and location factor alpha_s.
    Use ordinary nonprestressed shear phi unless a lower value governs.
    The required nominal steel stress excludes detailing requirements.
    Above the limit, increasing steel alone cannot satisfy the check.
    """
    _positive(bo=bo, beta=beta)
    if not math.isfinite(vu) or vu < 0 or not 0 < phi <= 0.75:
        raise ValueError('Use nonnegative finite vu and phi in (0, 0.75]')
    if beta < 1 or alpha_s not in (20, 30, 40):
        raise ValueError('Check beta and alpha_s per §22.6.5.3')
    base = vc_outer(fc, d, lambda_concrete)
    if reinforcement == 'stud':
        vc = base * min(1.5, 1 + 2 / beta, 1 + alpha_s * d / (2 * bo))
        limit = 8 * phi * _root(fc)
    elif reinforcement == 'stirrup':
        vc = base
        limit = 6 * phi * _root(fc)
    else:
        raise ValueError('Expected stud or stirrup')
    return PunchingDemand(
        vc,
        max(0.0, vu / phi - vc),
        limit,
        vu <= limit or math.isclose(vu, limit, rel_tol=1e-14),
    )
