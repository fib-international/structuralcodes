"""Nonprestressed one-way flexural serviceability, ACI 318-19 §24.2."""

import math
from dataclasses import dataclass
from typing import Literal


def _positive(**values: float) -> None:
    for name, value in values.items():
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f'{name} must be finite and positive')


def effective_inertia(Ig: float, Icr: float, Mcr: float, Ma: float) -> float:
    """Return Ie (mm4) for the selected face per Table 24.2.3.5.

    Supply gross concrete and cracked transformed inertias in mm4 and
    unreduced cracking and signed service moments in N mm. Select the
    compression face before calling. No unloading history is inferred.
    """
    _positive(Ig=Ig, Icr=Icr, Mcr=Mcr)
    if Icr > Ig or not math.isfinite(Ma):
        raise ValueError('Require Icr <= Ig and a finite service moment')
    threshold = 2 * Mcr / 3
    if abs(Ma) <= threshold:
        return Ig
    ratio = threshold / abs(Ma)
    # Avoid subtracting nearly equal terms just above first cracking.
    return Icr / ((1 - ratio) * (1 + ratio) + ratio**2 * (Icr / Ig))


def average_inertia(positive: float, *negative: float) -> float:
    """Average critical Ie values in mm4 for a continuous span (§24.2.3.6).

    Use the positive moment section and one or two negative moment
    sections. Calculate each inertia with its own reinforcement and Ma.
    """
    if len(negative) not in (1, 2):
        raise ValueError('Supply one or two negative section inertias')
    values = (positive, *negative)
    for value in values:
        _positive(inertia=value)
    return math.fsum(values) / len(values)


def uniform_deflection(
    w: float,
    span: float,
    Ec: float,
    Ie: float,
    *,
    support: Literal['simple', 'fixed', 'cantilever', 'propped'],
) -> float:
    """Peak elastic deflection in mm under a full uniform line load.

    Supply signed w in N/mm, physical length in mm, Ec in MPa and constant
    Ie in mm4. Positive is downward. Use clear projection for a cantilever.
    The propped solution evaluates the interior maximum, not midspan.
    """
    _positive(span=span, Ec=Ec, Ie=Ie)
    if not math.isfinite(w):
        raise ValueError('Load must be finite')
    # Stationary point of t²(3 - 5t + 2t²)/48 from the fixed end.
    t = (15 - math.sqrt(33)) / 16
    factors = {
        'simple': 5 / 384,
        'fixed': 1 / 384,
        'cantilever': 1 / 8,
        'propped': t**2 * (1 - t) * (3 - 2 * t) / 48,
    }
    if support not in factors:
        raise ValueError('Unknown support condition')
    return factors[support] * w * span**4 / (Ec * Ie)


def sustained_factor(months: float) -> float:
    """Return ξ at durations listed in Table 24.2.4.1.3.

    Intermediate durations need a separately justified factor.
    """
    _positive(months=months)
    table = {3: 1.0, 6: 1.2, 12: 1.4, 60: 2.0}
    if months >= 60:
        return table[60]
    if months not in table:
        raise ValueError('Use 3, 6, 12 or at least 60 months')
    return table[months]


def long_term_multiplier(rho_prime: float, xi: float) -> float:
    """Additional creep and shrinkage multiplier per Eq. (24.2.4.1.1).

    Supply the compression reinforcement ratio as a fraction at midspan
    or at the cantilever support and the duration factor ξ.
    """
    if not 0 <= rho_prime < 1 or not 0 <= xi <= 2:
        raise ValueError('Require 0 <= rho_prime < 1 and 0 <= xi <= 2')
    return xi / (1 + 50 * rho_prime)


@dataclass(frozen=True)
class DeflectionHistory:
    """Downward deflections in mm for one sustained loading stage."""

    immediate_live: float
    additional: float
    total: float
    after_attachment: float


def deflection_history(
    *,
    dead: float,
    sustained: float,
    full: float,
    rho_prime: float,
    xi: float,
    before_attachment: float = 0,
) -> DeflectionHistory:
    """Combine immediate deflections in mm at the same point, Table 24.2.2.

    Supply cumulative immediate responses to dead, dead plus sustained
    live, and full service loads. Assume all sustained load is present at
    attachment. Deduct only justified pre-attachment creep and shrinkage
    (mm). Use zero for no credit. Excludes unloading and staged construction.
    """
    if not 0 <= dead <= sustained <= full or not math.isfinite(full):
        raise ValueError('Require finite 0 <= dead <= sustained <= full')
    extra = sustained * long_term_multiplier(rho_prime, xi)
    if not 0 <= before_attachment <= extra:
        raise ValueError('Invalid time-dependent deduction')
    return DeflectionHistory(
        full - dead,
        extra,
        full + extra,
        (full - sustained) + (extra - before_attachment),
    )


def deflection_limit(
    span: float,
    case: Literal['roof', 'floor', 'sensitive', 'tolerant'],
) -> float:
    """Return a Table 24.2.2 baseline limit in mm using the 2019 span.

    Use physical span or clear cantilever projection in mm. Roof and
    floor apply to immediate variable load with no sensitive attachments.
    Sensitive and tolerant apply to movement after attachment. Check
    tolerances, damage prevention and roof ponding separately.
    """
    _positive(span=span)
    divisors = {'roof': 180, 'floor': 360, 'sensitive': 480, 'tolerant': 240}
    if case not in divisors:
        raise ValueError('Unknown deflection criterion')
    return span / divisors[case]
