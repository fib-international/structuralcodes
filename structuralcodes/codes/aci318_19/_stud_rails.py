"""Headed studs in nonprestressed slabs, ACI 318-19 §§8.7.7 and 22.6."""

import math
from collections.abc import Callable
from dataclasses import dataclass, replace

from ._punching import (
    PunchingDemand,
    _positive,
    _root,
    punching_demand,
    vc_outer,
)
from ._units import KSI_TO_MPA


def vs_two_way(av: float, fyt: float, bo: float, spacing: float) -> float:
    """Return nominal steel stress in MPa, Eqs. 22.6.7.2 and 22.6.8.2.

    Supply total effective area on ONE peripheral line (mm²), design
    yield strength (MPa), inner perimeter and normal pitch (mm).
    This implementation restricts design credit to 60 ksi. Confirm
    material eligibility and detailing separately.
    """
    _positive(av=av, fyt=fyt, bo=bo, spacing=spacing)
    if fyt > 60 * KSI_TO_MPA:
        raise ValueError('Use a design fyt of at most 60 ksi')
    return av * fyt / (bo * spacing)


@dataclass(frozen=True)
class StudRail:
    """Uniform perpendicular rails with the same studs on every line.

    Dimensions in mm. Give the total effective shank area av (mm²) on
    one line, design fyt (MPa), distance to first line, normal spacing,
    count of lines, largest adjacent gap parallel to a face on the
    first line and overall assembly height including rail and head.
    """

    av: float
    fyt: float
    first: float
    spacing: float
    lines: int
    parallel_gap: float
    height: float

    def __post_init__(self) -> None:
        """Require at least two peripheral lines to define a pitch."""
        _positive(
            av=self.av,
            fyt=self.fyt,
            first=self.first,
            spacing=self.spacing,
            parallel_gap=self.parallel_gap,
            height=self.height,
        )
        if not isinstance(self.lines, int) or self.lines < 2:
            raise ValueError('Supply two or more peripheral lines')

    @property
    def extent(self) -> float:
        """Distance from the support face to the last line (mm)."""
        return self.first + (self.lines - 1) * self.spacing


@dataclass(frozen=True)
class StudCheck:
    """Stresses (MPa), required line area (mm²) and detail limits (mm)."""

    demand: PunchingDemand
    vs: float
    av_required: float
    inner_capacity: float
    outer_capacity: float
    inner_ratio: float
    outer_ratio: float
    max_spacing: float
    min_height: float
    violations: tuple[str, ...]


def check_stud_rails(
    rail: StudRail,
    *,
    vu: float,
    vu_outer: float,
    fc: float,
    d: float,
    bo: float,
    beta: float,
    alpha_s: float,
    h: float,
    flexural_cover: float,
    rail_cover: float,
    bar_diameter: float,
    lambda_concrete: float = 1.0,
    phi: float = 0.75,
) -> StudCheck:
    """Evaluate one uniform layout at both critical sections.

    Use positive peak stress magnitudes in MPa (zero allowed), inner bo,
    depth d, slab thickness h, tension bar diameter and specified covers
    in mm. Recalculate vu_outer for this rail extent and its own centroid.
    See punching_demand for the remaining inputs. Assume perpendicular
    ASTM A1044 assemblies. Confirm actual fit, anchorage and effective
    stud participation independently before relying on calculated strength.
    """
    _positive(
        h=h,
        flexural_cover=flexural_cover,
        rail_cover=rail_cover,
        bar_diameter=bar_diameter,
    )
    available = h - flexural_cover - rail_cover
    minimum = available - bar_diameter / 2
    if not d < h or minimum <= 0:
        raise ValueError('Inconsistent thickness, depth or covers')
    if not math.isfinite(vu_outer) or vu_outer < 0:
        raise ValueError('Supply a finite nonnegative outer stress')
    demand = punching_demand(
        vu,
        fc,
        d,
        bo,
        beta,
        alpha_s,
        reinforcement='stud',
        lambda_concrete=lambda_concrete,
        phi=phi,
    )
    vs = vs_two_way(rail.av, rail.fyt, bo, rail.spacing)
    inner = min(phi * (demand.vc + vs), demand.vu_limit)
    outer = phi * vc_outer(fc, d, lambda_concrete)
    threshold = 6 * phi * _root(fc)
    high = vu > threshold and not math.isclose(vu, threshold, rel_tol=1e-14)
    pitch = d / 2 if high else 0.75 * d
    checks = {
        'stress ceiling': demand.within_limit,
        'inner strength': vu <= inner * (1 + 1e-14),
        'outer strength': vu_outer <= outer * (1 + 1e-14),
        'first line': rail.first <= d / 2,
        'line spacing': rail.spacing <= pitch,
        'parallel spacing': rail.parallel_gap <= 2 * d,
        'assembly height': rail.height >= minimum,
        'rail cover': rail.height < h - rail_cover,
    }
    return StudCheck(
        demand,
        vs,
        demand.vs_required * bo * rail.spacing / rail.fyt,
        inner,
        outer,
        vu / inner,
        vu_outer / outer,
        pitch,
        minimum,
        tuple(name for name, ok in checks.items() if not ok),
    )


def required_stud_rail(
    start: StudRail,
    max_lines: int,
    evaluate: Callable[[StudRail], StudCheck],
) -> tuple[StudRail, StudCheck] | None:
    """Return the first passing line count and its check, or None.

    Iterate from start.lines to max_lines inclusive at constant pitch.
    The caller must rebuild the outer section and its loads for each
    candidate in evaluate. A clipped perimeter need not grow monotonically.
    Geometry errors propagate so an invalid layout cannot silently pass.
    """
    if not isinstance(max_lines, int) or max_lines < start.lines:
        raise ValueError('Invalid upper bound on line count')
    for count in range(start.lines, max_lines + 1):
        rail = replace(start, lines=count)
        result = evaluate(rail)
        if not result.violations:
            return rail, result
    return None
