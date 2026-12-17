"""Elastic transformed properties for nonprestressed ACI sections."""

import math
from dataclasses import dataclass
from typing import Literal

from scipy.optimize import brentq
from shapely import get_parts
from shapely.affinity import translate
from shapely.geometry import Polygon, box

from structuralcodes.core._marin_integration import marin_integration


@dataclass(frozen=True)
class ACIServiceProperties:
    """Uniaxial service properties referred to concrete.

    Ordinates are in the original frame (mm). Inertias are in mm4.
    Ig ignores steel, Itr includes all concrete and the net transformed
    steel, and Icr ignores tensile concrete. Mcr is unreduced (N mm).
    """

    Ec: float
    n: float
    y_gross: float
    y_transformed: float
    y_cracked: float
    yt: float
    Ig: float
    Itr: float
    Icr: float
    Mcr: float


def _inertia(geometry, axis: float) -> float:
    """Integrate about the trial axis for polygons of either winding."""

    def ring_value(ring):
        x, y = ring.xy
        return abs(marin_integration(x, [yi - axis for yi in y], 0, 2))

    return math.fsum(
        ring_value(part.exterior) - sum(ring_value(h) for h in part.interiors)
        for part in get_parts(geometry)
        if isinstance(part, Polygon)
    )


def _properties(
    polygon: Polygon,
    bars: tuple[tuple[float, float, float], ...],
    Ec: float,
    Es: float,
    fr: float,
    compression: Literal['top', 'bottom'],
) -> ACIServiceProperties:
    if compression not in ('top', 'bottom'):
        raise ValueError('Select top or bottom compression')
    if not math.isfinite(Ec) or not 0 < Ec < Es:
        raise ValueError('Require 0 < Ec < Es')
    # Work near the origin even for surveyed section coordinates.
    centre = polygon.centroid
    poly = translate(polygon, -centre.x, -centre.y)
    left, low, right, high = poly.bounds
    top = compression == 'top'
    yt = -low if top else high
    n = Es / Ec
    layers = [(y - centre.y, area) for _, y, area in bars]
    gross = _inertia(poly, 0)
    transformed = sum((n - 1) * a * y for y, a in layers) / (
        poly.area + sum((n - 1) * a for _, a in layers)
    )
    itr = (
        gross
        + poly.area * transformed**2
        + sum((n - 1) * a * (y - transformed) ** 2 for y, a in layers)
    )

    def compressed(axis):
        return poly.intersection(
            box(left, axis if top else low, right, high if top else axis)
        )

    def weights(axis):
        # Only bars on the compressed side displace active concrete.
        for y, area in layers:
            in_concrete = y > axis if top else y < axis
            yield y - axis, area * (n - 1 if in_concrete else n)

    def residual(axis):
        region = compressed(axis)
        first = region.area * (region.centroid.y - axis) if region.area else 0
        return first + sum(a * offset for offset, a in weights(axis))

    axis = brentq(residual, low, high)
    cracked = _inertia(compressed(axis), axis) + sum(
        a * offset**2 for offset, a in weights(axis)
    )
    return ACIServiceProperties(
        Ec,
        n,
        centre.y,
        centre.y + transformed,
        centre.y + axis,
        yt,
        gross,
        itr,
        cracked,
        fr * gross / yt,
    )
