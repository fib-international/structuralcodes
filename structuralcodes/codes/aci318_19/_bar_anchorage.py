"""Standard hooks and headed deformed bars in tension, ACI 318-19."""

import math
from dataclasses import dataclass
from typing import Literal

from ._development import BarDevelopment, _flags, _positive
from ._units import IN_TO_MM, PSI_TO_MPA


@dataclass(frozen=True)
class HookDetail:
    """Required length, inside bend diameter and straight tail in mm."""

    development: float
    bend_diameter: float
    extension: float


def _anchor_length(
    bar: BarDevelopment,
    side_cover: float,
    inside_core: bool,
    restrained: bool,
    divisor: float,
) -> float:
    # The two tables share coating, location and strength factors.
    db = bar.db
    protected = bar.number <= 11 and (
        side_cover >= 6 * db or (inside_core and side_cover >= 2.5 * IN_TO_MM)
    )
    location = 1.0 if protected else 1.25
    confinement = 1.0 if restrained else 1.6
    coating = 1.2 if bar.epoxy else 1.0
    concrete = min(1.0, 0.6 + bar.fc / (15000 * PSI_TO_MPA))
    # The fractional power requires the nominal diameter in inches.
    length = (
        bar.grade
        * 1000
        * location
        * confinement
        * coating
        * concrete
        * (db / IN_TO_MM) ** 1.5
        / (divisor * bar._bond)
    )
    return max(length * IN_TO_MM, 8 * db, 6 * IN_TO_MM)


def standard_hook(
    bar: BarDevelopment,
    angle: Literal[90, 180],
    *,
    side_cover: float,
    spacing: float,
    inside_core: bool = False,
    confinement_ratio: float = 0.0,
    end_cover: float | None = None,
    tie_spacing: float | None = None,
    first_tie: float | None = None,
) -> HookDetail:
    """Return Table 25.3.1 geometry and §25.4.3 tension development.

    All lengths in mm. Supply side cover normal to the hook plane and
    centre spacing. Count only eligible Ath/Ahs per §25.4.3.3.
    At discontinuous ends supply top or bottom end_cover. Where both
    covers are small, supply pitch of perpendicular ties enclosing the
    development length and first tie distance from outside the bend.
    """
    _flags(inside_core=inside_core)
    _positive(side_cover=side_cover, spacing=spacing)
    if angle not in (90, 180):
        raise ValueError('Expected a standard 90 or 180 degree hook')
    if not math.isfinite(confinement_ratio) or confinement_ratio < 0:
        raise ValueError('Invalid Ath/Ahs')
    db = bar.db
    if spacing < db:
        raise ValueError('Hook centre spacing below bar diameter')
    if end_cover is not None:
        _positive(end_cover=end_cover)
        if max(side_cover, end_cover) < 2.5 * IN_TO_MM and (
            tie_spacing is None
            or first_tie is None
            or not (0 < tie_spacing <= 3 * db and 0 <= first_tie <= 2 * db)
        ):
            raise ValueError('Discontinuous end requires §25.4.3.4 ties')
    restrained = bar.number <= 11 and (
        spacing >= 6 * db or confinement_ratio >= 0.4
    )
    length = _anchor_length(bar, side_cover, inside_core, restrained, 55)
    bend = 6 if bar.number <= 8 else 8 if bar.number <= 11 else 10
    tail = 12 * db if angle == 90 else max(4 * db, 2.5 * IN_TO_MM)
    return HookDetail(length, bend * db, tail)


def headed_development(
    bar: BarDevelopment,
    *,
    net_bearing_area: float,
    clear_cover: float,
    side_cover: float,
    spacing: float,
    qualified: bool,
    beam_column_joint: bool = False,
    inside_core: bool = False,
    parallel_ratio: float = 0.0,
) -> float:
    """Return §25.4.4 length to the head bearing face in mm.

    Confirm §20.2.1.6 with qualified. Supply net bearing area in mm²,
    minimum bar clear cover, side cover and bar centre spacing in mm.
    Credit only eligible Att/Ahs within beam-column joints. Check the
    joint extension or vertical confinement under §25.4.4.6 separately.
    """
    _flags(inside_core=inside_core, beam_column_joint=beam_column_joint)
    _positive(
        net_bearing_area=net_bearing_area,
        clear_cover=clear_cover,
        side_cover=side_cover,
        spacing=spacing,
    )
    if qualified is not True or bar.lightweight or bar.number > 11:
        raise ValueError('Bar or concrete outside §25.4.4.1')
    if net_bearing_area < 4 * bar.area:
        raise ValueError('Net head area must be at least 4Ab')
    if min(clear_cover, side_cover) < 2 * bar.db or spacing < 3 * bar.db:
        raise ValueError('Insufficient bar cover or centre spacing')
    if (
        not math.isfinite(parallel_ratio)
        or parallel_ratio < 0
        or (parallel_ratio and not beam_column_joint)
    ):
        raise ValueError('Check eligible joint parallel tie reinforcement')
    return _anchor_length(
        bar,
        side_cover,
        inside_core,
        spacing >= 6 * bar.db or parallel_ratio >= 0.3,
        75,
    )
