"""Lap splices of single cast-in deformed reinforcing bars, ACI 318-19."""

from typing import Literal

from ._development import BarDevelopment, BondDetail, _positive
from ._units import IN_TO_MM, PSI_TO_MPA


def tension_lap_class(
    provided_ratio: float, fraction_spliced: float
) -> Literal['A', 'B']:
    """Minimum class under Table 25.5.2.1, subject to member rules.

    Supply minimum provided/required area over the lap and maximum
    fraction of steel spliced within the required lap, from 0 to 1.
    """
    _positive(provided_ratio=provided_ratio)
    if provided_ratio < 1 or not 0 < fraction_spliced <= 1:
        raise ValueError('Check provided area and fraction spliced')
    return 'A' if provided_ratio >= 2 and fraction_spliced <= 0.5 else 'B'


def noncontact_limit(required_length: float) -> float:
    """Maximum flexural splice centre spacing, mm (§25.5.1.3)."""
    _positive(required_length=required_length)
    return min(required_length / 5, 6 * IN_TO_MM)


def _pair(bar: BarDevelopment, larger: BarDevelopment | None):
    if bar.number > 11:
        raise ValueError('Smaller lap bar cannot exceed No. 11')
    if larger is not None and (
        larger.number <= bar.number
        or larger.grade != bar.grade
        or larger.fc != bar.fc
        or larger.lightweight != bar.lightweight
    ):
        raise ValueError(
            'Use a strictly larger bar of matching grade and concrete'
        )


def tension_lap(
    bar: BarDevelopment,
    detail: BondDetail,
    *,
    provided_ratio: float = 1.0,
    fraction_spliced: float = 1.0,
    method: Literal['table', 'detailed'] = 'table',
    larger: BarDevelopment | None = None,
    larger_detail: BondDetail | None = None,
) -> float:
    """Required tension overlap in mm under §25.5.2 (Class B by default).

    Supply eligibility data for Class A only where member provisions
    permit. For unequal sizes give the smaller bar first and supply the
    other bar's detail separately. For equal bars supply governing data.
    No excess-steel reduction applies.
    """
    _pair(bar, larger)
    splice = tension_lap_class(provided_ratio, fraction_spliced)
    # Apply the class multiplier to 25.4.2.1(a), before the minimum.
    length = max(
        12 * IN_TO_MM,
        (1 if splice == 'A' else 1.3) * bar._tension(detail, method),
    )
    if larger is None:
        if larger_detail is not None:
            raise ValueError('Unexpected larger bar detail')
        return length
    if larger.number > 11 or larger_detail is None:
        raise ValueError('Require larger bar up to No. 11 with its own detail')
    return max(length, larger.tension(larger_detail, method=method))


def compression_lap(
    bar: BarDevelopment,
    *,
    detail: BondDetail | None = None,
    larger: BarDevelopment | None = None,
    larger_detail: BondDetail | None = None,
    larger_confined: bool = False,
) -> float:
    """Required compression overlap in mm, §25.5.5, without column discounts.

    Supply the smaller bar first. No. 14 and No. 18 are permitted only
    as the larger bar. For Grade 80 and higher supply each bar's bond
    detail for §25.5.1.5. Above Grade 80 use the Class B table tension
    lap as a conservative lower bound. The confinement flag applies
    only to development of the larger bar per Table 25.4.9.3.
    """
    _pair(bar, larger)
    if larger is None and (larger_confined or larger_detail is not None):
        raise ValueError('Unexpected larger bar inputs')
    for item, data in [(bar, detail), (larger, larger_detail)]:
        if item is not None and item.grade >= 80:
            if data is None:
                raise ValueError('High grades require bond details')
            item._check_confinement(data)
    fy = bar.grade * 1000
    coefficient = 0.0005 * fy if bar.grade <= 60 else 0.0009 * fy - 24
    length = max(12 * IN_TO_MM, coefficient * bar.db)
    if bar.grade > 80:
        length = max(length, tension_lap(bar, detail))
    if bar.fc < 3000 * PSI_TO_MPA:
        length *= 4 / 3
    if larger is not None:
        length = max(length, larger.compression(confined=larger_confined))
    return length
