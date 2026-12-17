"""Development of single cast-in deformed bars under ACI 318-19 §25.4."""

import math
from dataclasses import dataclass
from typing import Literal

from ._units import IN_TO_MM, PSI_TO_MPA

# US nominal bar diameters (in.) and areas (in²), ASTM A615.
_DIMENSIONS = {
    3: (0.375, 0.11),
    4: (0.5, 0.2),
    5: (0.625, 0.31),
    6: (0.75, 0.44),
    7: (0.875, 0.6),
    8: (1, 0.79),
    9: (1.128, 1),
    10: (1.27, 1.27),
    11: (1.41, 1.56),
    14: (1.693, 2.25),
    18: (2.257, 4),
}
_GRADE_FACTOR = {40: 1.0, 60: 1.0, 80: 1.15, 100: 1.3}


def _flags(**values: bool) -> None:
    for name, value in values.items():
        if not isinstance(value, bool):
            raise ValueError(f'{name} must be a boolean')


def _positive(**values: float) -> None:
    for name, value in values.items():
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f'{name} must be positive and finite')


def transverse_index(area: float, spacing: float, count: int) -> float:
    """Ktr (mm) per Eq. (25.4.2.4b).

    Use effective area crossing the splitting plane per spacing (mm²),
    transverse pitch (mm) and number of bars along that plane.
    """
    if not isinstance(count, int) or isinstance(count, bool) or count < 1:
        raise ValueError('Supply a positive integer bar count')
    _positive(spacing=spacing)
    if not math.isfinite(area) or area < 0:
        raise ValueError('Invalid transverse area')
    return 40 * area / (spacing * count)


@dataclass(frozen=True)
class BondDetail:
    """Straight-bar clear cover and clear spacing in mm, and Ktr in mm.

    Supply governing cover and gap to adjacent bars or splice groups.
    Use top_cast for horizontal bars with over 12 in. of concrete below.
    minimum_ties confirms at least code-minimum stirrups or ties throughout.
    """

    cover: float
    clear_spacing: float
    top_cast: bool = False
    minimum_ties: bool = False
    Ktr: float = 0.0

    def __post_init__(self):
        """Reject nonphysical dimensions."""
        _flags(top_cast=self.top_cast, minimum_ties=self.minimum_ties)
        _positive(cover=self.cover, clear_spacing=self.clear_spacing)
        if not math.isfinite(self.Ktr) or self.Ktr < 0:
            raise ValueError('Invalid Ktr')


@dataclass(frozen=True)
class BarDevelopment:
    """US bar number and grade designation, concrete strength fc in MPa.

    Use grade 60 for 60,000 psi, not a rounded metric yield stress.
    epoxy includes zinc and epoxy dual coatings. Plain galvanized bars
    use epoxy=False. Confirm grade and product eligibility separately.
    All calculated lengths are in mm, without excess steel reductions.
    """

    number: int
    grade: int
    fc: float
    lightweight: bool = False
    epoxy: bool = False

    def __post_init__(self):
        """Check supported US designations and concrete strength."""
        _flags(epoxy=self.epoxy, lightweight=self.lightweight)
        _positive(fc=self.fc)
        if self.number not in _DIMENSIONS or self.grade not in _GRADE_FACTOR:
            raise ValueError('Unsupported US bar number or grade')

    @property
    def db(self) -> float:
        """Nominal diameter (mm)."""
        return _DIMENSIONS[self.number][0] * IN_TO_MM

    @property
    def area(self) -> float:
        """Nominal bar area (mm²)."""
        return _DIMENSIONS[self.number][1] * IN_TO_MM**2

    @property
    def _root(self) -> float:
        return min(100.0, math.sqrt(self.fc / PSI_TO_MPA))

    @property
    def _bond(self) -> float:
        return self._root * (0.75 if self.lightweight else 1.0)

    def _check_confinement(self, detail: BondDetail) -> None:
        if (
            self.grade >= 80
            and detail.clear_spacing + self.db < 6 * IN_TO_MM
            and detail.Ktr < 0.5 * self.db
        ):
            raise ValueError('Closely spaced high grades require Ktr >= 0.5db')

    def _tension(self, detail: BondDetail, method: str) -> float:
        self._check_confinement(detail)
        db = self.db
        small = self.number <= 6
        poor_cover = detail.cover < 3 * db or detail.clear_spacing < 6 * db
        coating = (1.5 if poor_cover else 1.2) if self.epoxy else 1.0
        position = 1.3 if detail.top_cast else 1.0
        factor = min(1.7, coating * position) * _GRADE_FACTOR[self.grade]
        base = self.grade * 1000 * factor * db / self._bond
        if method == 'table':
            good = detail.cover >= db and (
                detail.clear_spacing >= 2 * db
                or (detail.clear_spacing >= db and detail.minimum_ties)
            )
            # Table 25.4.2.3 already accounts for the size factor.
            return base * (1 if good else 1.5) / (25 if small else 20)
        if method != 'detailed':
            raise ValueError('Select table or detailed')
        cb = min(detail.cover + db / 2, (detail.clear_spacing + db) / 2)
        confinement = min(2.5, (cb + detail.Ktr) / db)
        return (3 / 40) * base * (0.8 if small else 1.0) / confinement

    def tension(
        self,
        detail: BondDetail,
        *,
        method: Literal['table', 'detailed'] = 'table',
    ) -> float:
        """Straight tension length per Table 25.4.2.3 or Eq. (25.4.2.4a).

        Use the detailed method only with representative spacing and cover
        for the splitting plane. The 12 in. minimum applies to both.
        """
        return max(12 * IN_TO_MM, self._tension(detail, method))

    def compression(self, *, confined: bool = False) -> float:
        """Straight compression length per §25.4.9, minimum 8 in.

        Claim confinement only for reinforcement meeting Table 25.4.9.3.
        Hooks and heads receive no compression credit.
        """
        _flags(confined=confined)
        factor = 0.75 if confined else 1.0
        return max(
            8 * IN_TO_MM,
            self.grade
            * 1000
            * self.db
            * factor
            * max(1 / (50 * self._bond), 0.0003),
        )
