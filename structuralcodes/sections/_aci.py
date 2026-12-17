"""Strength and elastic service properties of nonprestressed ACI sections."""

import math
from dataclasses import dataclass
from functools import cached_property
from itertools import combinations
from typing import Literal, Self

from scipy.optimize import brentq
from shapely.geometry import Point, Polygon, box

from structuralcodes.codes import aci318_19, aci318_25
from structuralcodes.geometry import CompoundGeometry
from structuralcodes.materials.concrete import (
    ConcreteACI318_19,
    ConcreteACI318_25,
)
from structuralcodes.materials.reinforcement import (
    ReinforcementACI318_19,
    ReinforcementACI318_25,
)

from ._aci_service import ACIServiceProperties, _properties


@dataclass(frozen=True)
class ACIStrength:
    """Nominal resultants at depth c (mm), compression positive.

    Pn is in N. Mx and My are in N mm about the gross centroid, with
    positive contributions from compression at positive y and negative x.
    Steel strains are positive in tension, in input order. The axial
    ceiling is reported separately from the strain-compatible point.
    """

    c: float
    a: float
    Pn: float
    Mx: float
    My: float
    strains: tuple[float, ...]
    phi: float
    Pn_max: float
    edition: str

    @property
    def eps_t(self) -> float:
        """Net tensile strain at the extreme layer, zero in compression."""
        return max(0.0, *self.strains)

    @property
    def design(self) -> tuple[float, float, float]:
        """Return reduced P, Mx, My with the Table 22.4.2.1 axial cap."""
        return (
            self.phi * min(self.Pn, self.Pn_max),
            self.phi * self.Mx,
            self.phi * self.My,
        )


def _displaced(radius: float, offset: float) -> tuple[float, float]:
    """Area and first moment above a cut, relative to the bar centre."""
    if offset >= radius:
        return 0.0, 0.0
    if offset <= -radius:
        return math.pi * radius**2, 0.0
    half = math.sqrt(radius**2 - offset**2)
    # Integrate the circular segment to avoid a force jump as the
    # block crosses a bar. The steel stress is evaluated at its centre.
    area = radius**2 * math.acos(offset / radius) - offset * half
    return area, 2 * half**3 / 3


@dataclass(frozen=True, kw_only=True)
class _Bar:
    x: float
    y: float
    area: float
    radius: float


@dataclass(frozen=True)
class ACISection:
    """ACI 318-19 or 318-25 strength for a fixed compression direction.

    Supply a gross polygon (holes allowed) and individual round bars as
    (x, y, area) in mm and mm2. The top (+y) face is in compression.
    Rotate the geometry and bars together for another compression face.
    Specify unreduced strengths and elastic modulus in MPa. All bars
    have one grade. The default transverse category assumes ties for
    column limits. Use spiral only for qualifying confinement.

    Sections 22.2 to 22.4 assume developed bars, plane sections,
    extreme compression strain 0.003 and an elastic yield plateau.
    Application-specific reinforcement limits and member detailing
    remain with the caller. This calculation does not use the global
    design code or any material partial factors.
    """

    polygon: Polygon
    bars: tuple[tuple[float, float, float], ...]
    fc: float
    fy: float
    Es: float = 200000.0
    edition: Literal['318-19', '318-25'] = '318-19'
    transverse: Literal['other', 'spiral'] = 'other'

    def __post_init__(self):
        """Validate the gross section and individual bar footprints."""
        if self.edition not in ('318-19', '318-25'):
            raise ValueError('Expected 318-19 or 318-25')
        if self.transverse not in ('other', 'spiral'):
            raise ValueError('Expected other or spiral')
        if not all(
            math.isfinite(v) and v > 0 for v in (self.fc, self.fy, self.Es)
        ):
            raise ValueError('Positive finite material properties required')
        poly = self.polygon
        if not isinstance(poly, Polygon) or not poly.is_valid or poly.is_empty:
            raise ValueError('Expected a valid nonempty gross polygon')
        bars = tuple((x, y, area) for x, y, area in self.bars)
        if not bars:
            raise ValueError('Provide at least one bar')
        object.__setattr__(self, 'bars', bars)
        for x, y, area in bars:
            if not all(map(math.isfinite, (x, y, area))) or area <= 0:
                raise ValueError('Invalid bar coordinates or area')
            point = Point(x, y)
            if not poly.contains(point) or point.distance(
                poly.boundary
            ) < math.sqrt(area / math.pi):
                raise ValueError('Bar must lie within the concrete')
        for first, second in combinations(self._bars, 2):
            if (
                math.hypot(first.x - second.x, first.y - second.y)
                < first.radius + second.radius
            ):
                raise ValueError('Overlapping bars')

    @classmethod
    def from_geometry(
        cls,
        geometry: CompoundGeometry,
        *,
        transverse: Literal['other', 'spiral'] = 'other',
    ) -> Self:
        """Use one ACI concrete surface and matching reinforcement points.

        The concrete determines the edition. Only specified strengths,
        steel modulus and geometry enter the nominal calculation. The
        selected stress laws remain available for other analyses.
        """
        points = geometry.point_geometries
        if len(geometry.geometries) != 1 or not points:
            raise ValueError('Provide one gross surface and point bars')
        surface = geometry.geometries[0]
        concrete = surface.material
        if isinstance(concrete, ConcreteACI318_25):
            edition = '318-25'
            steel_type = ReinforcementACI318_25
        elif isinstance(concrete, ConcreteACI318_19):
            edition = '318-19'
            steel_type = ReinforcementACI318_19
        else:
            raise ValueError('ACI concrete required')
        steels = [point.material for point in points]
        if any(type(mat) is not steel_type for mat in steels):
            raise ValueError('All bars must match the concrete edition')
        if any(
            mat.initial_strain or mat.initial_stress
            for mat in [concrete, *steels]
        ):
            raise ValueError('Initial strain or stress is unsupported')
        properties = {(mat.fyk, mat.Es) for mat in steels}
        if len(properties) != 1:
            raise ValueError('All bars must have the same fy and Es')
        fy, Es = properties.pop()
        bars = tuple((bar.x, bar.y, bar.area) for bar in points)
        return cls(
            surface.polygon, bars, concrete.fc, fy, Es, edition, transverse
        )

    @property
    def _code(self):
        return aci318_19 if self.edition == '318-19' else aci318_25

    @cached_property
    def _bars(self) -> tuple[_Bar, ...]:
        return tuple(
            _Bar(x=x, y=y, area=area, radius=math.sqrt(area / math.pi))
            for x, y, area in self.bars
        )

    def service_properties(
        self,
        *,
        Ec: float,
        compression: Literal['top', 'bottom'] = 'top',
        lambda_: float = 1.0,
    ) -> ACIServiceProperties:
        """Compute elastic properties for pure flexure about a horizontal axis.

        Supply the service concrete modulus in MPa and lightweight factor
        for rupture. Select top (+y) or bottom compression. Bars are point
        areas. The neutral axis stays horizontal, with zero axial force.
        No strength block or reduction factor enters this calculation.
        """
        return _properties(
            self.polygon,
            self.bars,
            Ec,
            self.Es,
            self._code.fr(self.fc, lambda_),
            compression,
        )

    @property
    def Po(self) -> float:
        """Zero-eccentricity nominal compression in N, Eq. 22.4.2.2."""
        area = sum(bar[2] for bar in self.bars)
        return 0.85 * self.fc * (self.polygon.area - area) + self.fy * area

    @property
    def balanced_depth(self) -> float:
        """Depth in mm at first yield of the extreme tension steel."""
        dt = self.polygon.bounds[3] - min(y for _, y, _ in self.bars)
        return dt * 0.003 / (0.003 + self.fy / self.Es)

    def _forces(self, c: float):
        left, bottom, right, top = self.polygon.bounds
        x0, y0 = self.polygon.centroid.coords[0][:2]
        a = min(self._code.beta1(self.fc) * c, top - bottom)
        cut = top - a
        block = self.polygon.intersection(box(left, cut, right, top))
        stress = 0.85 * self.fc
        p = stress * block.area
        mx = my = 0.0
        if p:
            mx = p * (block.centroid.y - y0)
            my = -p * (block.centroid.x - x0)
        strains = []
        for bar in self._bars:
            strain = 0.003 * ((top - bar.y) / c - 1)
            strains.append(strain)
            fs = min(self.fy, max(-self.fy, -self.Es * strain))
            area, q = _displaced(bar.radius, cut - bar.y)
            force = fs * bar.area - stress * area
            p += force
            mx += force * (bar.y - y0) - stress * q
            my -= force * (bar.x - x0)
        return p, mx, my, tuple(strains), a

    def at_depth(self, c: float) -> ACIStrength:
        """Evaluate an interaction point at neutral-axis depth c in mm."""
        if not math.isfinite(c) or c <= 0:
            raise ValueError('Depth must be finite and positive')
        p, mx, my, strains, a = self._forces(c)
        limits = {}
        if self.edition == '318-25' and p > 0:
            limits = dict(
                Pn=p,
                Pn_bal=self._forces(self.balanced_depth)[0],
                fcAg=self.fc * self.polygon.area,
            )
        phi = self._code.phi_flexure(
            max(strains), self.fy, self.Es, self.transverse, **limits
        )
        cap = (0.85 if self.transverse == 'spiral' else 0.80) * self.Po
        return ACIStrength(c, a, p, mx, my, strains, phi, cap, self.edition)

    def solve(self, Pn: float = 0.0) -> ACIStrength:
        """Solve for nominal axial force in N, defaulting to pure bending.

        Only finite neutral-axis states are considered. The force target
        is unreduced. A fixed direction can produce both moment components.
        """
        if not math.isfinite(Pn):
            raise ValueError('Axial force must be finite')
        h = self.polygon.bounds[3] - self.polygon.bounds[1]

        def residual(c):
            return self._forces(c)[0] - Pn

        lo, hi = h * 1e-12, 2 * h
        if residual(lo) >= 0 or Pn > self.Po:
            raise ValueError('Force outside finite neutral-axis range')
        for _ in range(48):
            if residual(hi) >= 0:
                break
            hi *= 2
        else:
            raise ValueError('Cannot bracket nominal axial force')
        c = brentq(residual, lo, hi, xtol=1e-12)
        result = self.at_depth(c)
        if abs(result.Pn - Pn) > max(1e-5, 1e-10 * self.Po):
            raise ValueError('Axial equilibrium residual exceeded tolerance')
        return result
