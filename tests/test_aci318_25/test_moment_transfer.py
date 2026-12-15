"""Tests for ACI 318-25 two-way shear with moment transfer (Sec. 8.4.4.2).

Expected values are hand calculations in inch-pound units converted to SI.
The interior case is a 24 in square column with d = 20 in: the critical
section is a 44 in square and bo d = 176 x 20 = 3520 in2. The edge case is
the same column flush with a slab edge at its +x face: two legs of 34 in at
y = +/-22 in running from x = -22 in to x = 12 in, and a side of 44 in at
x = -22 in.
"""

import pytest
from shapely.geometry import MultiLineString

from structuralcodes.codes.aci318_25 import _moment_transfer as mt
from structuralcodes.codes.aci318_25._critical_section import (
    critical_section_rectangular,
)

IN = 25.4  # mm per in
PSI = 0.006894757293168361  # MPa per psi
LBF = 4.4482216152605  # N per lbf

C = 24.0 * IN
D = 20.0 * IN


@pytest.fixture
def interior():
    """Critical section of the interior column."""
    return critical_section_rectangular(C, C, D)


@pytest.fixture
def edge():
    """Critical section of the edge column, free edge at the +x face."""
    return critical_section_rectangular(C, C, D, edge_distances={'+x': 0.0})


class TestGamma:
    """Eq. (8.4.2.2.2) and Eq. (8.4.4.2.2)."""

    def test_gamma_f_square(self):
        """With b1 = b2: 1 / (1 + 2/3) = 0.600."""
        assert mt.gamma_f(44.0, 44.0) == pytest.approx(0.600, rel=1e-9)

    def test_gamma_f_rectangular(self):
        """With b1 = 32, b2 = 68: 1 / (1 + (2/3) sqrt(32/68)) = 0.6862."""
        assert mt.gamma_f(32.0, 68.0) == pytest.approx(0.6862, rel=1e-4)

    def test_gamma_v(self):
        """With b1 = b2: 1 - 0.600 = 0.400."""
        assert mt.gamma_v(44.0, 44.0) == pytest.approx(0.400, rel=1e-9)

    def test_non_positive_dimension_raises(self):
        """Both dimensions of the section must be positive."""
        with pytest.raises(ValueError):
            mt.gamma_f(0.0, 44.0)


class TestCentroid:
    """Centroid of the critical section."""

    def test_interior(self, interior):
        """A closed symmetric section is centred on the column."""
        x, y = mt.critical_section_centroid(interior)
        assert x == pytest.approx(0.0, abs=1e-9)
        assert y == pytest.approx(0.0, abs=1e-9)

    def test_edge(self, edge):
        """Legs centred at x = -5 in, side at x = -22 in.

        x = (2 x 34 x (-5) + 44 x (-22)) / 112 = -11.679 in.
        """
        x, y = mt.critical_section_centroid(edge)
        assert x / IN == pytest.approx(-11.679, rel=1e-4)
        assert y == pytest.approx(0.0, abs=1e-9)


class TestJc:
    """Property Jc of the critical section, R8.4.4.2.3."""

    def test_interior_square(self, interior):
        """Commentary expression with c1 + d = c2 + d = 44 in, d = 20 in.

        20 x 44^3 / 6 + 44 x 20^3 / 6 + 20 x 44 x 44^2 / 2
        = 283,947 + 58,667 + 851,840 = 1,194,453 in4.
        """
        Jc = mt.Jc(interior, D, 'x')
        assert Jc / IN**4 == pytest.approx(1194453.0, rel=1e-6)

    def test_interior_rectangle(self):
        """12 in x 48 in column, arms along x: b1 = 32 in, b2 = 68 in.

        20 x 32^3 / 6 + 32 x 20^3 / 6 + 20 x 68 x 32^2 / 2 = 848,213 in4.
        """
        section = critical_section_rectangular(12.0 * IN, 48.0 * IN, D)
        Jc = mt.Jc(section, D, 'x')
        assert Jc / IN**4 == pytest.approx(848213.0, rel=1e-6)

    def test_edge_arms_perpendicular_to_edge(self, edge):
        """Parallel axis theorem about the centroid at x = -11.679 in.

        Each leg: 20 x 34^3 / 12 + 34 x 20^3 / 12 + 680 x 6.679^2.
        Side: 880 x 10.321^2. Total 330,755 in4.
        """
        Jc = mt.Jc(edge, D, 'x')
        assert Jc / IN**4 == pytest.approx(330755.0, rel=1e-5)

    def test_edge_arms_parallel_to_edge(self, edge):
        """Arms along y, centroid at y = 0.

        Legs: 2 x 680 x 22^2. Side: 20 x 44^3 / 12 + 44 x 20^3 / 12.
        Total 829,547 in4.
        """
        Jc = mt.Jc(edge, D, 'y')
        assert Jc / IN**4 == pytest.approx(829547.0, rel=1e-5)

    def test_unknown_direction_raises(self, interior):
        """Directions are 'x' and 'y'."""
        with pytest.raises(ValueError):
            mt.Jc(interior, D, 'z')


class TestVuMax:
    """Maximum factored shear stress, 8.4.4.2.1 to 8.4.4.2.3."""

    def test_shear_only(self, interior):
        """Vu = 300 kip: 300,000 / 3520 = 85.23 psi."""
        vu = mt.vu_max(300e3 * LBF, interior, D)
        assert vu / PSI == pytest.approx(85.23, rel=1e-4)

    def test_interior_with_moment(self, interior):
        """Vu = 300 kip, Msc = 200 kip-ft, gamma_v = 0.4.

        0.4 x 2,400,000 x 22 / 1,194,453 = 17.68 psi.
        vu = 85.23 + 17.68 = 102.91 psi.
        """
        moment = 0.4 * 200e3 * 12.0 * LBF * IN
        vu = mt.vu_max(300e3 * LBF, interior, D, gamma_v_Msc_x=moment)
        assert vu / PSI == pytest.approx(102.91, rel=1e-4)

    def test_interior_sign_of_moment_does_not_matter(self, interior):
        """A symmetric section gives the same maximum for either sign."""
        moment = 0.4 * 200e3 * 12.0 * LBF * IN
        vu = mt.vu_max(300e3 * LBF, interior, D, gamma_v_Msc_x=-moment)
        assert vu / PSI == pytest.approx(102.91, rel=1e-4)

    def test_interior_two_directions(self, interior):
        """The same moment in both directions: 85.23 + 2 x 17.68 = 120.59."""
        moment = 0.4 * 200e3 * 12.0 * LBF * IN
        vu = mt.vu_max(
            300e3 * LBF,
            interior,
            D,
            gamma_v_Msc_x=moment,
            gamma_v_Msc_y=moment,
        )
        assert vu / PSI == pytest.approx(120.59, rel=1e-4)

    def test_edge_moment_raising_stress_at_the_free_edge(self, edge):
        """Vu = 100 kip, gamma_v Msc = +50 kip-ft, arms along x.

        vuv = 100,000 / (112 x 20) = 44.64 psi. The ends of the legs at
        the free edge are 12 + 11.679 = 23.679 in from the centroid:
        600,000 x 23.679 / 330,755 = 42.95 psi. vu = 87.60 psi.
        """
        moment = 50e3 * 12.0 * LBF * IN
        vu = mt.vu_max(100e3 * LBF, edge, D, gamma_v_Msc_x=moment)
        assert vu / PSI == pytest.approx(87.60, rel=1e-4)

    def test_edge_moment_raising_stress_at_the_inner_side(self, edge):
        """As above with the moment reversed.

        The inner side is 22 - 11.679 = 10.321 in from the centroid:
        600,000 x 10.321 / 330,755 = 18.72 psi. vu = 63.37 psi.
        """
        moment = -50e3 * 12.0 * LBF * IN
        vu = mt.vu_max(100e3 * LBF, edge, D, gamma_v_Msc_x=moment)
        assert vu / PSI == pytest.approx(63.37, rel=1e-4)


class TestCornerColumn:
    """Section with no axis of symmetry: the product term Jxy.

    400 mm square column with the slab edges flush at its -x and -y faces,
    d = 200 mm. The section is a side of 500 mm at x = 300 from y = -200 to
    300 and a side of 500 mm at y = 300 from x = -200 to 300, bo = 1000 mm,
    centroid at (175, 175).

    Jc is the same in both directions:
    200 x 500 x 125^2 + 200 x 500 x (375^2 - 375 x 125 + 125^2) / 3
    + 200^3 x 500 / 12 = 5.5417e9 mm4.
    Jxy = 2 x 200 x 500 x 125 x (-125) = -3.125e9 mm4.
    Jx Jy - Jxy^2 = 2.0944e19 mm8.
    """

    M = 100e6  # N mm

    @pytest.fixture
    def corner(self):
        """Critical section of the corner column."""
        return critical_section_rectangular(
            400.0, 400.0, 200.0, edge_distances={'-x': 0.0, '-y': 0.0}
        )

    def test_jc(self, corner):
        """Jc = 5.5417e9 mm4 in both directions."""
        assert mt.Jc(corner, 200.0, 'x') == pytest.approx(5.5417e9, rel=1e-4)
        assert mt.Jc(corner, 200.0, 'y') == pytest.approx(5.5417e9, rel=1e-4)

    def test_jxy(self, corner):
        """Jxy = -3.125e9 mm4."""
        assert mt.Jxy(corner, 200.0) == pytest.approx(-3.125e9, rel=1e-9)

    def test_jxy_is_zero_with_an_axis_of_symmetry(self, interior, edge):
        """Interior and edge sections have no product term."""
        assert mt.Jxy(interior, D) == pytest.approx(0.0, abs=1e-6)
        assert mt.Jxy(edge, D) == pytest.approx(0.0, abs=1e-6)

    def test_moment_raising_stress_at_the_inner_corner(self, corner):
        """Mx = +100 kN m, Vu = 0.

        Slope along x: 100e6 x 5.5417e9 / 2.0944e19 = 0.026459 MPa/mm.
        Slope along y: 100e6 x 3.125e9 / 2.0944e19 = 0.014921 MPa/mm.
        At the corner (300, 300), 125 mm from the centroid both ways:
        (0.026459 + 0.014921) x 125 = 5.172 MPa. Mx c / Jc alone gives
        100e6 x 125 / 5.5417e9 = 2.256 MPa.
        """
        vu = mt.vu_extrema(0.0, corner, 200.0, gamma_v_Msc_x=self.M).maximum
        assert vu == pytest.approx(5.172, rel=1e-3)

    def test_moment_raising_stress_at_the_free_end(self, corner):
        """Mx = -100 kN m, Vu = 0.

        At the free end (-200, 300), -375 mm and +125 mm from the centroid:
        0.026459 x 375 - 0.014921 x 125 = 8.057 MPa. Mx c / Jc alone gives
        100e6 x 375 / 5.5417e9 = 6.767 MPa, 19% less.
        """
        vu = mt.vu_max(0.0, corner, 200.0, gamma_v_Msc_x=-self.M)
        assert vu == pytest.approx(8.057, rel=1e-3)

    def test_stress_is_in_equilibrium_with_the_moments(self, corner):
        """The distribution returns Mx about one axis and zero about the other.

        The slopes a along x and b along y are recovered from the two
        maxima, then a Jx + b Jxy must equal Mx and a Jxy + b Jy must
        be zero.
        """
        j = mt.Jc(corner, 200.0, 'x')
        jxy = mt.Jxy(corner, 200.0)
        # Maximum for +M is at (300, 300): (a + b) x 125.
        # Maximum for -M is at (-200, 300): 375 a - 125 b.
        s1 = mt.vu_extrema(0.0, corner, 200.0, gamma_v_Msc_x=self.M).maximum
        s2 = mt.vu_max(0.0, corner, 200.0, gamma_v_Msc_x=-self.M)
        a = (s1 + s2) / 500.0
        b = s1 / 125.0 - a
        assert a * j + b * jxy == pytest.approx(self.M, rel=1e-9)
        assert a * jxy + b * j == pytest.approx(0.0, abs=1e-6 * self.M)

    def test_section_on_one_line_raises(self):
        """A single side cannot resist moment in its own plane."""
        line = MultiLineString([[(0.0, 0.0), (300.0, 300.0)]])
        with pytest.raises(ValueError):
            mt.vu_max(0.0, line, 200.0, gamma_v_Msc_x=self.M)
