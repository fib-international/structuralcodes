"""Independent section checks in mm, N and MPa."""

import math

import pytest
from shapely.affinity import translate
from shapely.geometry import box

from structuralcodes.sections import ACISection


def test_slab_nominal():
    """The Whitney resultant balances two yielded 16 mm bars."""
    section = ACISection(
        box(0, 0, 305, 254),
        [(100, 27, 64 * math.pi), (205, 27, 64 * math.pi)],
        fc=27.58,
        fy=420,
    )
    result = section.solve()
    assert result.Pn == pytest.approx(0, abs=1e-4)
    assert result.Mx == pytest.approx(36.34380e6, rel=1e-6)
    assert result.My == pytest.approx(0, abs=1e-4)
    assert result.eps_t > 0.0051
    assert result.phi == 0.90


def test_column_editions():
    """4 ksi, 60 ksi tied section at c = 140 mm, compression positive."""
    psi = 0.006894757293168361
    for edition, phi in [('318-19', 0.87044335), ('318-25', 0.76938731)]:
        section = ACISection(
            box(0, 0, 400, 400),
            [(200, 360, 1600), (200, 40, 1600)],
            fc=4000 * psi,
            fy=60000 * psi,
            Es=29e6 * psi,
            edition=edition,
        )
        state = section.at_depth(140)
        assert state.Pn == pytest.approx(1078340.04)
        assert state.phi == pytest.approx(phi)
        assert section.solve(state.Pn).c == pytest.approx(140)


def test_compression_plateau_and_limits():
    """Net concrete and steel give 5342.4 kN for a fully compressed section."""
    section = ACISection(
        box(0, 0, 400, 400), [(200, 360, 1600), (200, 40, 1600)], 30, 420
    )
    assert section.Po == pytest.approx(5342400)
    state = section.at_depth(2000)
    assert state.Pn == pytest.approx(section.Po)
    assert state.design == pytest.approx(
        (0.65 * 0.8 * 5342400, 0, 0), abs=1e-6
    )
    assert state.edition == '318-19'
    for target in (section.Po + 1, -3200 * 420, float('nan')):
        with pytest.raises(ValueError):
            section.solve(target)


def test_cut_through_bar():
    """A diametral cut displaces a semicircle with Q = 2 r^3 / 3."""
    area = 100 * math.pi
    section = ACISection(box(0, 0, 200, 300), [(110, 225, area)], 25, 420)
    state = section.at_depth(75 / 0.85)
    concrete = 0.85 * 25 * 200 * 75
    net = area * (90 - 0.85 * 25 / 2)
    assert state.Pn == pytest.approx(concrete + net)
    assert state.Mx == pytest.approx(
        concrete * 112.5 + net * 75 - 0.85 * 25 * 2000 / 3
    )
    assert state.My == pytest.approx(-10 * net)
    assert section.solve(state.Pn).c == pytest.approx(75 / 0.85)


def test_hole_and_translation():
    """A central void removes 100 x 50 mm in the 150 mm block."""
    geometry = box(0, 0, 300, 300).difference(box(100, 100, 200, 200))
    section = ACISection(geometry, [(150, 30, 400)], 25, 420)
    # At 270 mm depth the elastic stress is 600(270/c - 1) = 318 MPa.
    state = section.at_depth(150 / 0.85)
    assert state.Pn == pytest.approx(0.85 * 25 * 40000 - 318 * 400)
    assert state.Mx == pytest.approx(
        0.85 * 25 * (45000 * 75 - 5000 * 25) + 318 * 400 * 120
    )

    shifted = ACISection(
        translate(geometry, 350, -100), [(500, -70, 400)], 25, 420
    )
    assert shifted.solve(state.Pn).design == pytest.approx(
        state.design, abs=1e-5
    )


@pytest.mark.parametrize('area,moment', [(140, 13.12533), (4000, 165.78)])
def test_reinforcement_extremes(area, moment):
    """Light steel exceeds 5% strain and heavy steel remains elastic."""
    section = ACISection(
        box(0, 0, 305, 254),
        [(100, 27, area / 2), (205, 27, area / 2)],
        30,
        420,
    )
    state = section.solve()
    assert state.Mx / 1e6 == pytest.approx(moment, rel=0.005)
    assert abs(state.Pn) < 1e-4
    if area == 140:
        assert state.eps_t > 0.05
    else:
        assert state.eps_t < 0.0021
        assert state.Mx == pytest.approx(
            200000 * area * state.eps_t * (227 - state.a / 2)
        )


@pytest.mark.parametrize(
    'bars', [[], [(5, 5, 500)], [(50, 50, 0)], [(30, 30, 300), (40, 30, 300)]]
)
def test_invalid_reinforcement(bars):
    """Reject missing, outside and overlapping reinforcement."""
    with pytest.raises(ValueError):
        ACISection(box(0, 0, 100, 100), bars, 30, 420)
