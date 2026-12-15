"""Polygon checks independent of the offset operation."""

from math import sqrt

import pytest
from shapely.geometry import Point, box

from structuralcodes.codes import aci318_19 as aci

TIPS = [
    (i * x, j * y)
    for x, y in [(400, 200), (200, 400)]
    for i in (-1, 1)
    for j in (-1, 1)
]
FLAT = 400 + 200 * (sqrt(2) - 1)
FULL = 4 * (FLAT + sqrt(2) * (500 - FLAT / 2))


def outer(tips=TIPS, **kwargs):
    """Use a square support with two rails per face."""
    return aci.outer_critical_section(400, 400, 200, tips, **kwargs)


def test_interior():
    """Each diagonal and flat clears its adjacent tips by 100 mm."""
    section = outer()
    assert section.length == pytest.approx(FULL)
    for tip in TIPS:
        assert section.distance(Point(tip)) == pytest.approx(100)
    assert aci.critical_section_centroid(section) == pytest.approx(
        (0, 0), abs=1e-10
    )
    assert outer([(475, 200), *TIPS[1:]]).length > FULL


@pytest.mark.parametrize('corner', [False, True])
def test_edge(corner):
    """Remove rails facing beyond a joint and clip without closing."""
    y0 = -225 if corner else -800
    tips = [(x, y) for x, y in TIPS if x > -225 and y > y0]
    section = outer(tips, slab=box(-225, y0, 900, 900))
    expected = FULL / 4 + 450 if corner else FULL / 2 + 450
    assert section.length == pytest.approx(expected)
    assert section.bounds[:2] == pytest.approx(
        (-225, -225 if corner else -500)
    )
    assert aci.vu_max(0, section, 200, 1e7, -2e7) == pytest.approx(
        aci.vu_max(0, section, 200, -1e7, 2e7)
    )


def test_shadow():
    """A 1 in 10 slope removes 100 mm at x=500. Exactly 4h is exempt."""
    assert outer(
        openings=[box(600, -60, 700, 60)], h=250
    ).length == pytest.approx(FULL - 100)
    assert outer(
        openings=[box(1200, -60, 1300, 60)], h=250
    ).length == pytest.approx(FULL)


@pytest.mark.parametrize(
    'kwargs',
    [
        dict(tips=[]),
        dict(tips=[(0, 0)]),
        dict(tips=TIPS * 2),
        dict(slab=box(-300, -300, 300, 300)),
        dict(openings=[box(390, 190, 410, 210)], h=230),
        dict(openings=[box(600, 0, 700, 50)]),
    ],
)
def test_invalid(kwargs):
    """Reject absent tips, clashes and missing thickness."""
    with pytest.raises(ValueError):
        outer(**kwargs)


def test_distant_void():
    """A physical gap has no concrete even beyond the 4h shadow cutoff."""
    tips = [
        (i * x, j * y)
        for x, y in [(1200, 200), (200, 1200)]
        for i in (-1, 1)
        for j in (-1, 1)
    ]
    section = outer(tips, openings=[box(1250, -50, 1350, 50)], h=250)
    assert section.length == pytest.approx(outer(tips).length - 100)


def test_combined_reductions():
    """Overlap two shadows on the surviving face of a corner section."""
    tips = [(400, -200), (400, 200), (200, 400), (-200, 400)]
    slab = box(-225, -225, 1000, 1000)
    holes = [box(600, 0, 700, 60), box(600, 30, 700, 120)]
    section = outer(tips, slab=slab, openings=holes, h=250)
    assert section.length == pytest.approx(FULL / 4 + 450 - 100)
    assert aci.vu_max(0, section, 200, 3e6, 1e6) == pytest.approx(
        aci.vu_max(0, section, 200, -3e6, -1e6)
    )
