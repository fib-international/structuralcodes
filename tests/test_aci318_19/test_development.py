"""Hand checks of ACI 318-19 §25.4 in inch-pound units."""

import pytest

from structuralcodes.codes import aci318_19 as aci

INCH = aci.IN_TO_MM
FC = 3600 * aci.PSI_TO_MPA
B = aci.BarDevelopment(8, 60, FC)
D = aci.BondDetail


@pytest.mark.parametrize(
    ('size', 'length'), [(6, 30), (7, 43.75), (8, 50), (9, 56.4), (11, 70.5)]
)
def test_table_size(size, length):
    """Do not apply the small-size factor twice."""
    bar = aci.BarDevelopment(size, 60, FC)
    assert bar.tension(D(bar.db, 2 * bar.db)) / INCH == pytest.approx(length)
    assert bar.tension(D(bar.db, bar.db)) / INCH == pytest.approx(1.5 * length)
    assert bar.tension(
        D(bar.db, bar.db, minimum_ties=True)
    ) / INCH == pytest.approx(length)


@pytest.mark.parametrize(
    ('cover', 'gap', 'top', 'factor'),
    [
        (3, 6, False, 1.2),
        (2.99, 6, False, 1.5),
        (3, 5.99, False, 1.5),
        (2, 3, True, 1.7),
        (3, 6, True, 1.56),
    ],
)
def test_coating(cover, gap, top, factor):
    """Check both epoxy thresholds and the product cap."""
    bar = aci.BarDevelopment(8, 60, FC, epoxy=True, lightweight=True)
    assert bar.tension(
        D(cover * INCH, gap * INCH, top)
    ) / INCH == pytest.approx(50 * factor / 0.75)


def test_detailed():
    """Check both definitions of cb and the confinement ceiling."""
    for cover, gap in [(1, 5), (3, 2)]:
        assert B.tension(
            D(cover * INCH, gap * INCH), method='detailed'
        ) / INCH == pytest.approx(50)
    k = aci.transverse_index(300, 100, 3)
    assert k == 40
    assert B.tension(
        D(INCH, 2 * INCH, Ktr=k), method='detailed'
    ) / INCH == pytest.approx(30)
    small = aci.BarDevelopment(6, 60, FC)
    assert small.tension(
        D(50, 100), method='detailed'
    ) / INCH == pytest.approx(18)


@pytest.mark.parametrize(('grade', 'factor'), [(80, 1.15), (100, 1.3)])
def test_high_grade(grade, factor):
    """The transverse index is mandatory below six inches on centre."""
    bar = aci.BarDevelopment(8, grade, FC)
    with pytest.raises(ValueError, match='Ktr'):
        bar.tension(D(50, 120))
    for detail in [D(50, 120, Ktr=INCH / 2), D(50, 5 * INCH)]:
        assert bar.tension(detail) / INCH == pytest.approx(
            grade * 1000 * factor / 1200
        )


def test_floors_and_compression():
    """Exercise strength cap, minimum lengths and lightweight factor."""
    bar = aci.BarDevelopment(3, 40, 100)
    assert bar.tension(D(40, 80)) / INCH == pytest.approx(12)
    assert bar.compression() / INCH == pytest.approx(8)
    assert aci.BarDevelopment(8, 60, 100).tension(
        D(40, 80)
    ) / INCH == pytest.approx(30)
    assert aci.BarDevelopment(
        8, 60, 100
    ).compression() / INCH == pytest.approx(18)
    assert B.compression(confined=True) / INCH == pytest.approx(15)
    assert aci.BarDevelopment(
        8, 60, FC, lightweight=True
    ).compression() / INCH == pytest.approx(20 / 0.75)


@pytest.mark.parametrize(
    'call',
    [
        lambda: aci.BarDevelopment(12, 60, 30),
        lambda: aci.BarDevelopment(6, 75, 30),
        lambda: D(10, 0),
        lambda: D(20, 30, Ktr=-1),
        lambda: aci.transverse_index(10, 20, 0),
        lambda: B.tension(D(30, 40), method='unknown'),
    ],
)
def test_invalid(call):
    """Reject ambiguous or unusable inputs."""
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize(
    'call',
    [
        lambda: D(50, 50, minimum_ties='false'),
        lambda: B.compression(confined='no'),
        lambda: aci.standard_hook(
            B, 90, side_cover=75, spacing=200, inside_core='false'
        ),
    ],
)
def test_detail_flags(call):
    """Text imported from schedules must not confer favourable reductions."""
    with pytest.raises(ValueError, match='boolean'):
        call()
