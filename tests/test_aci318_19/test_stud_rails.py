"""Independent strength and spacing checks for uniform rails."""

from dataclasses import replace

import pytest

from structuralcodes.codes import aci318_19 as aci

PSI = aci.PSI_TO_MPA
RAIL = aci.StudRail(
    av=600,
    fyt=400,
    first=100,
    spacing=150,
    lines=4,
    parallel_gap=400,
    height=190,
)


def check(rail=RAIL, vu=270, outer=90):
    """Use a 3600 psi slab with a 200 mm effective depth."""
    return aci.check_stud_rails(
        rail,
        vu=vu * PSI,
        vu_outer=outer * PSI,
        fc=3600 * PSI,
        d=200,
        bo=2400,
        beta=1,
        alpha_s=40,
        h=250,
        flexural_cover=25,
        rail_cover=25,
        bar_diameter=20,
    )


def test_installed():
    """At the spacing transition the wider pitch remains eligible."""
    result = check()
    assert result.max_spacing == 150
    assert result.min_height == 190
    assert result.vs == pytest.approx(2 / 3)
    assert result.av_required == pytest.approx(180 * PSI * 900)
    assert result.inner_ratio > 1
    assert result.violations == ('inner strength',)
    assert RAIL.extent == 550
    assert check(replace(RAIL, av=1200)).violations == ()


def test_ceiling():
    """Excess steel cannot cure overstress or an inadequate outer section."""
    result = check(replace(RAIL, av=2400, spacing=100), 361, 91)
    assert result.inner_capacity == pytest.approx(360 * PSI)
    assert result.outer_ratio == pytest.approx(91 / 90)
    assert result.violations == (
        'stress ceiling',
        'inner strength',
        'outer strength',
    )


@pytest.mark.parametrize(
    ('change', 'issue'),
    [
        ({'first': 101}, 'first line'),
        ({'parallel_gap': 401}, 'parallel spacing'),
        ({'height': 189}, 'assembly height'),
        ({'height': 230}, 'rail cover'),
        ({'spacing': 151}, 'line spacing'),
    ],
)
def test_detail(change, issue):
    """Each violated dimension is identified independently."""
    assert check(replace(RAIL, **change), vu=150).violations == (issue,)


def test_high_demand():
    """Above the threshold, halve d for spacing and test equality."""
    assert 'line spacing' in check(vu=270.01).violations
    assert (
        check(replace(RAIL, spacing=100, av=1000), vu=270.01).violations == ()
    )


@pytest.mark.parametrize(
    'change',
    [{'lines': 1}, {'lines': 2.5}, {'av': 0}, {'fyt': 460}, {'spacing': -2}],
)
def test_invalid(change):
    """Reject invalid pitches, area, line counts and out-of-scope grades."""
    with pytest.raises(ValueError):
        check(replace(RAIL, **change))


def test_required_extent():
    """Scan discrete layouts even if a later layout fails again."""

    def evaluate(rail):
        return check(
            rail, vu=150, outer={2: 120, 3: 95, 4: 80, 5: 110}[rail.lines]
        )

    start = replace(RAIL, lines=2)
    assert aci.required_stud_rail(start, 3, evaluate) is None
    rail, result = aci.required_stud_rail(start, 5, evaluate)
    assert rail.extent == 550
    assert result.outer_ratio == pytest.approx(80 / 90)
    with pytest.raises(ValueError):
        aci.required_stud_rail(start, 1, evaluate)
