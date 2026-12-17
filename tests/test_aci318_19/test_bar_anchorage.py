"""ACI 318-19 standard bend dimensions, hook and head checks."""

import pytest

from structuralcodes.codes import aci318_19 as aci

INCH = aci.IN_TO_MM
FC = 3600 * aci.PSI_TO_MPA
B = aci.BarDevelopment(8, 60, FC)


@pytest.mark.parametrize(
    ('size', 'bend'), [(3, 6), (8, 6), (9, 8), (11, 8), (14, 10), (18, 10)]
)
def test_bend(size, bend):
    """Check both angle options at size transitions."""
    bar = aci.BarDevelopment(size, 60, FC)
    for angle in (90, 180):
        hook = aci.standard_hook(bar, angle, side_cover=200, spacing=400)
        assert hook.bend_diameter == pytest.approx(bend * bar.db)
        tail = 12 * bar.db if angle == 90 else max(4 * bar.db, 63.5)
        assert hook.extension == pytest.approx(tail)


def test_hook():
    """For No. 8 at 3600 psi the concrete multiplier is 0.84."""
    expected = 60000 * 0.84 / (55 * 60)

    def length(**kw):
        return (
            aci.standard_hook(B, 90, side_cover=63.5, **kw).development / INCH
        )

    assert length(spacing=6 * INCH, inside_core=True) == pytest.approx(
        expected
    )
    assert length(spacing=5 * INCH) == pytest.approx(expected * 1.6 * 1.25)
    assert length(spacing=5 * INCH, confinement_ratio=0.4) == pytest.approx(
        expected * 1.25
    )
    bar = aci.BarDevelopment(3, 40, 80)
    assert aci.standard_hook(
        bar, 180, side_cover=100, spacing=200
    ).development == pytest.approx(6 * INCH)


@pytest.mark.parametrize(
    ('pitch', 'first'), [(None, None), (77, 50), (75, 51)]
)
def test_discontinuous(pitch, first):
    """Enforce ties only with both covers below the threshold."""
    with pytest.raises(ValueError, match='ties'):
        aci.standard_hook(
            B,
            90,
            side_cover=50,
            spacing=150,
            end_cover=50,
            tie_spacing=pitch,
            first_tie=first,
        )
    aci.standard_hook(
        B,
        90,
        side_cover=50,
        spacing=150,
        end_cover=50,
        tie_spacing=3 * INCH,
        first_tie=2 * INCH,
    )
    aci.standard_hook(B, 90, side_cover=50, spacing=150, end_cover=63.5)


def head(**kwargs):
    """Place the bar at the minimum geometric limits."""
    args = dict(
        net_bearing_area=4 * B.area,
        clear_cover=2 * INCH,
        side_cover=63.5,
        spacing=3 * INCH,
        qualified=True,
    )
    return (
        aci.headed_development(kwargs.pop('bar', B), **(args | kwargs)) / INCH
    )


def test_head():
    """Check the joint tie threshold and location factors separately."""
    assert head() == pytest.approx(11.2 * 1.6 * 1.25)
    assert head(spacing=6 * INCH) == pytest.approx(11.2 * 1.25)
    assert head(
        beam_column_joint=True, parallel_ratio=0.3, inside_core=True
    ) == pytest.approx(11.2)


@pytest.mark.parametrize(
    'change',
    [
        dict(qualified=False),
        dict(spacing=75),
        dict(net_bearing_area=3.99 * B.area),
        dict(clear_cover=50),
        dict(parallel_ratio=0.3),
        dict(bar=aci.BarDevelopment(8, 60, FC, lightweight=True)),
        dict(bar=aci.BarDevelopment(14, 60, FC)),
    ],
)
def test_ineligible(change):
    """No length should be returned for ineligible heads."""
    with pytest.raises(ValueError):
        head(**change)
