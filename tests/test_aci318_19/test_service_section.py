"""Analytical checks of service section properties."""

from math import sqrt

import pytest
from shapely.geometry import box

from structuralcodes.codes import aci318_19 as aci
from structuralcodes.sections import ACISection


@pytest.mark.parametrize('edition', ['318-19', '318-25'])
@pytest.mark.parametrize('shift', [0, 1e6])
@pytest.mark.parametrize('top', [True, False])
def test_rectangle(edition, shift, top):
    """Check translated and reflected sections against a quadratic."""
    y = 50 if top else 450
    section = ACISection(
        box(0, shift, 300, 500 + shift),
        [(150, y + shift, 1200)],
        30,
        420,
        edition=edition,
    )
    p = section.service_properties(
        Ec=25000, compression='top' if top else 'bottom'
    )
    k = 8 * 1200 / 300
    c = sqrt(k**2 + 2 * k * 450) - k
    assert p.y_cracked - shift == pytest.approx(500 - c if top else c)
    assert p.Icr == pytest.approx(100 * c**3 + 9600 * (450 - c) ** 2)
    assert p.Ig == pytest.approx(300 * 500**3 / 12)
    assert p.Mcr == pytest.approx(aci.fr(30) * p.Ig / 250)
    assert p.Itr == pytest.approx(p.Ig + 150000 * 8400 / 158400 * 200**2)
    assert p.y_transformed - shift == pytest.approx(
        (150000 * 250 + 8400 * y) / 158400
    )


def test_compression_steel():
    """A 100 mm trial depth balances compression concrete and two layers."""
    area = (300 * 100**2 / 2 + 7 * 600 * 60) / (8 * 350)
    section = ACISection(
        box(0, 0, 300, 500), [(150, 460, 600), (150, 50, area)], 30, 420
    )
    p = section.service_properties(Ec=25000)
    assert p.y_cracked == pytest.approx(400)
    assert p.Icr == pytest.approx(
        300 * 100**3 / 3 + 7 * 600 * 60**2 + 8 * area * 350**2
    )


def test_void_and_split():
    """A hollow section and open U give two compressed webs."""
    for height in [450, 500]:
        shape = box(0, 0, 400, 500).difference(box(100, 50, 300, height))
        # Bottom compression below the slot uses the full width.
        section = ACISection(shape, [(50, 460, 600), (350, 460, 600)], 30, 420)
        p = section.service_properties(Ec=25000, compression='bottom')
        depth = p.y_cracked
        assert 50 < depth < 450
        assert 400 * depth**2 / 2 - 200 * (
            depth - 50
        ) ** 2 / 2 == pytest.approx(9600 * (460 - depth))
        assert p.Icr == pytest.approx(
            (400 * depth**3 - 200 * (depth - 50) ** 3) / 3
            + 9600 * (460 - depth) ** 2
        )
        if height == 500:
            reverse = ACISection(
                shape, [(50, 40, 600), (350, 40, 600)], 30, 420
            )
            split = reverse.service_properties(Ec=25000)
            c = 500 - split.y_cracked
            assert 200 * c**2 / 2 == pytest.approx(9600 * (460 - c))
            assert split.Icr == pytest.approx(
                200 * c**3 / 3 + 9600 * (460 - c) ** 2
            )
        if height == 450:
            assert p.Ig == pytest.approx((400 * 500**3 - 200 * 400**3) / 12)


@pytest.mark.parametrize('modulus', [0, 200000, float('nan')])
def test_invalid_modulus(modulus):
    """Reject nonphysical modular ratios."""
    section = ACISection(box(0, 0, 300, 500), [(150, 50, 500)], 30, 420)
    with pytest.raises(ValueError):
        section.service_properties(Ec=modulus)
