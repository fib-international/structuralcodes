"""Boundary checks for lap splices of deformed bars."""

import pytest

from structuralcodes.codes import aci318_19 as aci

INCH = aci.IN_TO_MM
FC = 3600 * aci.PSI_TO_MPA
BAR = aci.BarDevelopment
D = aci.BondDetail(80, 200)


@pytest.mark.parametrize(
    ('ratio', 'fraction', 'kind'),
    [(2, 0.5, 'A'), (1.99, 0.5, 'B'), (2, 0.51, 'B'), (3, 0.33, 'A')],
)
def test_class(ratio, fraction, kind):
    """Both criteria must be satisfied throughout the lap."""
    assert aci.tension_lap_class(ratio, fraction) == kind
    length = aci.tension_lap(
        BAR(8, 60, FC), D, provided_ratio=ratio, fraction_spliced=fraction
    )
    assert length / INCH == pytest.approx(50 if kind == 'A' else 65)


def test_short():
    """Apply the minimum after the class factor, even for Class B."""
    assert aci.tension_lap(BAR(3, 40, FC), D) / INCH == pytest.approx(13)
    assert aci.tension_lap(BAR(3, 40, 80), D) / INCH == pytest.approx(12)
    assert aci.noncontact_limit(500) == 100
    assert aci.noncontact_limit(1000) == pytest.approx(152.4)


def test_unequal():
    """Check both governing bars, including the large bar exception."""
    a, b, c = [BAR(i, 60, FC) for i in (5, 7, 8)]
    assert aci.tension_lap(
        a, D, larger=c, larger_detail=D
    ) / INCH == pytest.approx(50)
    assert aci.tension_lap(
        b, D, larger=c, larger_detail=D
    ) / INCH == pytest.approx(43.75 * 1.3)
    assert aci.compression_lap(
        a, larger=BAR(18, 60, FC)
    ) / INCH == pytest.approx(20 * 2.257)
    assert aci.compression_lap(
        c, larger=BAR(14, 60, FC), larger_confined=True
    ) / INCH == pytest.approx(30)


@pytest.mark.parametrize(
    ('grade', 'expected'),
    [(40, 20), (60, 30), (80, 48), (100, 1.3 * 1.3 * 100000 / 1200)],
)
def test_compression(grade, expected):
    """Above Grade 80 the tension length can govern."""
    assert aci.compression_lap(
        BAR(8, grade, FC), detail=D
    ) / INCH == pytest.approx(expected)


def test_low_strength():
    """The one-third increase also applies to a governing minimum."""
    assert aci.compression_lap(
        BAR(3, 40, 2999 * aci.PSI_TO_MPA)
    ) / INCH == pytest.approx(16)
    assert aci.compression_lap(
        BAR(3, 40, 3000 * aci.PSI_TO_MPA)
    ) / INCH == pytest.approx(12)


@pytest.mark.parametrize(
    'call',
    [
        lambda: aci.tension_lap_class(2, 50),
        lambda: aci.tension_lap_class(0.9, 0.5),
        lambda: aci.noncontact_limit(0),
        lambda: aci.compression_lap(BAR(14, 60, FC)),
        lambda: aci.compression_lap(BAR(8, 80, FC)),
        lambda: aci.compression_lap(
            BAR(8, 80, FC), detail=aci.BondDetail(40, 75)
        ),
        lambda: aci.tension_lap(
            BAR(8, 60, FC), D, larger=BAR(14, 60, FC), larger_detail=D
        ),
        lambda: aci.tension_lap(
            BAR(8, 60, FC), D, larger=BAR(9, 80, FC), larger_detail=D
        ),
    ],
)
def test_invalid(call):
    """Reject prohibited sizes, missing confinement and invalid inputs."""
    with pytest.raises(ValueError):
        call()
