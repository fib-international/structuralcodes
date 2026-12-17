"""Hand checks of ACI 318-19 service moments and sustained loads."""

import math

import pytest
from shapely.geometry import box

from structuralcodes.codes import aci318_19 as aci
from structuralcodes.sections import ACISection


@pytest.mark.parametrize('moment', [0, 1.99, 2, -2])
def test_threshold(moment):
    """The gross branch includes the reduced cracking threshold."""
    assert aci.effective_inertia(100, 20, 3, moment) == 100


def test_cracked():
    """At double the threshold the denominator is 0.8."""
    for moment in [4, -4]:
        assert aci.effective_inertia(100, 20, 3, moment) == pytest.approx(25)
    values = [
        aci.effective_inertia(100, 20, 3, m) for m in [2, 2.001, 4, 12, 1e10]
    ]
    assert values == sorted(values, reverse=True)
    assert values[-1] == pytest.approx(20)
    assert aci.average_inertia(100, 20, 30) == 50
    assert aci.average_inertia(100, 30) == 65


@pytest.mark.parametrize(
    ('support', 'coef'),
    [
        ('simple', 5 / 384),
        ('fixed', 1 / 384),
        ('cantilever', 1 / 8),
        ('propped', 0.005416121606),
    ],
)
def test_elastic(support, coef):
    """Peak displacements scale with load and the fourth power of length."""
    for load in [-5, 0, 5]:
        actual = aci.uniform_deflection(
            load, 4000, 25000, 1e8, support=support
        )
        assert actual == pytest.approx(coef * load * 102.4)


@pytest.mark.parametrize(
    ('months', 'factor'), [(3, 1), (6, 1.2), (12, 1.4), (60, 2), (90, 2)]
)
def test_duration(months, factor):
    """Two percent compression steel halves the additional multiplier."""
    assert aci.sustained_factor(months) == factor
    assert aci.long_term_multiplier(0.02, factor) == factor / 2


def test_attachment():
    """Do not double count sustained live or deduct elastic dead twice."""
    result = aci.deflection_history(
        dead=3, sustained=5, full=9, rho_prime=0.02, xi=2, before_attachment=1
    )
    assert result.immediate_live == 6
    assert result.additional == 5
    assert result.total == 14
    assert result.after_attachment == 8


@pytest.mark.parametrize(
    ('case', 'expected'),
    [('floor', 4), ('roof', 8), ('sensitive', 3), ('tolerant', 6)],
)
def test_limits(case, expected):
    """Check physical 2019 span with no projection multiplier."""
    assert aci.deflection_limit(1440, case) == expected


@pytest.mark.parametrize(
    'call',
    [
        lambda: aci.effective_inertia(100, 101, 3, 1),
        lambda: aci.effective_inertia(100, 20, 3, math.inf),
        lambda: aci.average_inertia(10),
        lambda: aci.average_inertia(10, -1),
        lambda: aci.sustained_factor(18),
        lambda: aci.long_term_multiplier(-0.01, 2),
        lambda: aci.deflection_limit(1000, 'other'),
        lambda: aci.uniform_deflection(1, 0, 2, 3, support='simple'),
        lambda: aci.uniform_deflection(1, 1, 2, 3, support='other'),
        lambda: aci.deflection_history(
            dead=1, sustained=2, full=1, rho_prime=0, xi=1
        ),
        lambda: aci.deflection_history(
            dead=1, sustained=2, full=3, rho_prime=0, xi=1, before_attachment=3
        ),
    ],
)
def test_invalid(call):
    """Reject out-of-range properties and unjustified load histories."""
    with pytest.raises(ValueError):
        call()


def test_slab_service_response():
    """A previous full-load stiffness assumption reverses the limit check."""
    section = ACISection(
        box(0, 0, 1000, 250),
        [(x, 45, 200) for x in range(100, 1000, 160)],
        30,
        420,
    )
    props = section.service_properties(Ec=25000)
    assert props.Mcr / 1e6 == pytest.approx(35.5312224)
    assert props.Icr == pytest.approx(271376489.8)

    def response(peak):
        def instant(w):
            moment = max(peak, w) * 4800**2 / 8
            ie = aci.effective_inertia(props.Ig, props.Icr, props.Mcr, moment)
            return aci.uniform_deflection(
                w, 4800, props.Ec, ie, support='simple'
            )

        return aci.deflection_history(
            dead=instant(6),
            sustained=instant(7),
            full=instant(11),
            rho_prime=0,
            xi=aci.sustained_factor(60),
        )

    first, preloaded = response(0), response(11)
    assert first.after_attachment == pytest.approx(7.733607)
    assert preloaded.after_attachment == pytest.approx(10.222774)
    limit = aci.deflection_limit(4800, 'sensitive')
    assert first.after_attachment < limit < preloaded.after_attachment
