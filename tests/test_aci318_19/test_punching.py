"""Hand calculations in psi for ACI 318-19 reinforced punching."""

import math

import pytest

from structuralcodes.codes import aci318_19 as aci

PSI = aci.PSI_TO_MPA


@pytest.mark.parametrize(
    ('kind', 'factor', 'cap'), [('stud', 3, 8), ('stirrup', 2, 6)]
)
def test_stress_ceiling(kind, factor, cap):
    """Check equality and overload for each system."""
    limit = cap * 0.75 * 60 * PSI

    def check(vu):
        return aci.punching_demand(
            vu, 3600 * PSI, 200, 2200, 1, 40, reinforcement=kind
        )

    result = check(limit)
    assert result.vc == pytest.approx(factor * 60 * PSI)
    assert result.vs_required == pytest.approx((cap - factor) * 60 * PSI)
    assert result.vu_limit == pytest.approx(limit)
    assert result.within_limit
    assert not check(limit * 1.00001).within_limit
    assert check(0).vs_required == 0


@pytest.mark.parametrize(
    ('beta', 'ratio', 'coef'), [(8, 12, 2.5), (1, 80, 2.25)]
)
def test_stud_reductions(beta, ratio, coef):
    """Exercise aspect and perimeter limits on a deep slab."""
    d = 762
    fc = 6400 * PSI
    value = aci.punching_demand(
        1,
        fc,
        d,
        d * ratio,
        beta,
        20,
        reinforcement='stud',
        lambda_concrete=0.8,
    )
    unit = 80 * PSI * 0.8 / math.sqrt(2)
    assert value.vc == pytest.approx(coef * unit)
    assert aci.vc_outer(fc, d, 0.8) == pytest.approx(2 * unit)
    assert value.vu_limit == pytest.approx(480 * PSI)


@pytest.mark.parametrize(
    'change',
    [
        dict(vu=-1),
        dict(d=0),
        dict(fc=80),
        dict(phi=1),
        dict(beta=0.8),
        dict(bo=math.nan),
        dict(alpha_s=3),
        dict(reinforcement='other'),
    ],
)
def test_invalid_input(change):
    """Reject invalid material, demand and geometry."""
    args = dict(
        vu=1, fc=30, d=200, bo=2100, beta=1, alpha_s=40, reinforcement='stud'
    )
    with pytest.raises(ValueError):
        aci.punching_demand(**(args | change))
