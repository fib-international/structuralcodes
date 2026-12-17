"""Public API and differences between ACI 318-19 and 318-25."""

import math

import pytest
from shapely.affinity import rotate
from shapely.geometry import MultiLineString, box

from structuralcodes.codes import aci318_19 as old
from structuralcodes.codes import aci318_25 as new
from structuralcodes.codes import set_design_code
from structuralcodes.geometry import (
    CompoundGeometry,
    PointGeometry,
    SurfaceGeometry,
)
from structuralcodes.materials.concrete import create_concrete
from structuralcodes.materials.reinforcement import create_reinforcement
from structuralcodes.sections import ACISection


@pytest.mark.parametrize('code', [old, new])
def test_factories(code):
    """Exercise both registered editions through global selection."""
    set_design_code(code)
    try:
        concrete = create_concrete(fck=30, constitutive_law='whitneyblock')
        steel = create_reinforcement(fyk=420, Es=200000, ftk=550, epsuk=0.05)
        surface = SurfaceGeometry(box(0, 0, 300, 300), concrete)
        bar = PointGeometry((150, 30), 20, steel)
        geom = CompoundGeometry([surface, bar])
        assert ACISection.from_geometry(geom).edition == code.__title__[4:]
        assert concrete.gross_modulus == pytest.approx(code.Ec(30))
        other = create_reinforcement(
            fyk=420,
            Es=200000,
            ftk=550,
            epsuk=0.05,
            design_code='aci318_19' if code is new else 'aci318_25',
        )
        wrong = PointGeometry((150, 30), 20, other)
        with pytest.raises(ValueError, match='edition'):
            ACISection.from_geometry(CompoundGeometry([surface, wrong]))
        set_design_code(code)
        assert concrete.constitutive_law.get_stress(-0.003) == -25.5
        assert concrete.constitutive_law.__marin__((-0.003, 0)) == (
            None,
            [(-25.5,)],
        )
        assert steel.fyd() == 420
        with pytest.raises(NotImplementedError):
            create_concrete(fck=30, existing=True)
        with pytest.raises(ValueError):
            create_concrete(fck=30, gamma_c=1.5)
    finally:
        set_design_code(None)


def test_size_equation_and_floor_are_independent():
    """At 30 in depth the two readings give sqrt(0.5) and 0.5."""
    d = 762
    printed = {'size_effect': '318-25-printed'}
    assert old.lambda_s(d) == pytest.approx(math.sqrt(0.5))
    assert new.lambda_s(d) == old.lambda_s(d)
    assert new.lambda_s(d, **printed) == 0.5
    for func, args in [
        ('vc_two_way', (30, d, 5000, 1, 40)),
        ('Vc_detailed', (30, 300, d, 0.03)),
    ]:
        reference = getattr(old, func)(*args)
        assert getattr(new, func)(*args) == pytest.approx(reference)
        assert getattr(new, func)(*args, **printed) == pytest.approx(
            reference / math.sqrt(2)
        )
    low = (30, 300, d, 0.001)
    assert old.Vc_detailed(*low) < new.Vc_detailed(*low)
    assert old.Vc_detailed(*low) == new.Vc_detailed(
        *low, apply_lower_bound=False
    )
    with pytest.raises(ValueError):
        new.lambda_s(d, size_effect='unknown')


@pytest.mark.parametrize('code', [old, new])
def test_signed_envelope(code):
    """Reversing the moment exchanges the signed extrema."""
    perimeter = code.critical_section_rectangular(
        400, 400, 200, {'-x': 0, '-y': 0}
    )
    result = code.vu_extrema(0, perimeter, 200, 1e8)
    assert result.at_min == (-200, 300)
    assert result.minimum == pytest.approx(-8.057029)
    assert result.maximum == pytest.approx(5.172414)
    for sign in [1, -1]:
        assert code.vu_max(0, perimeter, 200, sign * 1e8) == pytest.approx(
            8.057029
        )
    turned = rotate(perimeter, 90, origin=(0, 0))
    assert code.vu_max(0, turned, 200, 0, 1e8) == pytest.approx(
        result.magnitude
    )
    line = MultiLineString([[(0, 0), (500, 0)]])
    with pytest.raises(ValueError):
        code.vu_max(0, line, 200, 0, 1e8)
    cuts = [
        rotate(box(400, -400, 500, 400), a, origin=(0, 0))
        for a in range(0, 360, 90)
    ]
    with pytest.raises(ValueError):
        code.critical_section_rectangular(400, 400, 200, openings=cuts, h=250)


def test_axial_interpolation_endpoints():
    """The 2025 cap modifies only its specified interval."""
    for p, expected in [
        (99, 0.90),
        (100, 0.90),
        (200, 0.775),
        (300, 0.65),
        (301, 0.90),
    ]:
        assert new.phi_flexure(
            0.006, 420, Pn=p, Pn_bal=300, fcAg=1000
        ) == pytest.approx(expected)
    with pytest.raises(ValueError):
        new.phi_flexure(0.006, 420, Pn=100)


@pytest.mark.parametrize('code', [old, new])
def test_member_scope(code):
    """Prevent yield assumptions and support offsets outside their scope."""
    with pytest.raises(ValueError, match='yield'):
        code.Mn_singly_reinforced(4000, 420, 30, 305, 227)
    with pytest.raises(ValueError, match='tension-controlled'):
        code.As_required(120e6, 0.9, 420, 30, 305, 227)
    assert (
        code.shear_critical_section_offset(
            220,
            reaction_compresses=True,
            top_loading=True,
            concentrated_load_between=True,
        )
        == 0
    )
    assert code.As_min_beam(28, 690, 300, 500) == pytest.approx(375)
    assert code.beta1(7000 * code.PSI_TO_MPA) == pytest.approx(0.70)


def test_doubly_reinforced_compatibility():
    """Compare the two-layer solution with eight explicitly located bars."""
    bars = [
        (x, y, 800 if y == 40 else 400)
        for x in (50, 150, 250, 350)
        for y in (40, 360)
    ]
    sec = ACISection(box(0, 0, 400, 400), bars, 30, 420)
    state = sec.solve()
    assert state.a > 40 + math.sqrt(400 / math.pi)
    assert old.Mn_doubly_reinforced(
        3200, 1600, 420, 420, 30, 400, 360, 40
    ) == pytest.approx(state.Mx)


@pytest.mark.parametrize('code', [old, new])
def test_minimum_beam_shear_trigger(code):
    """4000 psi, 12 x 20 in gives 11.384 kip at phi 0.75."""
    args = (4000 * code.PSI_TO_MPA, 304.8, 508)
    kip = code.KIP_TO_N
    assert not code.beam_min_shear_required(11 * kip, *args)
    assert code.beam_min_shear_required(-12 * kip, *args)
    assert not code.beam_min_shear_required(
        12 * kip, *args, table_exception=True, Vc=20 * kip
    )
    assert code.beam_min_shear_required(
        16 * kip, *args, table_exception=True, Vc=20 * kip
    )
    with pytest.raises(ValueError):
        code.beam_min_shear_required(12 * kip, *args, table_exception=True)
