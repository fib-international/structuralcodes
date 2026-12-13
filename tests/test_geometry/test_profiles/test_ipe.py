"""Tests for IPE AA, IPE A and IPE O profiles."""

import json
import math
from pathlib import Path

import pytest
from shapely.testing import assert_geometries_equal

from structuralcodes.geometry import (
    SurfaceGeometry,
)
from structuralcodes.geometry.profiles import (
    IPE,
)
from structuralcodes.materials.basic import (
    ElasticMaterial,
)
from structuralcodes.sections import BeamSection


def load_ipe_profiles_data():
    """Load IPE AA, A and O profiles data from ipe.json file."""
    json_file = Path(__file__).parent / 'ipe.json'
    with open(json_file, 'r') as f:
        profiles_data = []
        for line in f:
            profile_data = json.loads(line.strip())
            profile_name = profile_data['name']
            h_mm = profile_data['h_mm']
            b_mm = profile_data['b_mm']
            tw_mm = profile_data['tw_mm']
            tf_mm = profile_data['tf_mm']
            r_mm = profile_data['r_mm']
            A_cm2 = profile_data['A_cm2']
            Iy_cm4 = profile_data['Iy_cm4']
            Iz_cm4 = profile_data['Iz_cm4']
            Wely_cm3 = profile_data['Wely_cm3']
            Welz_cm3 = profile_data['Welz_cm3']

            profiles_data.append(
                (
                    profile_name,
                    h_mm,
                    b_mm,
                    tw_mm,
                    tf_mm,
                    r_mm,
                    A_cm2,
                    Iy_cm4,
                    Iz_cm4,
                    Wely_cm3,
                    Welz_cm3,
                )
            )
    return profiles_data


@pytest.mark.parametrize(
    (
        'profile_name, h_mm, b_mm, '
        'tw_mm, tf_mm, r_mm, '
        'A_cm2, Iy_cm4, Iz_cm4, '
        'Wely_cm3, Welz_cm3'
    ),
    load_ipe_profiles_data(),
)
def test_ipe_geometric_data(
    profile_name,
    h_mm,
    b_mm,
    tw_mm,
    tf_mm,
    r_mm,
    A_cm2,
    Iy_cm4,
    Iz_cm4,
    Wely_cm3,
    Welz_cm3,
):
    """Test IPE profile geometric data matches JSON data."""
    # Delete not used variables to avoid linting errors
    del (
        A_cm2,
        Iy_cm4,
        Iz_cm4,
        Wely_cm3,
        Welz_cm3,
    )

    # Create the profile
    profile = IPE(profile_name)

    # Check geometric properties. The library and the JSON data hold the
    # same literals, so the comparison is exact.
    assert math.isclose(profile.h, h_mm, rel_tol=0.0, abs_tol=1e-9)
    assert math.isclose(profile.b, b_mm, rel_tol=0.0, abs_tol=1e-9)
    assert math.isclose(profile.tw, tw_mm, rel_tol=0.0, abs_tol=1e-9)
    assert math.isclose(profile.tf, tf_mm, rel_tol=0.0, abs_tol=1e-9)
    assert math.isclose(profile.r, r_mm, rel_tol=0.0, abs_tol=1e-9)


@pytest.mark.parametrize(
    (
        'profile_name, h_mm, b_mm, '
        'tw_mm, tf_mm, r_mm, '
        'A_cm2, Iy_cm4, Iz_cm4, '
        'Wely_cm3, Welz_cm3'
    ),
    load_ipe_profiles_data(),
)
def test_ipe_massprop_data(
    profile_name,
    h_mm,
    b_mm,
    tw_mm,
    tf_mm,
    r_mm,
    A_cm2,
    Iy_cm4,
    Iz_cm4,
    Wely_cm3,
    Welz_cm3,
):
    """Test IPE profile mass property matches JSON data."""
    # Delete not used variables to avoid linting errors
    del (
        h_mm,
        b_mm,
        tw_mm,
        tf_mm,
        r_mm,
    )
    # Create the profile
    profile = IPE(profile_name)

    # Check mass properties
    # The catalogue prints these values to 3 significant figures, so rounding
    # can reach 0.5%; the residual also comes from the fillet geometry.
    # test_u.py uses the same tolerance (5e-3).
    assert math.isclose(profile.A, A_cm2 * 1e2, rel_tol=1e-2)
    assert math.isclose(profile.Iy, Iy_cm4 * 1e4, rel_tol=5e-3)
    assert math.isclose(profile.Iz, Iz_cm4 * 1e4, rel_tol=5e-3)
    assert math.isclose(profile.Wely, Wely_cm3 * 1e3, rel_tol=5e-3)
    assert math.isclose(profile.Welz, Welz_cm3 * 1e3, rel_tol=5e-3)


@pytest.mark.parametrize(
    (
        'profile_name, h_mm, b_mm, '
        'tw_mm, tf_mm, r_mm, '
        'A_cm2, Iy_cm4, Iz_cm4, '
        'Wely_cm3, Welz_cm3'
    ),
    load_ipe_profiles_data(),
)
def test_ipe_polygon(
    profile_name,
    h_mm,
    b_mm,
    tw_mm,
    tf_mm,
    r_mm,
    A_cm2,
    Iy_cm4,
    Iz_cm4,
    Wely_cm3,
    Welz_cm3,
):
    """Test IPE profile polygon."""
    # Delete not used variables to avoid linting errors
    del (
        h_mm,
        b_mm,
        tw_mm,
        tf_mm,
        r_mm,
        A_cm2,
        Iy_cm4,
        Iz_cm4,
        Wely_cm3,
        Welz_cm3,
    )

    # Ceate the profile
    profile = IPE(profile_name)

    # Get the polygon from the object
    poly1 = profile.polygon
    # Get the polygon from class method passing the full name
    poly2 = IPE.get_polygon(profile_name)
    assert_geometries_equal(poly1, poly2)


@pytest.mark.parametrize(
    'invalid_name',
    ['IPE 100', 'IPEAA250', 'IPEO80', 'IPEA700', 'IPE750x137'],
)
def test_ipe_invalid_name(
    invalid_name,
):
    """Test IPE profile with invalid name raises ValueError."""
    # Invalid name for constructor
    with pytest.raises(ValueError):
        IPE(invalid_name)
    # Invalid name for class method
    with pytest.raises(ValueError):
        IPE.get_polygon(invalid_name)


@pytest.mark.parametrize(
    (
        'profile_name, h_mm, b_mm, '
        'tw_mm, tf_mm, r_mm, '
        'A_cm2, Iy_cm4, Iz_cm4, '
        'Wely_cm3, Welz_cm3'
    ),
    load_ipe_profiles_data(),
)
def test_ipe_massprops_polygon(
    profile_name,
    h_mm,
    b_mm,
    tw_mm,
    tf_mm,
    r_mm,
    A_cm2,
    Iy_cm4,
    Iz_cm4,
    Wely_cm3,
    Welz_cm3,
):
    """Test IPE profile massprops from polygon."""
    # Delete not used variables to avoid linting errors
    del (
        tw_mm,
        tf_mm,
        r_mm,
    )

    # Material properties
    Es = 200000
    steel = ElasticMaterial(E=Es, density=7850)

    # Create geometry
    geo = SurfaceGeometry(IPE.get_polygon(profile_name), material=steel)
    # Create the section
    sec = BeamSection(geo)

    # Get values from section
    a_section = sec.gross_properties.area
    iy_section = sec.gross_properties.iyy_c
    iz_section = sec.gross_properties.izz_c
    wy_section = iy_section / (h_mm / 2)
    wz_section = iz_section / (b_mm / 2)

    # Assert
    # The catalogue prints these values to 3 significant figures, so rounding
    # can reach 0.5%; the residual also comes from the fillet geometry.
    # test_u.py uses the same tolerance (5e-3).
    assert math.isclose(A_cm2 * 1e2, a_section, rel_tol=1e-2)
    assert math.isclose(Iy_cm4 * 1e4, iy_section, rel_tol=5e-3)
    assert math.isclose(Iz_cm4 * 1e4, iz_section, rel_tol=5e-3)
    assert math.isclose(Wely_cm3 * 1e3, wy_section, rel_tol=5e-3)
    assert math.isclose(Welz_cm3 * 1e3, wz_section, rel_tol=5e-3)


@pytest.mark.parametrize(
    'number, expected_name',
    [(80, 'IPE80'), (200.0, 'IPE200'), (600, 'IPE600')],
)
def test_ipe_numeric_name_is_plain_ipe(number, expected_name):
    """Test that a numeric name always maps to the plain IPE series."""
    assert IPE(number).polygon.equals(IPE(expected_name).polygon)
    assert IPE.get_polygon(number).equals(IPE.get_polygon(expected_name))


def test_ipe_profiles_list():
    """Test that profiles() lists plain IPE first and the new families."""
    names = IPE.profiles()
    assert names[0] == 'IPE80'
    assert len(names) == len(set(names))
    for profile_data in load_ipe_profiles_data():
        assert profile_data[0] in names
