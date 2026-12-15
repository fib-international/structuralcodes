"""Tests for the Beam Section."""

import math
import warnings

import numpy as np
import pytest
from shapely import Polygon

from structuralcodes.codes.ec2_2004 import reinforcement_duct_props
from structuralcodes.core.errors import (
    InformationWarning,
    NoConvergenceWarning,
)
from structuralcodes.geometry import (
    CircularGeometry,
    CompoundGeometry,
    RectangularGeometry,
    SurfaceGeometry,
    add_reinforcement,
    add_reinforcement_circle,
    add_reinforcement_line,
)
from structuralcodes.materials.basic import (
    ElasticMaterial,
    ElasticPlasticMaterial,
    GenericMaterial,
)
from structuralcodes.materials.concrete import ConcreteEC2_2004, ConcreteMC2010
from structuralcodes.materials.constitutive_laws import (
    Elastic,
    ElasticFragileTension,
    ElasticPlastic,
    InitialStrain,
    ParabolaRectangle,
    Parallel,
    Sargin,
    UserDefined,
)
from structuralcodes.materials.reinforcement import (
    ReinforcementEC2_2004,
    ReinforcementMC2010,
)
from structuralcodes.sections import (
    BeamSection,
    calculate_elastic_cracked_properties,
)


# Test rectangular section
def test_rectangular_section():
    """Test rectangular section."""
    # Create materials to use
    concrete = ConcreteMC2010(25)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.0675)

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)
    assert geo.geometries[0].centroid[0] == 0
    assert geo.geometries[0].centroid[1] == 0

    # Create the section (default Marin integrator)
    counter = BeamSection._section_counter
    sec = BeamSection(geo)
    assert sec.name == f'BeamSection_{counter}'

    assert math.isclose(sec.gross_properties.area, 200 * 400)

    # Compute max / min axial load
    n_max_marin = sec.section_calculator.n_max
    n_min_marin = sec.section_calculator.n_min

    # Compute bending strength
    res_marin = sec.section_calculator.calculate_bending_strength(theta=0, n=0)

    # Use integrate_strain_response
    N, My, Mz = sec.section_calculator.integrate_strain_profile(
        (res_marin.eps_a, res_marin.chi_y, res_marin.chi_z)
    ).astuple()

    assert math.isclose(N, res_marin.n)
    assert math.isclose(My, res_marin.m_y)
    assert math.isclose(Mz, res_marin.m_z)

    # Compute moment curvature
    res_mc_marin = sec.section_calculator.calculate_moment_curvature(
        theta=0, n=0
    )

    # Use fiber integration
    sec = BeamSection(geo, integrator='Fiber', mesh_size=0.0001)
    assert math.isclose(sec.gross_properties.area, 200 * 400)

    # Compute bending strength
    res_fiber = sec.section_calculator.calculate_bending_strength(theta=0, n=0)

    assert math.isclose(res_marin.m_y, res_fiber.m_y, rel_tol=2e-3)

    # Compute moment curvature
    res_mc_fiber = sec.section_calculator.calculate_moment_curvature(
        theta=0, n=0
    )

    assert math.isclose(
        res_mc_marin.m_y[-1], res_mc_fiber.m_y[-1], rel_tol=2e-3
    )

    n_min_fiber = sec.section_calculator.n_min
    n_max_fiber = sec.section_calculator.n_max

    # Calculate moment-curvature for a given array of curvatures
    res_mc_fiber_same_curvature = (
        sec.section_calculator.calculate_moment_curvature(
            theta=0, n=0, chi=res_mc_fiber.chi_y
        )
    )
    assert math.isclose(
        res_mc_fiber.m_y[-1], res_mc_fiber_same_curvature.m_y[-1]
    )

    # check if axial limit forces are the same for marin and fiber
    assert math.isclose(n_min_marin, n_min_fiber, rel_tol=2e-2)
    assert math.isclose(n_max_marin, n_max_fiber, rel_tol=2e-2)

    # confirm assertion if too much axial load
    with pytest.raises(ValueError):
        sec.section_calculator.calculate_bending_strength(
            theta=0, n=n_min_marin * 1.5
        )

    with pytest.raises(ValueError):
        sec.section_calculator.calculate_bending_strength(
            theta=0, n=n_max_marin * 1.5
        )
    with pytest.raises(ValueError):
        sec.section_calculator.calculate_moment_curvature(
            theta=0, n=n_min_marin * 1.5
        )

    with pytest.raises(ValueError):
        sec.section_calculator.calculate_moment_curvature(
            theta=0, n=n_max_marin * 1.5
        )


# Test rectangular section tangent stiffness
@pytest.mark.parametrize(
    'b, h, E',
    [
        (250, 500, 30000),
        (300, 600, 10000),
        (400, 200, 20000),
        (600, 350, 30000),
    ],
)
@pytest.mark.parametrize('integrator', ['fiber', 'marin'])
def test_rectangular_section_tangent_stiffness(b, h, E, integrator):
    """Test stiffness matrix of elastic rectangular section."""
    # Create materials to use
    elastic = ElasticMaterial(E=E, density=2450)

    # The section
    poly = Polygon(
        ((-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2))
    )
    geo = SurfaceGeometry(poly, elastic)

    assert geo.polygon.centroid.coords[0][0] == 0
    assert geo.polygon.centroid.coords[0][1] == 0

    # Create the section with fiber integrator
    counter = BeamSection._section_counter
    sec = BeamSection(geo, integrator=integrator, mesh_size=0.0001)
    assert sec.name == f'BeamSection_{counter}'

    assert math.isclose(sec.gross_properties.area, b * h)

    # compute stiffness matrix
    stiffness = sec.section_calculator.integrate_strain_profile(
        [0, 0, 0], 'modulus'
    ).asarray()
    assert stiffness.shape == (3, 3)
    stiffness /= E

    # compute stiffness matrix analitically
    # The first moment and product moment should be zero in this case
    stiffness_expected = np.zeros((3, 3))
    stiffness_expected[0, 0] = b * h
    stiffness_expected[1, 1] = 1 / 12.0 * b * h**3
    stiffness_expected[2, 2] = 1 / 12.0 * h * b**3
    assert np.allclose(
        stiffness,
        stiffness_expected,
        atol=stiffness.max() * 1e-6,
        rtol=1e-2,
    )


# Test rectangular RC section tangent stiffness initial
@pytest.mark.parametrize(
    'b, h, c, diameter, n_bottom, n_top',
    [
        (250, 500, 40, 20, 3, 2),
    ],
)
@pytest.mark.parametrize('integrator', ['fiber', 'marin'])
def test_rectangular_rc_section_initial_tangent_stiffness(
    b, h, c, diameter, n_bottom, n_top, integrator
):
    """Test stiffness matrix of RC rectangular section."""
    # Create materials to use
    concrete = ConcreteEC2_2004(30)
    Es = 200000
    steel = ReinforcementEC2_2004(
        450, Es=Es, ftk=450, epsuk=0.075, gamma_s=1.15, gamma_eps=0.9
    )

    # The section
    poly = Polygon(
        ((-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2))
    )
    geo = SurfaceGeometry(poly, concrete)

    assert geo.polygon.centroid.coords[0][0] == 0
    assert geo.polygon.centroid.coords[0][1] == 0

    # Add reinforcement
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, -h / 2 + c),
        coords_j=(b / 2 - c, -h / 2 + c),
        diameter=diameter,
        material=steel,
        n=n_bottom,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, h / 2 - c),
        coords_j=(b / 2 - c, h / 2 - c),
        diameter=diameter,
        material=steel,
        n=n_top,
    )

    # Manual computations
    Ec = concrete.constitutive_law.get_tangent(0)
    EA_gross = Ec * b * h
    EIyy_gross = Ec * 1 / 12.0 * b * h**3
    EIzz_gross = Ec * 1 / 12.0 * h * b**3
    for p in geo.point_geometries:
        y, z = p.point.coords.xy
        As = p.area
        EA_gross += Es * As
        EIyy_gross += Es * As * z[0] ** 2
        EIzz_gross += Es * As * y[0] ** 2

    # Create the section with fiber integrator
    sec = BeamSection(geo, integrator=integrator, mesh_size=0.0001)

    # compute initial stiffness matrix (gross)
    stiffness = sec.section_calculator.integrate_strain_profile(
        [0, 0, 0], 'modulus'
    ).asarray()
    assert stiffness.shape == (3, 3)

    assert math.isclose(EA_gross, stiffness[0, 0], rel_tol=1e-3)
    assert math.isclose(EIyy_gross, stiffness[1, 1], rel_tol=1e-3)
    assert math.isclose(EIzz_gross, stiffness[2, 2], rel_tol=1e-3)


# Test rectangular RC section tangent stiffness
@pytest.mark.parametrize(
    'b, h, c, diameter, n_bottom, n_top',
    [
        (250, 500, 40, 20, 3, 2),
    ],
)
@pytest.mark.parametrize('integrator', ['fiber', 'marin'])
def test_rectangular_rc_section_tangent_stiffness(
    b, h, c, diameter, n_bottom, n_top, integrator
):
    """Test stiffness matrix of RC rectangular section."""
    # Create materials to use
    concrete = ConcreteEC2_2004(30)
    Es = 200000
    steel = ReinforcementEC2_2004(
        450, Es=Es, ftk=450, epsuk=0.075, gamma_s=1.15, gamma_eps=0.9
    )

    # The section
    poly = Polygon(
        ((-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2))
    )
    geo = SurfaceGeometry(poly, concrete)

    assert geo.polygon.centroid.coords[0][0] == 0
    assert geo.polygon.centroid.coords[0][1] == 0

    # Add reinforcement
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, -h / 2 + c),
        coords_j=(b / 2 - c, -h / 2 + c),
        diameter=diameter,
        material=steel,
        n=n_bottom,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, h / 2 - c),
        coords_j=(b / 2 - c, h / 2 - c),
        diameter=diameter,
        material=steel,
        n=n_top,
    )

    # Manual computations
    Ec = concrete.constitutive_law.get_tangent(0)
    As = diameter**2 / 4.0 * np.pi

    # Position of neutral axis
    n = Es / Ec
    As_bottom = n_bottom * As
    As_top = n_top * As
    d = h - c
    x = n * (As_bottom + As_top) / b
    x *= (
        -1
        + (
            1
            + (2 * b * (As_bottom * d + As_top * c))
            / (n * (As_bottom + As_top) ** 2)
        )
        ** 0.5
    )

    EA = Ec * b * x
    EIyy = Ec * 1 / 12.0 * b * x**3 + Ec * b * x * (x / 2) ** 2
    EIzz = Ec * 1 / 12.0 * x * b**3
    for p in geo.point_geometries:
        y, z = p.point.coords.xy
        As = p.area
        EA += Es * As
        EIyy += Es * As * (z[0] - h / 2 + x) ** 2
        EIzz += Es * As * y[0] ** 2
    EIyy += EA * (h / 2 - x) ** 2

    # Create the section with fiber integrator
    sec = BeamSection(geo, integrator=integrator, mesh_size=0.0001)

    # compute tangent stiffness matrix (cracked)
    # for the given position of n.a. and a very small curvature
    chi_y = -1e-9
    eps_a = -chi_y * (h / 2 - x)

    stiffness = sec.section_calculator.integrate_strain_profile(
        [eps_a, chi_y, 0], 'modulus'
    ).asarray()

    assert stiffness.shape == (3, 3)

    assert math.isclose(EA, stiffness[0, 0], rel_tol=1e-3)
    assert math.isclose(EIyy, stiffness[1, 1], rel_tol=1e-3)
    assert math.isclose(EIzz, stiffness[2, 2], rel_tol=1e-3)

    # For comparison, let's compare this with a elastic section of only
    # reacting concrete:
    elastic = ElasticMaterial(E=Ec, density=concrete.density)
    geo = SurfaceGeometry(
        Polygon(
            (
                (-b / 2, h / 2 - x),
                (b / 2, h / 2 - x),
                (b / 2, h / 2),
                (-b / 2, h / 2),
            )
        ),
        elastic,
    )
    # Add reinforcement
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, -h / 2 + c),
        coords_j=(b / 2 - c, -h / 2 + c),
        diameter=diameter,
        material=steel,
        n=n_bottom,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, h / 2 - c),
        coords_j=(b / 2 - c, h / 2 - c),
        diameter=diameter,
        material=steel,
        n=n_top,
    )

    # create this effective elastic section
    sec = BeamSection(geo, integrator=integrator, mesh_size=0.0001)

    stiffness2 = sec.section_calculator.integrate_strain_profile(
        [0, 0, 0], 'modulus'
    ).asarray()

    assert np.allclose(
        stiffness,
        stiffness2,
        atol=stiffness.max() * 1e-3,
        rtol=1e-2,
    )


# Test rectangular section tangent stiffness
# respect to bottm left point
@pytest.mark.parametrize(
    'b, h, E',
    [
        (250, 500, 30000),
        (300, 600, 10000),
        (400, 200, 20000),
        (600, 350, 30000),
    ],
)
@pytest.mark.parametrize('integrator', ['fiber', 'marin'])
def test_rectangular_section_tangent_stiffness_translated(b, h, E, integrator):
    """Test stiffness matrix of elastic rectangular section."""
    # Create materials to use
    elastic = ElasticMaterial(E=E, density=2450)

    # The section
    poly = Polygon(((0, 0), (b, 0), (b, h), (0, h)))
    geo = SurfaceGeometry(poly, elastic)

    assert geo.polygon.centroid.coords[0][0] == b / 2
    assert geo.polygon.centroid.coords[0][1] == h / 2

    # Create the section with fiber integrator
    counter = BeamSection._section_counter
    sec = BeamSection(geo, integrator=integrator, mesh_size=0.0001)
    assert sec.name == f'BeamSection_{counter}'

    assert math.isclose(sec.gross_properties.area, b * h)

    # compute stiffness matrix
    stiffness, _ = (
        sec.section_calculator.integrator.integrate_strain_response_on_geometry(
            sec.geometry,
            [0, 0, 0],
            integrate='modulus',
            mesh_size=sec.section_calculator.mesh_size,
        )
    )
    assert stiffness.shape == (3, 3)
    stiffness /= E

    # compute stiffness matrix analitically
    stiffness_expected = np.zeros((3, 3))
    stiffness_expected[0, 0] = b * h
    stiffness_expected[1, 1] = 1 / 3.0 * b * h**3
    stiffness_expected[2, 2] = 1 / 3.0 * h * b**3
    stiffness_expected[0, 1] = stiffness_expected[1, 0] = b * h**2 / 2.0
    stiffness_expected[0, 2] = stiffness_expected[2, 0] = -h * b**2 / 2.0
    stiffness_expected[1, 2] = stiffness_expected[2, 1] = -(h**2) * b**2 / 4.0
    assert np.allclose(
        stiffness,
        stiffness_expected,
        rtol=1e-2,
    )


@pytest.mark.parametrize('fck', [25, 35, 55, 65])
@pytest.mark.parametrize('fyk', [450, 500, 550])
@pytest.mark.parametrize(
    'ductility_class',
    ['a', 'b', 'c'],
)
def test_rectangular_section_parabola_rectangle(fck, fyk, ductility_class):
    """Test a rectangular section with different concretes and n."""
    # crete the materials to use
    concrete = ConcreteEC2_2004(fck=fck)
    props = reinforcement_duct_props(fyk=fyk, ductility_class=ductility_class)

    steel = ReinforcementEC2_2004(
        fyk=fyk, Es=200000, ftk=props['ftk'], epsuk=props['epsuk']
    )

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)

    # Create the section with fiber integrator
    sec_fiber = BeamSection(geo, integrator='fiber', mesh_size=0.001)

    # Compute bending strength My-
    res_fiber = sec_fiber.section_calculator.calculate_bending_strength()

    # Create the section with default marin integrator
    sec_marin = BeamSection(geo)

    # Compute bending strength My-
    res_marin = sec_marin.section_calculator.calculate_bending_strength()

    assert math.isclose(res_fiber.m_y, res_marin.m_y, rel_tol=1e-3)


def test_rectangular_section_mn_domain():
    """Test rectangular section interaction domain."""
    # Create materials to use
    concrete = ConcreteMC2010(25)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.0675)

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)

    # Create the section (default Marin integrator)
    sec_marin = BeamSection(geo)

    # Compute MN domain
    mn_res_marin = (
        sec_marin.section_calculator.calculate_nm_interaction_domain(theta=0)
    )

    # Use fiber integration
    sec_fiber = BeamSection(geo, integrator='Fiber', mesh_size=0.0001)

    # compute MN domain
    # Fast version
    mn_res_fiber = (
        sec_fiber.section_calculator.calculate_nm_interaction_domain(theta=0)
    )

    assert math.isclose(
        mn_res_marin.m_y.flat[np.abs(mn_res_marin.m_y).argmax()],
        mn_res_fiber.m_y.flat[np.abs(mn_res_fiber.m_y).argmax()],
        rel_tol=2e-2,
    )


def test_rectangular_section_mm_domain():
    """Test rectangular section MM interaction domain."""
    # Create materials to use
    concrete = ConcreteMC2010(25)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.075)

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)

    # Create the section (default Marin integrator)
    sec_marin = BeamSection(geo)
    # Compute MN domain
    mm_res_marin = (
        sec_marin.section_calculator.calculate_mm_interaction_domain(n=0)
    )

    # Use fiber integration
    sec_fiber = BeamSection(geo, integrator='Fiber', mesh_size=0.0001)
    # compute MN domain
    mm_res_fiber = (
        sec_fiber.section_calculator.calculate_mm_interaction_domain(n=0)
    )

    assert math.isclose(
        mm_res_marin.m_y.max(),
        mm_res_fiber.m_y.max(),
        rel_tol=2e-2,
    )
    assert math.isclose(
        mm_res_marin.m_z.max(),
        mm_res_fiber.m_z.max(),
        rel_tol=2e-2,
    )


def test_rectangular_section_nmm_domain():
    """Test rectangular section NMM interaction domain."""
    # Create materials to use
    concrete = ConcreteMC2010(25)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.075)

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)

    # Create the section (default Marin integrator)
    sec_marin = BeamSection(geo)
    # Compute MN domain
    mm_res_marin = (
        sec_marin.section_calculator.calculate_nmm_interaction_domain()
    )

    # Use fiber integration
    sec_fiber = BeamSection(geo, integrator='Fiber', mesh_size=0.0001)
    # compute MN domain
    mm_res_fiber = (
        sec_fiber.section_calculator.calculate_nmm_interaction_domain()
    )

    assert math.isclose(
        mm_res_fiber.forces.max(),
        mm_res_fiber.forces.max(),
        rel_tol=2e-2,
    )
    assert math.isclose(
        mm_res_marin.forces.max(),
        mm_res_fiber.forces.max(),
        rel_tol=2e-2,
    )


# Test rectangular section with Sargin Model
def test_rectangular_section_Sargin():
    """Test rectangular section."""
    # Set a different constitutive law respect to default Parabola-Rectangle
    # Here we use Sargin law (MC2010 eq 5.1-26) with parameters taken from
    # MC2010 table 5.1-8
    constitutive_law = Sargin(fc=-35, eps_c1=-2.3e-3, eps_cu1=-3.5e-3, k=1.92)
    # Create materials to use
    concrete = ConcreteMC2010(25, constitutive_law=constitutive_law)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.0675)

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)
    assert geo.geometries[0].centroid[0] == 0
    assert geo.geometries[0].centroid[1] == 0

    # Create the section (default Marin integrator)
    sec = BeamSection(geo)

    assert math.isclose(sec.gross_properties.area, 200 * 400)

    # Compute bending strength
    res_marin = sec.section_calculator.calculate_bending_strength(theta=0, n=0)

    # Use fiber integration
    sec = BeamSection(geo, integrator='Fiber', mesh_size=0.0001)
    assert math.isclose(sec.gross_properties.area, 200 * 400)

    # Compute bending strength
    res_fiber = sec.section_calculator.calculate_bending_strength(theta=0, n=0)

    assert math.isclose(res_marin.m_y, res_fiber.m_y, rel_tol=1e-2)


# Test holed section
def test_holed_section():
    """Test a section with a hole."""
    # Create materials to use
    concrete = ConcreteMC2010(25, gamma_c=1.0, alpha_cc=1.0)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.0675)

    # The section
    poly = Polygon(
        ((0, 0), (500, 0), (500, 1000), (0, 1000)),
        [((100, 100), (400, 100), (400, 900), (100, 900))],
    )
    geo = SurfaceGeometry(poly, concrete)

    # Add reinforcement
    geo = add_reinforcement_line(geo, (50, 50), (450, 50), 28, steel, n=4)
    geo = add_reinforcement_line(geo, (50, 950), (450, 950), 28, steel, n=4)
    # Translate the section
    geo = geo.translate(-250, -500)
    assert geo.geometries[0].centroid[0] == 0
    assert geo.geometries[0].centroid[1] == 0

    # Create the section (default Marin integrator)
    counter = BeamSection._section_counter
    sec = BeamSection(geo)
    assert sec.name == f'BeamSection_{counter}'

    assert math.isclose(sec.gross_properties.area, 260000)

    # Compute bending strength with Marin
    res_marin = sec.section_calculator.calculate_bending_strength(theta=0, n=0)

    # Use fiber integration
    sec = BeamSection(geo, integrator='Fiber', mesh_size=0.0001)
    assert math.isclose(sec.gross_properties.area, 260000)

    # Compute bending strength
    res_fiber = sec.section_calculator.calculate_bending_strength(theta=0, n=0)

    assert math.isclose(res_marin.m_y, res_fiber.m_y, rel_tol=1e-3)


# Test U section
def test_u_section():
    """Test a section with a U shape."""
    # Create materials to use
    concrete = ConcreteMC2010(25, gamma_c=1.0)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.0675)

    # The section
    # bottom flange
    poly = Polygon(
        ((0, 0), (500, 0), (500, 100), (0, 100)),
    )
    poly = poly.union(Polygon(((0, 100), (100, 100), (100, 1000), (0, 1000))))
    poly = poly.union(
        Polygon(((400, 100), (500, 100), (500, 1000), (400, 1000)))
    )
    geo = SurfaceGeometry(poly, concrete)

    # Add reinforcement
    geo = add_reinforcement_line(geo, (50, 50), (450, 50), 28, steel, n=4)
    geo = add_reinforcement(geo, (50, 950), 28, steel)
    geo = add_reinforcement(geo, (450, 950), 28, steel)
    # Translate the section
    geo = geo.translate(-250, -441.30434782608694)
    assert geo.geometries[0].centroid[0] == 0
    assert geo.geometries[0].centroid[1] == 0

    # Create the section (default Marin integrator)
    counter = BeamSection._section_counter
    sec = BeamSection(geo)
    assert sec.name == f'BeamSection_{counter}'

    assert math.isclose(sec.gross_properties.area, 230000)

    # Compute bending strength
    res_marin = sec.section_calculator.calculate_bending_strength(theta=0, n=0)

    # Use fiber integration
    sec = BeamSection(geo, integrator='Fiber', mesh_size=0.0001)
    assert math.isclose(sec.gross_properties.area, 230000)

    # Compute bending strength
    res_fiber = sec.section_calculator.calculate_bending_strength(theta=0, n=0)

    assert math.isclose(res_marin.m_y, res_fiber.m_y, rel_tol=1e-2)


def test_refined_moment_curvature():
    """Test overriding defaults when calculating moment-curvature."""
    # Create materials to use
    concrete = ConcreteMC2010(25)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.0675)

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)

    # Create the section
    sec = BeamSection(geo, integrator='fiber')

    # Calculate default moment-curvature relation
    res_default = sec.section_calculator.calculate_moment_curvature()

    # Get the yield curvature. Since we are using default values, this is found
    # at place 9 in the chi_y array
    chi_yield = res_default.chi_y[9]

    # Calculate moment-curvature relation with more points
    res_more_points = sec.section_calculator.calculate_moment_curvature(
        num_pre_yield=15, num_post_yield=33
    )

    # Calculate moment-curvature relation when providing a first curvature
    # larger than the yield curvature
    res_large_chi_first = sec.section_calculator.calculate_moment_curvature(
        chi_first=1.5 * chi_yield
    )

    # Assert
    assert len(res_more_points.chi_y) == 48
    assert math.isclose(res_large_chi_first.chi_y[0], chi_yield / 10)


def test_refined_mn_domain():
    """Test overriding defaults when calculating moment-curvature."""
    # Create materials to use
    concrete = ConcreteMC2010(25)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.0675)

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)

    # Create the section
    sec = BeamSection(geo, integrator='fiber')

    # Calculate default moment-curvature relation
    res_default = sec.section_calculator.calculate_nm_interaction_domain()

    # Specify more discretized domain
    res_refined = sec.section_calculator.calculate_nm_interaction_domain(
        num=100
    )

    # Specify detailed discretization for each field
    res_detailed = sec.section_calculator.calculate_nm_interaction_domain(
        num_1=2,
        num_2=10,
        num_3=40,
        num_4=40,
        num_5=10,
        num_6=5,
        type_4='geometric',
    )

    # Assertion
    assert len(res_default.strains) == 35
    assert len(res_refined.strains) >= 0.9 * 100
    assert len(res_detailed.strains) == 107


@pytest.mark.parametrize(
    'theta',
    [
        0,
        np.pi / 2,
        np.pi / 4,
    ],
)
def test_rectangular_section_biaxial_moment(theta):
    """Test for rectangular section under biaxial moment."""
    # Create materials to use
    concrete = ConcreteMC2010(25)
    steel = ReinforcementMC2010(fyk=450, Es=210000, ftk=450, epsuk=0.0675)

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(geo, (40, 40), (160, 40), 16, steel, n=4)
    geo = add_reinforcement_line(geo, (40, 360), (160, 360), 16, steel, n=4)
    geo = geo.translate(-100, -200)

    # Create the section
    sec = BeamSection(geo, integrator='fiber')

    # Calculate default moment-curvature relation
    res = sec.section_calculator.calculate_bending_strength(theta=theta)

    theta_inverse = math.atan2(res.chi_z, res.chi_y) + np.pi

    theta_inverse = theta_inverse % (2 * np.pi)

    assert math.isclose(theta, theta_inverse, rel_tol=1e-3)


n = [(x) for x in np.linspace(-100e3, 100e3, 6)]
my = [(x) for x in np.linspace(-100e3, 100e3, 6)]
mz = [(x) for x in np.linspace(-100e3, 100e3, 6)]


@pytest.mark.parametrize('n', n)
@pytest.mark.parametrize('my', my)
@pytest.mark.parametrize('mz', mz)
@pytest.mark.parametrize(
    'Ec, b, h',
    [
        (30000, 400, 400),
        (30000, 200, 400),
        (20000, 200, 400),
        (20000, 400, 400),
        (20000, 400, 200),
    ],
)
def test_strain_plane_calculation_elastic_Nmm(n, my, mz, Ec, b, h):
    """Test deeply calculate strain profile method.

    Elastic materials, test many load combinations.
    """
    # Create materials to use
    concrete = ElasticMaterial(E=Ec, density=2450)

    # Create the section
    geom = SurfaceGeometry(
        Polygon(
            (
                (-b / 2, -h / 2),
                (b / 2, -h / 2),
                (b / 2, h / 2),
                (-b / 2, h / 2),
            )
        ),
        concrete,
    )

    # Fiber
    section = BeamSection(geom, integrator='fiber', mesh_size=0.001)
    strain_fiber = section.section_calculator.calculate_strain_profile(
        n=n, my=my, mz=mz, tol=1e-7
    )

    # Marin
    section = BeamSection(geom)
    strain_marin = section.section_calculator.calculate_strain_profile(
        n=n, my=my, mz=mz, tol=1e-7
    )

    # Evaluate expected response
    # Ec = concrete.constitutive_law.get_tangent(0)
    EA = Ec * b * h
    EIyy = Ec * 1 / 12.0 * b * h**3
    EIzz = Ec * 1 / 12.0 * h * b**3

    eps_0 = n / EA
    chi_y = my / EIyy
    chi_z = mz / EIzz

    expected_strain = np.array([eps_0, chi_y, chi_z])

    # Compare
    assert np.allclose(
        strain_fiber.strain_plane, expected_strain, rtol=1e-2, atol=1e-8
    )
    assert np.allclose(
        strain_marin.strain_plane, expected_strain, rtol=1e-2, atol=1e-8
    )


n = [(x) for x in np.linspace(-100, 100, 6)]
my = [(x) for x in np.linspace(-100, 100, 6)]
mz = [(x) for x in np.linspace(-100, 100, 6)]


@pytest.mark.parametrize('n', n)
@pytest.mark.parametrize('my', my)
@pytest.mark.parametrize('mz', mz)
@pytest.mark.parametrize(
    'Ec, b, h',
    [
        (30000e3, 0.4, 0.4),
        (30000e3, 0.2, 0.4),
        (20000e3, 0.2, 0.4),
        (20000e3, 0.4, 0.4),
        (20000e3, 0.4, 0.2),
    ],
)
def test_strain_plane_calculation_elastic_kNm(n, my, mz, Ec, b, h):
    """Test deeply calculate strain profile method.

    Elastic materials, test many load combinations.

    Units in kN, m and kPa
    """
    # Create materials to use
    concrete = ElasticMaterial(E=Ec, density=2450)

    # Create the section
    geom = SurfaceGeometry(
        Polygon(
            (
                (-b / 2, -h / 2),
                (b / 2, -h / 2),
                (b / 2, h / 2),
                (-b / 2, h / 2),
            )
        ),
        concrete,
    )

    # Fiber
    section = BeamSection(geom, integrator='fiber', mesh_size=0.001)
    strain_fiber = section.section_calculator.calculate_strain_profile(
        n=n, my=my, mz=mz, tol=1e-7
    )

    # Marin
    section = BeamSection(geom)
    strain_marin = section.section_calculator.calculate_strain_profile(
        n=n, my=my, mz=mz, tol=1e-7
    )

    # Evaluate expected response
    # Ec = concrete.constitutive_law.get_tangent(0)
    EA = Ec * b * h
    EIyy = Ec * 1 / 12.0 * b * h**3
    EIzz = Ec * 1 / 12.0 * h * b**3

    eps_0 = n / EA
    chi_y = my / EIyy
    chi_z = mz / EIzz

    expected_strain = np.array([eps_0, chi_y, chi_z])

    # Compare
    assert np.allclose(
        strain_fiber.strain_plane, expected_strain, rtol=5e-2, atol=1e-5
    )
    assert np.allclose(
        strain_marin.strain_plane, expected_strain, rtol=5e-2, atol=1e-5
    )


@pytest.mark.parametrize(
    'n, my, mz, fck, b, h',
    [
        (0.0, -50e6, 0, 30, 200, 400),
        (-100e3, -60e6, 0, 40, 250, 400),
        (-100e3, 50e6, 0, 40, 250, 400),
        (50e3, -30e6, 0, 30, 200, 400),
    ],
)
def test_strain_plane_calculation_rectangular_rc(n, my, mz, fck, b, h):
    """Test calculate strain profile method."""
    # Create materials to use
    concrete = ConcreteMC2010(fck)
    steel = ReinforcementMC2010(fyk=450, Es=200000, ftk=450, epsuk=0.075)

    # The section
    poly = Polygon(
        ((-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2))
    )
    geo = SurfaceGeometry(poly, concrete)

    # Add reinforcement
    c = 40
    diameter = 16
    n_bottom = 3
    n_top = 2
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, -h / 2 + c),
        coords_j=(b / 2 - c, -h / 2 + c),
        diameter=diameter,
        material=steel,
        n=n_bottom,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, h / 2 - c),
        coords_j=(b / 2 - c, h / 2 - c),
        diameter=diameter,
        material=steel,
        n=n_top,
    )

    # Check with given loads that both marin and fiber gives same result
    section = BeamSection(geo)
    strain_marin = section.section_calculator.calculate_strain_profile(
        n, my, mz, tol=1e-7
    )
    strain_marin_array = np.array(strain_marin.to_list())

    section = BeamSection(geo, integrator='fiber', mesh_size=0.0001)

    strain_fiber = section.section_calculator.calculate_strain_profile(
        n, my, mz, tol=1e-7
    )
    strain_fiber_array = np.array(strain_fiber.to_list())

    # check that initial tangent gives the same solution at the end
    strain_fiber_initial = section.section_calculator.calculate_strain_profile(
        n, my, mz, tol=1e-7, initial=True, max_iter=80
    )
    strain_fiber_initial_array = np.array(strain_fiber_initial.to_list())

    assert np.allclose(
        strain_marin_array, strain_fiber_array, rtol=2e-2, atol=1e-6
    )
    assert np.allclose(
        strain_fiber_array, strain_fiber_initial_array, rtol=2e-2, atol=1e-6
    )


@pytest.mark.parametrize(
    'n, my, mz, fck, b, h',
    [
        (-100e3, -100e6, 0, 40, 250, 400),
    ],
)
def test_strain_plane_calculation_rectangular_rc_high_load(
    n, my, mz, fck, b, h
):
    """Test calculate strain profile method.

    check a case with high load (non convergence).
    """
    # Create materials to use
    concrete = ConcreteMC2010(fck)
    steel = ReinforcementMC2010(fyk=450, Es=200000, ftk=450, epsuk=0.075)

    # The section
    poly = Polygon(
        ((-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2))
    )
    geo = SurfaceGeometry(poly, concrete)

    # Add reinforcement
    c = 40
    diameter = 16
    n_bottom = 3
    n_top = 2
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, -h / 2 + c),
        coords_j=(b / 2 - c, -h / 2 + c),
        diameter=diameter,
        material=steel,
        n=n_bottom,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + c, h / 2 - c),
        coords_j=(b / 2 - c, h / 2 - c),
        diameter=diameter,
        material=steel,
        n=n_top,
    )

    # Check that with given loads we don't reach convergence
    section = BeamSection(geo)
    with pytest.warns(
        NoConvergenceWarning, match='Maximum number of iterations reached'
    ):
        section.section_calculator.calculate_strain_profile(
            n, my, mz, tol=1e-7, max_iter=10
        )


@pytest.mark.parametrize(
    'w, h, fck, fyk, ftk, Es, eps_su, nbars, diameter, cover',
    [(250, 1000, 75.0, 500.0, 550, 200000, 7.0e-2, 3, 25, 50)],
)
@pytest.mark.parametrize('n', [(x) for x in np.linspace(-3000e3, 200e3, 10)])
def test_moment_curvature_slender(
    w, h, fck, fyk, ftk, Es, eps_su, nbars, diameter, cover, n
):
    """Test moment-curvature for slender section.

    This test did not pass with the current implementation of the
    moment-curvature calculation. Fixed with PR #224.
    """
    # Create the materials
    concrete = ConcreteMC2010(fck=fck)
    reinforcement = ReinforcementMC2010(fyk=fyk, Es=Es, ftk=ftk, epsuk=eps_su)

    # Create the geometry
    geometry = RectangularGeometry(width=w, height=h, material=concrete)

    # Add reinforcement
    geometry = add_reinforcement_line(
        geo=geometry,
        coords_i=(-w / 2 + cover, -h / 2 + cover),
        coords_j=(w / 2 - cover, -h / 2 + cover),
        diameter=diameter,
        material=reinforcement,
        n=nbars,
    )

    # Create fiber section
    section_fiber = BeamSection(geometry=geometry, integrator='fiber')

    # Create marin section
    section_marin = BeamSection(
        geometry=geometry,
    )

    # Calculation
    if (
        n >= section_fiber.section_calculator.n_max
        or n <= section_fiber.section_calculator.n_min
    ):
        return
    results_fiber = (
        section_fiber.section_calculator.calculate_moment_curvature(n=n)
    )

    results_marin = (
        section_marin.section_calculator.calculate_moment_curvature(n=n)
    )

    # check
    # Do not check last couple of points because with a not so fine fiber
    # discretization some differences can arise.
    # Also first point for some values of n has shows a diference of about
    # 7-8% (with this discretization). That is why the rtol is set to 10%
    assert np.allclose(
        results_fiber.m_y[:-2], results_marin.m_y[:-2], rtol=1e-1, atol=1e-1
    )
    assert np.allclose(
        results_fiber.chi_y[:-2],
        results_marin.chi_y[:-2],
        rtol=1e-1,
        atol=1e-4,
    )


def test_moment_curvature_large_circular_section():
    """Test moment-curvature for large hollow circular section.

    This test did not pass with the current implementation of the
    moment-curvature calculation. Fixed with PR #224.
    """
    # Geometry
    outer_diameter = 10000
    shaft_thickness = 500

    # Reinforcement
    diameter_reinf = 20
    cc_reinf = 200
    cover = 50

    # Materials
    fck = 45
    gamma_c = 1.5
    alpha_cc = 0.85
    fyk = 500
    Es = 200000

    # Modelling
    n_points_circle = 20

    # Materials
    concrete = ConcreteEC2_2004(fck=fck, gamma_c=gamma_c, alpha_cc=alpha_cc)
    reinforcement = ReinforcementEC2_2004(
        fyk=fyk,
        Es=Es,
        **reinforcement_duct_props(fyk=fyk, ductility_class='C'),
    )

    # Establish geometry
    shaft = CircularGeometry(
        diameter=outer_diameter,
        material=concrete,
        n_points=n_points_circle,
    ) - CircularGeometry(
        diameter=(outer_diameter - 2 * shaft_thickness),
        material=concrete,
        n_points=n_points_circle,
    )

    for radius in (
        0.5 * outer_diameter - cover,
        0.5 * outer_diameter - shaft_thickness + cover,
    ):
        shaft = add_reinforcement_circle(
            shaft,
            center=(0, 0),
            radius=radius,
            diameter=diameter_reinf,
            material=reinforcement,
            s=cc_reinf,
        )

    # Section
    section = BeamSection(geometry=shaft, integrator='fiber')

    # Moment-curvature
    result = section.section_calculator.calculate_moment_curvature(n=-1e6)

    # Compare
    exp_result_chi = np.array(
        [
            -1e-08,
            -3.7599839056175666e-08,
            -6.519967811235132e-08,
            -9.279951716852699e-08,
            -1.2039935622470266e-07,
            -1.4799919528087832e-07,
            -1.75599034337054e-07,
            -2.0319887339322965e-07,
            -2.307987124494053e-07,
            -2.5839855150558097e-07,
            -8.051129175942805e-07,
            -1.3518272836829801e-06,
            -1.8985416497716797e-06,
            -2.4452560158603796e-06,
            -2.991970381949079e-06,
            -3.5386847480377788e-06,
            -4.085399114126478e-06,
            -4.6321134802151776e-06,
            -5.178827846303877e-06,
            -5.725542212392577e-06,
        ]
    )

    exp_result_m = np.array(
        [
            -8.61365389e09,
            -2.27251866e10,
            -3.67794409e10,
            -5.08062579e10,
            -6.48065933e10,
            -7.87797566e10,
            -9.27250247e10,
            -1.06641639e11,
            -1.20528802e11,
            -1.34385677e11,
            -1.83767156e11,
            -1.91178122e11,
            -1.95069846e11,
            -1.97732022e11,
            -2.00008766e11,
            -2.02080156e11,
            -2.03933914e11,
            -2.05666626e11,
            -2.07302091e11,
            -2.08884969e11,
        ]
    )

    assert np.allclose(result.chi_y, exp_result_chi, rtol=1e-5, atol=1e-6)
    assert np.allclose(result.m_y, exp_result_m, rtol=1e-5, atol=1e-2)


def test_rotate_triangulation_data():
    """Test showing a bug in the storing of triangulation data.

    Triangulation data was stored after the rotation of the section leading to
    an inconsistency in the results.
    """
    # Create materials to use
    fc = 40
    fy = 500
    Es = 200000
    concrete = ConcreteEC2_2004(fck=fc)
    duct_props = reinforcement_duct_props(fyk=fy, ductility_class='C')
    reinforcement = ReinforcementEC2_2004(
        fyk=fy, Es=Es, ftk=fy, epsuk=duct_props['epsuk']
    )

    # The section
    width = 1000
    height = 250

    diameter_bottom = [10]
    spacing_bottom = [200]
    diameter_top = [12, 16]
    spacing_top = [200, 200]
    cover_bottom = 35
    cover_top = 35

    # Create the geometry
    rectangle = Polygon(
        (
            (-width / 2, -height / 2),
            (width / 2, -height / 2),
            (width / 2, height / 2),
            (-width / 2, height / 2),
        )
    )

    # Create the section
    geometry = SurfaceGeometry(rectangle, concrete)
    # Base reinforcement
    for diameter, spacing in zip(diameter_bottom, spacing_bottom):
        geometry = add_reinforcement_line(
            geo=geometry,
            coords_i=(-width / 2 + cover_bottom, -height / 2 + cover_bottom),
            coords_j=(width / 2 - cover_bottom, -height / 2 + cover_bottom),
            diameter=diameter,
            material=reinforcement,
            s=spacing,
        )
    for diameter, spacing in zip(diameter_top, spacing_top):
        geometry = add_reinforcement_line(
            geo=geometry,
            coords_i=(-width / 2 + cover_top, height / 2 - cover_top),
            coords_j=(width / 2 - cover_top, height / 2 - cover_top),
            diameter=diameter,
            material=reinforcement,
            s=spacing,
        )

    # geometry = geometry.translate(width/2, height/2)
    section = BeamSection(
        geometry=geometry,
        integrator='Fiber',
        mesh_size=0.001,
    )

    section.section_calculator.calculate_bending_strength(theta=0)

    res1 = section.section_calculator.calculate_bending_strength(theta=np.pi)

    # geometry = geometry.translate(width/2, height/2)
    section = BeamSection(
        geometry=geometry,
        integrator='Fiber',
        mesh_size=0.001,
    )
    section.geometry

    res2 = section.section_calculator.calculate_bending_strength(theta=np.pi)

    assert math.isclose(res2.m_y, res1.m_y, rel_tol=1e-3)


@pytest.mark.parametrize('fck', [35, 55, 65])
@pytest.mark.parametrize('fyk', [450, 550])
@pytest.mark.parametrize(
    'ductility_class',
    ['a', 'b', 'c'],
)
def test_rectangular_section_init_strain(fck, fyk, ductility_class):
    """Test a rectangular section with different concretes and n.

    This checks that with initial strain set to zero, the results
    are the same for both Marin and Fiber integrators, compared
    to the default reinforcement material.
    """
    # crete the materials to use
    concrete = ConcreteEC2_2004(fck=fck)
    props = reinforcement_duct_props(fyk=fyk, ductility_class=ductility_class)

    steel = ReinforcementEC2_2004(
        fyk=fyk, Es=200000, ftk=props['ftk'], epsuk=props['epsuk']
    )

    # Create a dummy initStrain material
    init_strain = InitialStrain(steel.constitutive_law, 0.0)
    init_strain_material = GenericMaterial(
        density=7850, constitutive_law=init_strain
    )

    # The section
    poly = Polygon(((0, 0), (200, 0), (200, 400), (0, 400)))
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(
        geo=geo,
        coords_i=(40, 40),
        coords_j=(160, 40),
        diameter=16,
        material=steel,
        n=4,
    )
    geo = add_reinforcement_line(
        geo=geo,
        coords_i=(40, 360),
        coords_j=(160, 360),
        diameter=16,
        material=steel,
        n=4,
    )
    geo = geo.translate(-100, -200)

    # Create the section with fiber integrator
    sec_fiber = BeamSection(geo, integrator='fiber', mesh_size=0.001)

    # Compute bending strength My-
    res_fiber = sec_fiber.section_calculator.calculate_bending_strength()

    # Create the section with default marin integrator
    sec_marin = BeamSection(geo)

    # Compute bending strength My-
    res_marin = sec_marin.section_calculator.calculate_bending_strength()

    assert math.isclose(res_fiber.m_y, res_marin.m_y, rel_tol=1e-3)

    # Section with init_strain_material:
    geo = SurfaceGeometry(poly, concrete)
    geo = add_reinforcement_line(
        geo=geo,
        coords_i=(40, 40),
        coords_j=(160, 40),
        diameter=16,
        material=init_strain_material,
        n=4,
    )
    geo = add_reinforcement_line(
        geo=geo,
        coords_i=(40, 360),
        coords_j=(160, 360),
        diameter=16,
        material=init_strain_material,
        n=4,
    )
    geo = geo.translate(-100, -200)

    # Create the section with fiber integrator
    sec_fiber = BeamSection(geo, integrator='fiber', mesh_size=0.001)

    # Compute bending strength My-
    res_fiber_i = sec_fiber.section_calculator.calculate_bending_strength()

    # Create the section with default marin integrator
    sec_marin = BeamSection(geo)

    # Compute bending strength My-
    res_marin_i = sec_marin.section_calculator.calculate_bending_strength()

    assert math.isclose(res_fiber_i.m_y, res_marin_i.m_y, rel_tol=1e-3)

    # Check they are all the same
    assert math.isclose(res_fiber.m_y, res_fiber_i.m_y, rel_tol=1e-3)
    assert math.isclose(res_marin.m_y, res_fiber_i.m_y, rel_tol=1e-3)


def test_section_parallel_material_elastic():
    """Test section with parallel material."""
    # Create a section with elastic material (reference)
    geo = RectangularGeometry(
        width=100, height=100, material=ElasticMaterial(E=30000, density=2500)
    )
    section = BeamSection(geometry=geo)

    res = section.section_calculator.integrate_strain_profile(
        (0, 1e-5, 0)
    ).asarray()
    M = res[1]

    # The same with a GenericMaterial with two parallel materials
    const_law_1 = Elastic(E=10000)
    const_law_2 = Elastic(E=20000)
    const_law = Parallel([const_law_1, const_law_2])

    geo = RectangularGeometry(
        width=100, height=100, material=GenericMaterial(2500, const_law)
    )
    section = BeamSection(geometry=geo)

    res = section.section_calculator.integrate_strain_profile(
        (0, 1e-5, 0)
    ).asarray()
    M_p = res[1]

    # Check they are the same
    assert math.isclose(M, M_p, rel_tol=1e-6)

    # Use different weights
    const_law_1 = Elastic(E=10000)
    const_law = Parallel(
        constitutive_laws=[const_law_1, const_law_1], weights=[1.0, 2.0]
    )
    geo = RectangularGeometry(
        width=100, height=100, material=GenericMaterial(2500, const_law)
    )
    section = BeamSection(geometry=geo)

    res = section.section_calculator.integrate_strain_profile(
        (0, 1e-5, 0)
    ).asarray()
    M_p = res[1]

    # Check they are the same
    assert math.isclose(M, M_p, rel_tol=1e-6)


def test_section_parallel_material_elasticplastic():
    """Test section with parallel material."""
    # Create a section with elastic plastic (reference)
    const_law = ElasticPlastic(E=10000, fy=10, Eh=0, eps_su=2e-3)
    mat = GenericMaterial(constitutive_law=const_law, density=600)
    geo = RectangularGeometry(width=100, height=100, material=mat)
    section = BeamSection(geometry=geo)

    res = section.section_calculator.integrate_strain_profile(
        (0, 3e-5, 0)
    ).asarray()
    M = res[1]

    # The same with a GenericMaterial with two parallel materials
    const_law_1 = ElasticPlastic(E=5000, fy=5, Eh=0, eps_su=2e-3)
    const_law_2 = ElasticPlastic(E=5000, fy=5, Eh=0, eps_su=2e-3)
    const_law = Parallel([const_law_1, const_law_2])
    mat = GenericMaterial(constitutive_law=const_law, density=600)
    geo = RectangularGeometry(width=100, height=100, material=mat)
    section = BeamSection(geometry=geo)

    res = section.section_calculator.integrate_strain_profile(
        (0, 3e-5, 0)
    ).asarray()
    M_p = res[1]

    # Check they are the same
    assert math.isclose(M, M_p, rel_tol=1e-6)

    # Use different weights
    const_law_1 = ElasticPlastic(E=1000, fy=5, Eh=0, eps_su=2e-3)
    const_law_2 = ElasticPlastic(E=1000, fy=5, Eh=0, eps_su=2e-3)
    const_law = Parallel(
        constitutive_laws=[const_law_1, const_law_2], weights=[7.0, 3.0]
    )
    geo = RectangularGeometry(width=100, height=100, material=mat)
    section = BeamSection(geometry=geo)

    res = section.section_calculator.integrate_strain_profile(
        (0, 3e-5, 0)
    ).asarray()
    M_p = res[1]

    # Check they are the same
    assert math.isclose(M, M_p, rel_tol=1e-6)


def test_section_parallel_marin_concrete_tension():
    """Test a section reacting in tension with Marin integrator."""
    compression = ParabolaRectangle(-20)
    tension = UserDefined([-0.01, 0, 0.0002], [0, 0, 3])
    const_law = Parallel([compression, tension])

    mat = ConcreteMC2010(fck=30, constitutive_law=const_law)

    geo = RectangularGeometry(width=100, height=100, material=mat)

    # Use fiber integrator
    section = BeamSection(geometry=geo, integrator='fiber', mesh_size=0.0001)

    res = section.section_calculator.integrate_strain_profile(
        (0, 4e-5, 0)
    ).asarray()
    M_f = res[1]

    # Use marin integrator
    section = BeamSection(geometry=geo)

    res = section.section_calculator.integrate_strain_profile(
        (0, 4e-5, 0)
    ).asarray()
    M_m = res[1]

    # Check they are the same
    assert math.isclose(M_f, M_m, rel_tol=1e-3)


def test_issue_cracked_properties():
    """Test for issue #297: Bug in Cracked Properties.

    This test shows that when computing the cracked properties before
    moment curvature the algorithm fails, while it works when calculating it
    afterwards.
    """
    # Define geometry parameters
    diameter = 610
    thickness = 10

    # Create materials
    concrete = ConcreteEC2_2004(fck=45, alpha_cc=0.85, gamma_c=1.5)
    steel = ElasticPlasticMaterial(E=210000, fy=355 / 1.05, density=7850)

    # Create geometry
    pile_gross = CircularGeometry(
        diameter=diameter, material=steel, n_points=1000
    )
    pile_concrete = CircularGeometry(
        diameter=diameter - 2 * thickness, material=concrete, n_points=1000
    )
    pile_steel = pile_gross - pile_concrete
    pile_geometry = pile_steel + pile_concrete
    pile_section = BeamSection(geometry=pile_geometry, integrator='fiber')

    # Calculate cracked properties before
    cracked_properties_before = calculate_elastic_cracked_properties(
        pile_section
    )

    # Compute moment curvature
    pile_section.section_calculator.calculate_moment_curvature()

    # Calculate cracked properties after
    cracked_properties_after = calculate_elastic_cracked_properties(
        pile_section
    )

    # Check that the result is the same
    assert cracked_properties_before.isclose(
        cracked_properties_after, rtol=1e-3, atol=1e-6
    )


def test_mn_full_domain():
    """Test calculating the full MN interaction domain."""
    # Set parameters
    width = 250
    height = 500
    diameter_reinf = 25
    cover = 50

    fck = 45
    fyk = 500
    Es = 200e3
    epsuk = 6e-2

    # Create materials
    concrete = ConcreteEC2_2004(fck=fck)
    reinforcement = ReinforcementEC2_2004(fyk=fyk, Es=Es, ftk=fyk, epsuk=epsuk)

    # Create geometry
    z_reinforcement = height / 2 - cover - diameter_reinf / 2
    y_reinforcement = width / 2 - cover - diameter_reinf / 2
    geometry = RectangularGeometry(
        width=width, height=height, material=concrete
    )

    for z in (-z_reinforcement, z_reinforcement):
        geometry = add_reinforcement_line(
            geometry,
            (z, -y_reinforcement),
            (z, y_reinforcement),
            diameter_reinf,
            reinforcement,
            n=2,
        )

    # Create section
    section = BeamSection(geometry, integrator='fiber')

    # Calculate interaction domain for theta = 0
    interaction_domain_0 = (
        section.section_calculator.calculate_nm_interaction_domain(theta=0)
    )

    # Calculate interaction domain for theta = pi
    interaction_domain_180 = (
        section.section_calculator.calculate_nm_interaction_domain(theta=np.pi)
    )

    # Calculate the full interaction domain
    interaction_domain_full = (
        section.section_calculator.calculate_nm_interaction_domain(
            complete_domain=True
        )
    )

    # Combine theta = 0 and theta = 180 to obtain the full domain
    interaction_domain_full_combined_n = [
        *interaction_domain_0.n,
        *interaction_domain_180.n[-2::-1],
    ]
    interaction_domain_full_combined_my = [
        *interaction_domain_0.m_y,
        *interaction_domain_180.m_y[-2::-1],
    ]

    assert (
        len(interaction_domain_full.n)
        == len(interaction_domain_0.n) + len(interaction_domain_180.n) - 1
    )
    assert np.allclose(
        interaction_domain_full.n, interaction_domain_full_combined_n
    )
    assert np.allclose(
        interaction_domain_full.m_y, interaction_domain_full_combined_my
    )


@pytest.mark.parametrize('integrator', ['fiber', 'marin'])
def test_issue_gross_props_after_calculation(integrator):
    """Test for issue #303.
    Bug in section.gross_properties in relation to calculate_moment_curvature.

    This test shows that when computing the gross properties before
    another calculation it works, but after it does not work anymore.

    Fixed with PR #315.
    """
    # ===========================================================
    # Test 1: Rectangular section
    # ===========================================================

    # Create materials
    concrete = ConcreteMC2010(fck=40)
    reinforcement = ReinforcementMC2010(
        fyk=500, Es=200000, ftk=500, epsuk=0.075
    )

    # Create geometry
    width = 300
    height = 500
    cover = 50

    geo = RectangularGeometry(width=width, height=height, material=concrete)
    geo = add_reinforcement_line(
        geo=geo,
        coords_i=(-width / 2 + cover, -height / 2 + cover),
        coords_j=(width / 2 - cover, -height / 2 + cover),
        diameter=16,
        material=reinforcement,
        n=4,
    )

    section = BeamSection(geometry=geo, integrator=integrator)
    gp_before = section.gross_properties

    res = section.section_calculator.calculate_bending_strength()
    m_1 = -res.m_y

    # This should be the cached one, so the same as before
    gp_after = section.gross_properties
    assert gp_before.isclose(gp_after, rtol=1e-3, atol=1e-6)

    # Now create a new section but compute first the strength
    section = BeamSection(geometry=geo, integrator=integrator)
    res = section.section_calculator.calculate_bending_strength()
    m_2 = -res.m_y

    gp_after = section.gross_properties

    # gp after and before should be the same
    assert gp_before.isclose(gp_after, rtol=1e-3, atol=1e-6)

    # m_1 and m_2 should be the same
    assert math.isclose(m_1, m_2, rel_tol=1e-3)

    # ===========================================================
    # Test 2: Different section (from issue #303)
    # ===========================================================
    b = 300  # mm
    b0 = 200
    d = 200
    d1 = 200
    cover = 50

    polygon = Polygon(
        [
            (-b / 2, d / 2),
            (-b / 2, -d / 2),
            (-b0 / 2, -d / 2),
            (-b0 / 2, -d / 2 - d1),
            (b0 / 2, -d / 2 - d1),
            (b0 / 2, -d / 2),
            (b / 2, -d / 2),
            (b / 2, d / 2),
        ]
    )

    geometry = SurfaceGeometry(poly=polygon, material=concrete)

    geometry = add_reinforcement_line(
        geometry,
        (-b0 / 2 + cover, -d / 2 - d1 + cover),
        (b0 / 2 - cover, -d / 2 - d1 + cover),
        20,
        reinforcement,
        3,
    )

    section = BeamSection(geometry=geometry, integrator=integrator)
    gp_before = section.gross_properties

    res = section.section_calculator.calculate_moment_curvature()
    m_max1 = np.max(np.abs(res.m_y))

    # This should be the cached one, so the same as before
    gp_after = section.gross_properties
    assert gp_before.isclose(gp_after, rtol=1e-3, atol=1e-6)

    # Now create a new section but compute first the strength
    section = BeamSection(geometry=geometry, integrator=integrator)
    res = section.section_calculator.calculate_moment_curvature()
    m_max2 = np.max(np.abs(res.m_y))

    gp_after = section.gross_properties

    # gp after and before should be the same
    assert gp_before.isclose(gp_after, rtol=1e-3, atol=1e-6)

    # m_max1 and m_max2 should be the same
    assert math.isclose(m_max1, m_max2, rel_tol=1e-3)


@pytest.mark.parametrize(
    'b, h, n_bars, diameter, fck, fyk', [(200, 400, 4, 16, 30, 500)]
)
def test_section_strength_warning(b, h, n_bars, diameter, fck, fyk):
    """Test that a warning for no convergence is raised."""
    # Create materials to use
    concrete = ConcreteMC2010(fck)
    steel = ReinforcementMC2010(fyk=fyk, Es=210000, ftk=fyk, epsuk=0.0675)

    # Create the section
    geo = RectangularGeometry(width=b, height=h, material=concrete)
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + 40, -h / 2 + 40),
        coords_j=(b / 2 - 40, -h / 2 + 40),
        diameter=diameter,
        material=steel,
        n=n_bars,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + 40, h / 2 - 40),
        coords_j=(b / 2 - 40, h / 2 - 40),
        diameter=diameter,
        material=steel,
        n=n_bars,
    )
    section = BeamSection(geo)

    # Compute bending strength without reaching equilibrium
    # This is fictitiously tested forcing a low max_iter
    with pytest.warns(NoConvergenceWarning):
        section.section_calculator.calculate_bending_strength(max_iter=5)


@pytest.mark.parametrize(
    'b, h, n_bars, diameter, fck, fyk', [(200, 400, 4, 16, 30, 500)]
)
def test_section_moment_curvature_warning(b, h, n_bars, diameter, fck, fyk):
    """Test that a warning for no convergence is raised."""
    # Create materials to use
    concrete = ConcreteMC2010(fck)
    steel = ReinforcementMC2010(fyk=fyk, Es=210000, ftk=fyk, epsuk=0.0675)

    # Create the section
    geo = RectangularGeometry(width=b, height=h, material=concrete)
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + 40, -h / 2 + 40),
        coords_j=(b / 2 - 40, -h / 2 + 40),
        diameter=diameter,
        material=steel,
        n=n_bars,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + 40, h / 2 - 40),
        coords_j=(b / 2 - 40, h / 2 - 40),
        diameter=diameter,
        material=steel,
        n=n_bars,
    )
    section = BeamSection(geo)
    n_u = section.section_calculator.calculate_limit_axial_load()[0]
    # Compute moment curvature with no warning
    res_good = section.section_calculator.calculate_moment_curvature(
        n=n_u * 0.5, max_iter=100
    )
    chi = res_good.chi_y.copy()

    # Compute moment curvature without reaching equilibrium.
    # The section itself always admits equilibrium: the lack of convergence
    # is forced artificially, only to trigger the warning and test that
    # the analysis is stopped at the last converged step. max_iter=1
    # is used because no root-finding method (bisection, Brent, ...) can
    # converge in a single iteration starting from a generic bracket.
    with pytest.warns(NoConvergenceWarning):
        res = section.section_calculator.calculate_moment_curvature(
            n=n_u * 0.5, max_iter=1, chi=chi
        )

    # Check that the curvature arrays are the same up to the last
    # convergence point
    assert len(res.chi_y) < len(res_good.chi_y)
    assert np.allclose(
        res.chi_y,
        res_good.chi_y[: len(res.chi_y)],
        rtol=1e-5,
        atol=1e-8,
    )


@pytest.mark.filterwarnings('ignore:Fictitious warning:RuntimeWarning')
@pytest.mark.parametrize(
    'b, h, n_bars, diameter, fck, fyk', [(200, 400, 4, 16, 30, 500)]
)
def test_section_moment_curvature_warning_after_other_warnings(
    b, h, n_bars, diameter, fck, fyk, monkeypatch
):
    """Test that the moment-curvature stops at the first step without
    convergence also when other warnings are recorded before.

    A constitutive law may raise a RuntimeWarning during the integration
    (as Popovics did for tensile strains before #393). If only the first
    recorded warning is checked, the NoConvergenceWarning is ignored and
    the analysis continues returning strain profiles that are not in
    equilibrium.
    """
    # Create materials to use
    concrete = ConcreteMC2010(fck)
    steel = ReinforcementMC2010(fyk=fyk, Es=210000, ftk=fyk, epsuk=0.0675)

    # Create the section
    geo = RectangularGeometry(width=b, height=h, material=concrete)
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + 40, -h / 2 + 40),
        coords_j=(b / 2 - 40, -h / 2 + 40),
        diameter=diameter,
        material=steel,
        n=n_bars,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + 40, h / 2 - 40),
        coords_j=(b / 2 - 40, h / 2 - 40),
        diameter=diameter,
        material=steel,
        n=n_bars,
    )
    section = BeamSection(geo)
    n_u = section.section_calculator.calculate_limit_axial_load()[0]
    res_good = section.section_calculator.calculate_moment_curvature(
        n=n_u * 0.5
    )
    chi = res_good.chi_y.copy()

    # Every integration raises a fictitious RuntimeWarning, as done for
    # instance by the Popovics law for tensile strains
    integrator = section.section_calculator.integrator
    integrate = integrator.integrate_strain_response_on_geometry

    def integrate_with_warning(*args, **kwargs):
        warnings.warn('Fictitious warning of a law', RuntimeWarning)
        return integrate(*args, **kwargs)

    monkeypatch.setattr(
        integrator,
        'integrate_strain_response_on_geometry',
        integrate_with_warning,
    )

    # Lack of convergence forced with max_iter=1 (see
    # test_section_moment_curvature_warning)
    with pytest.warns(NoConvergenceWarning):
        res = section.section_calculator.calculate_moment_curvature(
            n=n_u * 0.5, max_iter=1, chi=chi
        )

    # The analysis must be stopped at the first step without convergence
    assert len(res.chi_y) < len(res_good.chi_y)
    assert np.allclose(
        res.chi_y,
        res_good.chi_y[: len(res.chi_y)],
        rtol=1e-5,
        atol=1e-8,
    )


@pytest.mark.parametrize(
    'b, h, n_bars, diameter, fck, fyk', [(200, 400, 4, 16, 30, 500)]
)
def test_section_mm_domain_warning(b, h, n_bars, diameter, fck, fyk):
    """Test that a warning for no convergence is raised."""
    # Create materials to use
    concrete = ConcreteMC2010(fck)
    steel = ReinforcementMC2010(fyk=fyk, Es=210000, ftk=fyk, epsuk=0.0675)

    # Create the section
    geo = RectangularGeometry(width=b, height=h, material=concrete)
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + 40, -h / 2 + 40),
        coords_j=(b / 2 - 40, -h / 2 + 40),
        diameter=diameter,
        material=steel,
        n=n_bars,
    )
    geo = add_reinforcement_line(
        geo,
        coords_i=(-b / 2 + 40, h / 2 - 40),
        coords_j=(b / 2 - 40, h / 2 - 40),
        diameter=diameter,
        material=steel,
        n=n_bars,
    )
    section = BeamSection(geo)
    n_u = section.section_calculator.calculate_limit_axial_load()[0]
    # Compute moment curvature with no warning
    res_good = section.section_calculator.calculate_mm_interaction_domain(
        n=n_u * 0.5, max_iter=100
    )

    # Compute moment curvature without reaching equilibrium
    # This is fictitiously tested forcing a low max_iter
    with pytest.warns(NoConvergenceWarning):
        res = section.section_calculator.calculate_mm_interaction_domain(
            n=n_u * 0.5, max_iter=5
        )

    # Check that the results arrays have the same size
    assert len(res.m_y) == len(res_good.m_y)


def test_perimeter_multipolygon():
    """Test calculating the perimeter of a multipolygon.

    This resoves issue #329.
    """
    mat = ElasticMaterial(E=210000, density=7850)
    rect1 = SurfaceGeometry(
        poly=Polygon([(0, 0), (100, 0), (100, 10), (0, 10)]),
        material=mat,
    )
    rect2 = SurfaceGeometry(
        poly=Polygon([(0, 200), (100, 200), (100, 210), (0, 210)]),
        material=mat,
    )

    compound = CompoundGeometry([rect1, rect2])
    section = BeamSection(compound, integrator='marin')

    with pytest.warns(InformationWarning):
        gp = section.gross_properties

    assert math.isclose(gp.perimeter, 0)


def test_wide_section():
    """Test calculating the moment-curvature relation for a wide section.

    Regression test for #362. Based on the geometry from the quickstart example
    with an increased width.
    """
    # Create a concrete and a reinforcement
    fck = 45
    fyk = 500
    ftk = 550
    Es = 200000
    epsuk = 0.07

    concrete = ConcreteEC2_2004(fck=fck)
    reinforcement = ReinforcementEC2_2004(fyk=fyk, Es=Es, ftk=ftk, epsuk=epsuk)

    # Create a rectangular geometry
    width = 1000
    height = 500

    geometry = RectangularGeometry(
        width=width, height=height, material=concrete
    )

    # Add reinforcement
    diameter_reinf = 25
    cover = 50

    geometry = add_reinforcement(
        geometry,
        (
            -width / 2 + cover + diameter_reinf / 2,
            -height / 2 + cover + diameter_reinf / 2,
        ),
        diameter_reinf,
        reinforcement,
    )  # The add_reinforcement function returns a CompoundGeometry
    geometry = add_reinforcement(
        geometry,
        (
            width / 2 - cover - diameter_reinf / 2,
            -height / 2 + cover + diameter_reinf / 2,
        ),
        diameter_reinf,
        reinforcement,
    )

    # Create section
    section = BeamSection(geometry)

    # Calculate the moment-curvature response
    moment_curvature = section.section_calculator.calculate_moment_curvature()

    assert moment_curvature is not None


def test_marin_integrator_two_reinforcement_materials():
    """Test using Marin integrator on a geometry with two different
    reinforcement materials present.

    Regression test for #368. Based on geometry from quickstart example.
    """
    # Create a concrete and a reinforcement
    fck = 45
    fyk = 500
    ftk = 550
    Es = 200000
    epsuk = 0.07

    concrete = ConcreteEC2_2004(fck=fck)
    reinforcement_1 = ReinforcementEC2_2004(
        fyk=fyk, Es=Es, ftk=ftk, epsuk=epsuk
    )
    reinforcement_2 = ReinforcementEC2_2004(
        fyk=fyk, Es=Es, ftk=ftk, epsuk=epsuk
    )

    # Create a rectangular geometry
    width = 250
    height = 500

    geometry = RectangularGeometry(
        width=width, height=height, material=concrete
    )

    # Add reinforcement
    diameter_reinf = 25
    cover = 50
    n_bars_top = 2
    n_bars_bot = 4

    coords_bottom_reinf = (
        (
            -width / 2 + cover + diameter_reinf / 2,
            -height / 2 + cover + diameter_reinf / 2,
        ),
        (
            width / 2 - cover - diameter_reinf / 2,
            -height / 2 + cover + diameter_reinf / 2,
        ),
    )
    coords_top_reinf = (
        (
            -width / 2 + cover + diameter_reinf / 2,
            height / 2 - cover - diameter_reinf / 2,
        ),
        (
            width / 2 - cover - diameter_reinf / 2,
            height / 2 - cover - diameter_reinf / 2,
        ),
    )

    geometry_one_material = add_reinforcement_line(
        geometry,
        *coords_bottom_reinf,
        diameter_reinf,
        reinforcement_1,
        n_bars_bot,
    )
    geometry_one_material = add_reinforcement_line(
        geometry_one_material,
        *coords_top_reinf,
        diameter_reinf,
        reinforcement_1,
        n_bars_top,
    )
    geometry_two_materials = add_reinforcement_line(
        geometry,
        *coords_bottom_reinf,
        diameter_reinf,
        reinforcement_1,
        n_bars_bot,
    )
    geometry_two_materials = add_reinforcement_line(
        geometry_two_materials,
        *coords_top_reinf,
        diameter_reinf,
        reinforcement_2,
        n_bars_top,
    )

    # Create section, make sure that the Marin integrator is used
    section_one_material = BeamSection(
        geometry_one_material, integrator='marin'
    )
    section_two_materials = BeamSection(
        geometry_two_materials, integrator='marin'
    )

    # Trigger formulation of integration data by integrating a dummy strain
    # profile
    bending_strength_one_material = (
        section_one_material.section_calculator.calculate_bending_strength()
    ).m_y
    bending_strength_two_materials = (
        section_two_materials.section_calculator.calculate_bending_strength()
    ).m_y

    assert math.isclose(
        bending_strength_one_material, bending_strength_two_materials
    )


def test_section_with_web_reinforcement():
    """Test a section with web reinforcement.

    Calculating the strain plane of this section with the convergence criterion
    and tolerance of v0.7.1 does not give equilibrium.
    """
    # Set parameters
    fck = 45
    fyk = 500
    ftk = fyk * 1.08
    Es = 200000
    epsuk = 0.07

    gamma_c = 1.5
    alpha_cc = 0.85
    gamma_s = 1.15

    # Geometri
    width = 400
    height = 1200

    # Armering - lengde
    cover = 50

    phi_s = 16
    # s_l = 100
    n_s = 11

    # Create materials
    concrete = ConcreteEC2_2004(
        fck=fck, alpha_cc=alpha_cc, gamma_c=gamma_c, constitutive_law='sargin'
    )
    reinforcement = ReinforcementEC2_2004(
        fyk=fyk, Es=Es, ftk=ftk, epsuk=epsuk, gamma_s=gamma_s
    )

    # Create geometry
    geometry = RectangularGeometry(
        width=width, height=height, material=concrete
    )

    z_bar = -height / 2 + cover + phi_s / 2
    x_bar = -width / 2 + cover + phi_s / 2
    for x in (x_bar, -x_bar):
        geometry = add_reinforcement_line(
            geometry,
            (x, z_bar),
            (x, -z_bar),
            diameter=phi_s,
            material=reinforcement,
            n=n_s,
        )

    geometry

    # Create section
    section = BeamSection(geometry=geometry, integrator='fiber')

    # Calculate the bending strength
    bending_strength = section.section_calculator.calculate_bending_strength(
        theta=np.pi
    )
    strain_plane_bending_strength = np.array(
        [
            bending_strength.eps_a,
            bending_strength.chi_y,
            bending_strength.chi_z,
        ]
    )

    # Calculate the strain plane corresponding to the bending strength
    strain_plane_iterative = np.array(
        section.section_calculator.calculate_strain_profile(
            n=bending_strength.n,
            my=bending_strength.m_y,
            mz=bending_strength.m_z,
        ).to_list()
    )

    # Assert
    assert np.allclose(strain_plane_bending_strength, strain_plane_iterative)


def _rc_section_with_tension_law(
    width, height, diameter, n_bars, tension, integrator
):
    """Create a rectangular RC section with or without tensile strength."""
    law = ParabolaRectangle(fc=30)
    if tension:
        law = Parallel([law, ElasticFragileTension(fct=2.9, Ec=33000)])
    concrete = ConcreteMC2010(fck=30, constitutive_law=law)
    steel = ReinforcementMC2010(
        fyk=500, Es=200000, ftk=540, epsuk=0.05, gamma_s=1.15
    )
    geometry = RectangularGeometry(
        width=width, height=height, material=concrete
    )
    geometry = add_reinforcement_line(
        geometry,
        (-width / 2 + 50, -height / 2 + 50),
        (width / 2 - 50, -height / 2 + 50),
        diameter,
        steel,
        n=n_bars,
    )
    geometry = add_reinforcement_line(
        geometry,
        (-width / 2 + 50, height / 2 - 50),
        (width / 2 - 50, height / 2 - 50),
        diameter,
        steel,
        n=2,
    )
    return BeamSection(geometry=geometry, integrator=integrator)


@pytest.mark.parametrize('integrator', ['marin', 'fiber'])
@pytest.mark.parametrize(
    'width, height, diameter, n_bars, n',
    [
        (300, 500, 16, 3, 0),
        (300, 500, 25, 5, 0),
        (400, 400, 20, 3, -1500e3),
        (1000, 200, 12, 7, 0),
    ],
)
def test_bending_strength_elasticfragiletension(
    width, height, diameter, n_bars, n, integrator
):
    """Test that the tensile strength of concrete does not change the
    ultimate limits of a reinforced concrete section.
    """
    with_tension = _rc_section_with_tension_law(
        width, height, diameter, n_bars, True, integrator
    ).section_calculator
    no_tension = _rc_section_with_tension_law(
        width, height, diameter, n_bars, False, integrator
    ).section_calculator

    # The axial load limits are not affected
    assert math.isclose(with_tension.n_min, no_tension.n_min)
    assert math.isclose(with_tension.n_max, no_tension.n_max)

    # The bending strength is found for the same failure, and the small part
    # of concrete that is not cracked has a small contribution
    res_tension = with_tension.calculate_bending_strength(n=n)
    res_no_tension = no_tension.calculate_bending_strength(n=n)

    assert math.isclose(res_tension.n, n, abs_tol=1e-6 * abs(no_tension.n_min))
    assert math.isclose(res_tension.m_y, res_no_tension.m_y, rel_tol=5e-3)
    assert math.isclose(res_tension.chi_y, res_no_tension.chi_y, rel_tol=5e-2)


@pytest.mark.parametrize(
    'eps_a, chi_y, integrator',
    [
        (0.0, -1e-7, 'marin'),
        (0.0, -3e-7, 'marin'),
        (2e-5, -3e-7, 'marin'),
        (0.0, -2e-6, 'marin'),
        (-1e-4, -4e-6, 'marin'),
        (5e-5, 2e-6, 'marin'),
        (5e-5, 0.0, 'marin'),
        (1e-4, 0.0, 'marin'),
        (0.0, -1e-7, 'fiber'),
        (0.0, -3e-7, 'fiber'),
        (2e-5, -3e-7, 'fiber'),
        (5e-5, 0.0, 'fiber'),
        (1e-4, 0.0, 'fiber'),
    ],
)
def test_integrate_strain_profile_elasticfragiletension(
    eps_a, chi_y, integrator
):
    """Test the integration of an elastic-fragile tension law against a fine
    numerical integration of the stresses.
    """
    width, height = 300, 500
    fct, Ec = 2.9, 33000
    law = ElasticFragileTension(fct=fct, Ec=Ec)
    geometry = RectangularGeometry(
        width=width,
        height=height,
        material=GenericMaterial(density=2500, constitutive_law=law),
    )
    section = BeamSection(
        geometry=geometry, integrator=integrator, mesh_size=0.001
    )

    res = section.section_calculator.integrate_strain_profile(
        (eps_a, chi_y, 0)
    )

    # Midpoint rule on thin layers
    num = 200000
    z = (np.arange(num) + 0.5) * height / num - height / 2
    sig = law.get_stress(eps_a + chi_y * z)
    n_expected = np.sum(sig) * width * height / num
    m_expected = np.sum(sig * z) * width * height / num

    rel_tol = 1e-4 if integrator == 'marin' else 2e-2
    abs_tol = fct * width * height * 1e-6
    assert math.isclose(res.n, n_expected, rel_tol=rel_tol, abs_tol=abs_tol)
    assert math.isclose(
        res.m_y, m_expected, rel_tol=rel_tol, abs_tol=abs_tol * height
    )


@pytest.mark.parametrize('integrator', ['marin', 'fiber'])
def test_moment_curvature_elasticfragiletension(integrator):
    """Test the moment-curvature relation of a reinforced concrete section
    with tensile strength of concrete: the section is stiffer before cracking
    and reaches the same strength.
    """
    with_tension = _rc_section_with_tension_law(
        300, 500, 16, 3, True, integrator
    ).section_calculator
    no_tension = _rc_section_with_tension_law(
        300, 500, 16, 3, False, integrator
    ).section_calculator

    # Curvatures before cracking, after cracking and near failure
    chi = -np.array([1e-7, 2e-7, 3e-7, 7e-7, 2e-6, 4e-6, 1e-5, 3e-5, 6e-5])
    res_tension = with_tension.calculate_moment_curvature(chi=chi)
    res_no_tension = no_tension.calculate_moment_curvature(chi=chi)
    m_tension = np.abs(res_tension.m_y)
    m_no_tension = np.abs(res_no_tension.m_y)

    assert len(m_tension) == len(chi)

    # Before cracking the response is the one of the uncracked section
    gross = _rc_section_with_tension_law(
        300, 500, 16, 3, True, integrator
    ).gross_properties
    for i in range(3):
        assert m_tension[i] > 2 * m_no_tension[i]
        assert math.isclose(
            m_tension[i], gross.e_iyy * abs(chi[i]), rel_tol=0.1
        )

    # The moment at cracking is larger than the moment right after cracking
    assert m_tension[2] > m_tension[3]

    # After cracking the response tends to the one without tensile strength
    assert math.isclose(m_tension[-1], m_no_tension[-1], rel_tol=5e-3)
    assert np.all(m_tension[3:] >= m_no_tension[3:] * (1 - 1e-3))


def test_gross_properties_elasticfragiletension():
    """Test that adding the concrete tensile constitutive law does not change
    the section’s gross properties calculated at zero strain.
    """
    with_tension = _rc_section_with_tension_law(
        300, 500, 16, 3, True, 'marin'
    ).gross_properties
    no_tension = _rc_section_with_tension_law(
        300, 500, 16, 3, False, 'marin'
    ).gross_properties

    assert math.isclose(with_tension.ea, no_tension.ea)
    assert math.isclose(with_tension.e_iyy, no_tension.e_iyy)
    assert math.isclose(with_tension.e_izz, no_tension.e_izz)


# (fck, bottom bars (n, diameter), top bars (n, diameter) or None)
RC_SECTIONS_LAST_POINT = {
    # reinforcement ruptures before the concrete crushes
    'single_rupture': (45, (2, 16), None),
    'double_rupture': (45, (2, 16), (2, 12)),
    # concrete crushes before the reinforcement ruptures
    'single_crushing': (30, (3, 20), None),
    'double_crushing': (30, (3, 20), (2, 16)),
}


def _rc_rectangular_section(fck, bottom, top, integrator):
    """RC section 250 x 500 (parabola-rectangle law for concrete) with
    bars at 58 mm from the bottom and, if given, from the top edge.
    """
    concrete = ConcreteEC2_2004(fck=fck)
    reinforcement = ReinforcementEC2_2004(
        fyk=500, Es=200000, ftk=550, epsuk=0.04
    )
    geo = RectangularGeometry(width=250, height=500, material=concrete)
    for bars, y in ((bottom, -192), (top, 192)):
        if bars is None:
            continue
        n_bars, diameter = bars
        geo = add_reinforcement_line(
            geo, (-67, y), (67, y), diameter, reinforcement, n=n_bars
        )
    return BeamSection(geo, integrator=integrator)


@pytest.mark.parametrize('integrator', ['fiber', 'marin'])
@pytest.mark.parametrize('section_type', list(RC_SECTIONS_LAST_POINT))
@pytest.mark.parametrize('theta', [0, np.pi])
@pytest.mark.parametrize(
    'n_ref, factor',
    [
        ('n_min', 0.0),
        ('n_min', 0.2),
        ('n_min', 0.5),
        ('n_min', 0.8),
        ('n_max', 0.2),
    ],
)
def test_moment_curvature_last_point_equals_bending_strength(
    integrator, section_type, theta, n_ref, factor
):
    """The last point of the moment-curvature computed automatically is the
    ultimate curvature: it must coincide with the bending strength, and all
    the points must be in equilibrium with the axial load. Sections with
    single and double reinforcement, where the failure is due to the rupture
    of the reinforcement or to the crushing of concrete.
    """
    section = _rc_rectangular_section(
        *RC_SECTIONS_LAST_POINT[section_type], integrator
    )
    calculator = section.section_calculator
    n = factor * getattr(calculator, n_ref)

    res = calculator.calculate_moment_curvature(theta=theta, n=n)
    bending = calculator.calculate_bending_strength(theta=theta, n=n)

    assert len(res.chi_y) == 20
    for eps_a, chi_y, chi_z in zip(res.eps_a, res.chi_y, res.chi_z):
        n_int = calculator.integrator.integrate_strain_response_on_geometry(
            section.geometry, [eps_a, chi_y, chi_z]
        )[0]
        assert math.isclose(n_int, n, rel_tol=1e-6, abs_tol=1.0)
    assert math.isclose(res.chi_y[-1], bending.chi_y, rel_tol=1e-6)
    assert math.isclose(res.m_y[-1], bending.m_y, rel_tol=1e-5)
    assert math.isclose(res.eps_a[-1], bending.eps_a, rel_tol=1e-5)


# Synthetic dN(eps_0) functions for the solver with fixed curvature: the
# admissible range and the integrator are mocked, so that the bracket search
# and Brent's method work directly on analytic functions.
_SYNTHETIC_RANGE = (-0.01, 0.03)


def _synthetic_calculator(monkeypatch, dn_func):
    concrete = ConcreteEC2_2004(fck=30)
    geo = RectangularGeometry(width=100, height=100, material=concrete)
    section = BeamSection(geo)
    calculator = section.section_calculator
    monkeypatch.setattr(
        calculator,
        '_eps0_admissible_bounds',
        lambda *_: _SYNTHETIC_RANGE,
    )

    def integrate(_geo, strain, *_args, **_kwargs):
        return (dn_func(strain[0]), 0.0, 0.0, None)

    monkeypatch.setattr(
        calculator.integrator,
        'integrate_strain_response_on_geometry',
        integrate,
    )
    return section, calculator


@pytest.mark.parametrize(
    'dn_func, eps_0_start, expected',
    [
        # monotone function, one zero
        (lambda e: 1e6 * (e - 0.012), 0.0, 0.012),
        # two zeros on the same side: the closest one is found
        (lambda e: 1e9 * (e - 0.015) * (e - 0.017), 0.0, 0.015),
        # three zeros, start between the first two: the closest one
        (
            lambda e: -1e12 * (e + 0.005) * (e - 0.004) * (e - 0.02),
            0.002,
            0.004,
        ),
        # zero exactly on the upper bound (last step of a moment-curvature)
        (lambda e: 1e6 * (e - 0.03), 0.0, 0.03),
        # jump (e.g. cracking) with two zeros: the one before the jump
        (lambda e: 1e6 * (e - 0.008) - (5e3 if e > 0.01 else 0), 0.0, 0.008),
    ],
)
def test_fixed_curvature_synthetic_closest_zero(
    monkeypatch, dn_func, eps_0_start, expected
):
    """The solver with fixed curvature finds the zero of dN closest to the
    starting point, also with several zeros, and the zero on the bound.
    """
    section, calc = _synthetic_calculator(monkeypatch, dn_func)
    with warnings.catch_warnings():
        warnings.simplefilter('error', NoConvergenceWarning)
        eps_0 = calc._find_equilibrium_fixed_curvature(
            section.geometry, 0.0, -1e-5, eps_0_start
        )[0]
    assert math.isclose(eps_0, expected, abs_tol=1e-9)
    assert abs(dn_func(eps_0)) <= 1e-2


@pytest.mark.parametrize(
    'dn_func',
    [
        # no zero in the admissible range
        lambda e: 1e6 * (e - 0.05),
        # dN jumps across zero without a zero
        lambda e: -1e3 if e < 0.01 else 1e3,
    ],
)
def test_fixed_curvature_synthetic_no_equilibrium(monkeypatch, dn_func):
    """Without a zero of dN in the admissible range a NoConvergenceWarning
    is raised.
    """
    section, calc = _synthetic_calculator(monkeypatch, dn_func)
    with pytest.warns(NoConvergenceWarning):
        calc._find_equilibrium_fixed_curvature(
            section.geometry, 0.0, -1e-5, 0.0
        )


@pytest.mark.parametrize('eps_0_a', [-0.02, 0.04])
def test_find_bracket_start_outside_range(eps_0_a):
    """The bracket search raises an error if the starting point is outside
    the admissible range.
    """
    concrete = ConcreteEC2_2004(fck=30)
    geo = RectangularGeometry(width=100, height=100, material=concrete)
    calc = BeamSection(geo).section_calculator
    eps_0_min, eps_0_max = _SYNTHETIC_RANGE
    with pytest.raises(ValueError, match='outside the admissible range'):
        calc._find_bracket(
            lambda e: e,
            eps_0_a,
            eps_0_a,
            eps_0_min,
            eps_0_max,
            eps_0_min,
            eps_0_max,
        )


def test_parallel_sargin_marin():
    """Test calculating the bending strength with a parallel constitutive law
    where one of the laws make use of the __marin__ method on the base class.

    This is a regression test for #402.
    """
    # Arrange
    fck = 35
    width = 200
    height = 500
    cover = 50
    concrete = ConcreteEC2_2004(fck=fck, constitutive_law='sargin')
    tension = ElasticFragileTension(
        fct=concrete.fctm, Ec=concrete.constitutive_law.get_tangent(0)
    )
    parallel = Parallel([concrete.constitutive_law, tension])
    concrete = ConcreteEC2_2004(fck=fck, constitutive_law=parallel)
    reinforcement = ReinforcementEC2_2004(
        fyk=500, ftk=500, Es=200e3, epsuk=5e-2
    )
    geometry = RectangularGeometry(width, height, concrete)
    geometry = add_reinforcement_line(
        geometry,
        (-width / 2 + cover, -height / 2 + cover),
        (width / 2 - cover, -height / 2 + cover),
        16,
        reinforcement,
        2,
    )

    section_marin = BeamSection(geometry, integrator='marin')

    # Act
    bending_strength_marin = (
        section_marin.section_calculator.calculate_bending_strength()
    )

    # Assert
    assert bending_strength_marin is not None
