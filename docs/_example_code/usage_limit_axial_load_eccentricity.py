"""Example code for the limit axial load at a given eccentricity."""

import matplotlib.pyplot as plt
import numpy as np
from shapely import LineString, Polygon

from structuralcodes.codes.ec2_2004 import reinforcement_duct_props
from structuralcodes.geometry import (
    RectangularGeometry,
    add_reinforcement_line,
)
from structuralcodes.materials.concrete import ConcreteEC2_2004
from structuralcodes.materials.reinforcement import ReinforcementEC2_2004
from structuralcodes.sections import BeamSection

# Define parameters
fck = 30
fyk = 500
Es = 200000
ductility_class = 'C'
width = 300
height = 500
diameter_bar = 20
cover = 50
n_bars_layer = 3
eccentricity = 150  # Load point above the centroid, in mm

# Create materials
concrete = ConcreteEC2_2004(fck=fck)
reinforcement = ReinforcementEC2_2004(
    fyk=fyk,
    Es=Es,
    **reinforcement_duct_props(fyk=fyk, ductility_class=ductility_class),
)

# Create a rectangular geometry with its centroid in the origin, and one
# layer of reinforcement at the top and one at the bottom
geom = RectangularGeometry(width=width, height=height, material=concrete)
for z_coord in (
    -height / 2 + cover + diameter_bar / 2,
    height / 2 - cover - diameter_bar / 2,
):
    geom = add_reinforcement_line(
        geo=geom,
        coords_i=(-width / 2 + cover + diameter_bar / 2, z_coord),
        coords_j=(width / 2 - cover - diameter_bar / 2, z_coord),
        diameter=diameter_bar,
        material=reinforcement,
        n=n_bars_layer,
    )


def crossings(nm, e=0):
    """Return the points where the line My = N * e crosses an NM domain.

    The points on the boundary of the domain are sorted by axial force,
    compression first.
    """
    n_line = 2 * np.array([nm.n.min(), nm.n.max()])
    line = LineString(np.column_stack((n_line, e * n_line)))
    domain = Polygon(np.column_stack((nm.n, nm.m_y))).buffer(0)
    points = domain.exterior.intersection(line)
    return sorted((p.x, p.y) for p in getattr(points, 'geoms', [points]))


# Method 1: keep the section in the centroid. A force N acting at
# z = eccentricity is the same as N in the origin plus My = N * eccentricity,
# so the limit is where the line My = N * eccentricity leaves the domain.
section = BeamSection(geometry=geom)
nm = section.section_calculator.calculate_nm_interaction_domain(
    complete_domain=True
)
(n_comp_1, m_comp_1), (n_tens_1, m_tens_1) = crossings(nm, eccentricity)

# Method 2: translate the geometry so that the load point is in the origin.
# Loads act in the origin, so the limits are where the domain of the
# translated section crosses My = 0.
section_translated = BeamSection(geometry=geom.translate(dy=-eccentricity))
nm_translated = (
    section_translated.section_calculator.calculate_nm_interaction_domain(
        complete_domain=True
    )
)
(n_comp_2, _), (n_tens_2, _) = crossings(nm_translated)

# The limits for a centric load do not depend on the eccentricity
n_min, n_max = section.section_calculator.calculate_limit_axial_load()

print(f'Centric load:    N = {n_min * 1e-3:.0f} kN to {n_max * 1e-3:.0f} kN')
print(
    f'Method 1, e = {eccentricity} mm: '
    f'N = {n_comp_1 * 1e-3:.0f} kN to {n_tens_1 * 1e-3:.0f} kN'
)
print(
    f'Method 2, e = {eccentricity} mm: '
    f'N = {n_comp_2 * 1e-3:.0f} kN to {n_tens_2 * 1e-3:.0f} kN'
)

# Visualize the two domains and the limits at the given eccentricity
n_line = 2 * np.array([nm.n.min(), nm.n.max()])
fig, ax = plt.subplots()
ax.plot(nm.m_y * 1e-6, nm.n * 1e-3, '-k', label='Section in the centroid')
ax.plot(
    nm_translated.m_y * 1e-6,
    nm_translated.n * 1e-3,
    '--',
    color='tab:blue',
    label='Translated section',
)
ax.plot(
    eccentricity * n_line * 1e-6,
    n_line * 1e-3,
    ':',
    color='tab:gray',
    label=r'$M_{\mathrm{y}} = N e$',
)
ax.plot(
    [m_comp_1 * 1e-6, m_tens_1 * 1e-6],
    [n_comp_1 * 1e-3, n_tens_1 * 1e-3],
    'o',
    color='tab:green',
    label='Limits, method 1',
)
ax.plot(
    [0, 0],
    [n_comp_2 * 1e-3, n_tens_2 * 1e-3],
    's',
    mfc='none',
    color='tab:green',
    label='Limits, method 2',
)
ax.grid()
ax.set_xlabel(r'$M_{\mathrm{y}}$ [kNm]')
ax.set_ylabel(r'$N$ [kN]')
m_all = np.concatenate((nm.m_y, nm_translated.m_y))
ax.set_xlim(m_all.min() * 1.1e-6, m_all.max() * 1.1e-6)
ax.set_ylim(n_min * 1.1e-3, n_max * 1.5e-3)
ax.legend()
fig.tight_layout()
