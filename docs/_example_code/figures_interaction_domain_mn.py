"""Plot the light and dark figures of the N-M interaction domain.

From the repository root, run this with StructuralCodes and Matplotlib
available to write the PNGs and the animated GIFs to docs/theory::

    py -m docs._example_code.figures_interaction_domain_mn

Add --show to preview the figures and the animations in Matplotlib without
saving them.

This could also be added to the CI/CD pipeline to ensure that the figures are
always up to date with the current implementation of the solver.
"""

import argparse
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import animation
from matplotlib.figure import Figure

from structuralcodes.codes import set_design_code
from structuralcodes.geometry import (
    RectangularGeometry,
    add_reinforcement_line,
)
from structuralcodes.materials.concrete import create_concrete
from structuralcodes.materials.reinforcement import create_reinforcement
from structuralcodes.sections import GenericSection

OUTPUT = Path('docs/theory')

# Section parameters
HEIGHT = 400
WIDTH = 200
COVER = 40  # distance of the rebar axis from the edge
DIAMETER_REBARS = 16
N_BARS = 4
FCK = 25
FYK = 450
FTK = FYK
ES = 200_000
EPS_UK = 0.0075

# One color per field of the deformation domain (field 1 to 6)
FIELD_COLORS = (
    'tab:blue',
    'tab:orange',
    'tab:green',
    'tab:red',
    'tab:purple',
    'tab:brown',
)
STRAIN_LIMITS = (-0.01, 0.01)
PNG_DPI = 150
GIF_DPI = 100


@dataclass
class _Data:
    geometry: RectangularGeometry
    domain: object  # one strain profile per point


def _data() -> _Data:
    """Create the section and compute the interaction domain."""
    set_design_code('ec2_2004')
    concrete = create_concrete(FCK)
    reinforcement = create_reinforcement(fyk=FYK, Es=ES, ftk=FTK, epsuk=EPS_UK)

    geometry = RectangularGeometry(WIDTH, HEIGHT, concrete)
    for z in (-HEIGHT / 2 + COVER, HEIGHT / 2 - COVER):
        geometry = add_reinforcement_line(
            geo=geometry,
            coords_i=(-WIDTH / 2 + COVER, z),
            coords_j=(WIDTH / 2 - COVER, z),
            diameter=DIAMETER_REBARS,
            material=reinforcement,
            n=N_BARS,
        )
    section = GenericSection(geometry, integrator='fiber')

    return _Data(
        geometry=geometry,
        domain=section.section_calculator.calculate_nm_interaction_domain(
            theta=0,
            num_1=10,
            num_2=20,
            num_3=30,
            num_4=10,
            num_5=10,
            num_6=20,
        ),
    )


def _strain_profile(ax, eps_a, k_y, field, **kwargs):
    """Plot the strain profile over the height of the section."""
    return ax.plot(
        [eps_a - k_y * HEIGHT / 2, eps_a + k_y * HEIGHT / 2],
        [-HEIGHT / 2, HEIGHT / 2],
        '-',
        color=FIELD_COLORS[field - 1],
        **kwargs,
    )


def _pivot_points(ax, eps_a, k_y, field):
    """Mark the strains at the top fibre and at the bottom limit fibre.

    In fields 5 and 6 the bottom limit is the concrete edge, otherwise it is
    the bottom reinforcement.
    """
    shift = 0 if field in (5, 6) else COVER
    return ax.plot(
        [eps_a - k_y * (HEIGHT / 2 - shift), eps_a + k_y * HEIGHT / 2],
        [-HEIGHT / 2 + shift, HEIGHT / 2],
        'o',
        color=FIELD_COLORS[field - 1],
    )


def _setup_axes(fig, data, foreground):
    """Create the three axes and draw the parts shared by all figures."""
    ax_section, ax_strain, ax_domain = fig.subplots(1, 3)

    # Section with reinforcement
    ax_section.set_title('Section')
    x, y = data.geometry.geometries[0].polygon.exterior.xy
    ax_section.fill(x, y, color='lightgrey', edgecolor=foreground)
    theta = np.linspace(0, 2 * np.pi, 100)
    for bar in data.geometry.point_geometries:
        ax_section.fill(
            np.cos(theta) * bar.diameter / 2 + bar.x,
            np.sin(theta) * bar.diameter / 2 + bar.y,
            color='red',
            edgecolor=foreground,
        )
    ax_section.set_aspect('equal')

    # Strain profiles, aligned with the height of the section
    ax_strain.set_title('Strain profiles')
    ax_strain.set_xlabel('Strain')
    ax_strain.set_ylabel('Height [mm]')
    ax_strain.axvline(0.0, linestyle='--', color=foreground, lw=1.0)
    # Tensile strains on the left
    ax_strain.set_xlim(STRAIN_LIMITS[1], STRAIN_LIMITS[0])
    ax_strain.set_ylim(ax_section.get_ylim())

    # Interaction domain
    ax_domain.set_title('Interaction domain MN')
    ax_domain.set_xlabel('M [kNm]')
    ax_domain.set_ylabel('N [kN]')
    ax_domain.axhline(0.0, linestyle='--', color=foreground, lw=1.0)
    ax_domain.axvline(0.0, linestyle='--', color=foreground, lw=1.0)
    ax_domain.plot(
        -data.domain.m_y * 1e-6,
        data.domain.n * 1e-3,
        color=foreground,
        lw=0.75,
    )
    ax_domain.set_xlim(ax_domain.get_xlim())
    ax_domain.set_ylim(ax_domain.get_ylim())

    return ax_section, ax_strain, ax_domain


def _draw(fig, data, foreground):
    """Draw the static figure with all the strain profiles."""
    _, ax_strain, ax_domain = _setup_axes(fig, data, foreground)
    domain = data.domain
    for field in range(1, 7):
        in_field = domain.field_num == field
        strains = domain.strains[in_field]
        for j, (eps_a, k_y) in enumerate(strains[:, :2]):
            _strain_profile(ax_strain, eps_a, k_y, field)
            if j in (0, len(strains) - 1):
                _pivot_points(ax_strain, eps_a, k_y, field)
        ax_domain.plot(
            -domain.m_y[in_field] * 1e-6,
            domain.n[in_field] * 1e-3,
            '-o',
            color=FIELD_COLORS[field - 1],
        )


def _animate(fig, data, foreground) -> animation.FuncAnimation:
    """Create the animation that adds one strain profile per frame."""
    ax_section, ax_strain, ax_domain = _setup_axes(fig, data, foreground)
    domain = data.domain
    neutral_axis = ax_section.axhline(np.nan, color=foreground, lw=1.5)
    # The frames only add artists inside fixed limits: compute the layout once
    # and freeze it, instead of recomputing it for every frame
    fig.draw_without_rendering()
    fig.set_layout_engine('none')
    artists = []
    state = {'field': 0}

    def init():
        # Clear the frames already drawn, needed when the animation restarts
        for artist in artists:
            artist.remove()
        artists.clear()
        state['field'] = 0
        neutral_axis.set_ydata([np.nan, np.nan])
        return []

    def update(frame):
        eps_a, k_y = domain.strains[frame, :2]
        field = domain.field_num[frame]
        z_na = -eps_a / k_y if k_y != 0 else np.nan
        neutral_axis.set_ydata([z_na, z_na])
        artists.extend(_strain_profile(ax_strain, eps_a, k_y, field, lw=0.75))
        if field != state['field']:
            state['field'] = field
            artists.extend(_pivot_points(ax_strain, eps_a, k_y, field))
        artists.extend(
            ax_domain.plot(
                -domain.m_y[frame] * 1e-6,
                domain.n[frame] * 1e-3,
                'o',
                color=FIELD_COLORS[field - 1],
            )
        )
        return []

    return animation.FuncAnimation(
        fig,
        update,
        frames=len(domain.m_y),
        init_func=init,
        interval=80,
        repeat=True,
        repeat_delay=1000,
    )


def main(save: bool = True) -> None:
    """Create the figures.

    Create the figures and save them in docs/theory if save is true, or show
    them in Matplotlib without saving them.
    """
    make_figure = Figure if save else plt.figure
    data = _data()
    # Keep a reference to the animations, or they are garbage collected
    # before plt.show() runs them
    animations = []
    for theme in ('light', 'dark'):
        style = 'dark_background' if theme == 'dark' else 'default'
        background = '#141619' if theme == 'dark' else 'white'
        with (
            plt.style.context(style),
            plt.rc_context({'axes.facecolor': background}),
        ):
            foreground = plt.rcParams['text.color']

            fig = make_figure(figsize=(12, 4), layout='tight')
            _draw(fig, data, foreground)
            if save:
                fig.savefig(
                    OUTPUT / f'Figure_domain_mn_{theme}.png',
                    dpi=PNG_DPI,
                    transparent=True,
                )

            fig = make_figure(figsize=(12, 4), layout='tight')
            ani = _animate(fig, data, foreground)
            if save:
                # GIF has no alpha channel: use the theme background
                ani.save(
                    OUTPUT / f'Figure_domain_mn_{theme}.gif',
                    writer='pillow',
                    dpi=GIF_DPI,
                    savefig_kwargs={'facecolor': background},
                )
            else:
                animations.append(ani)
    if not save:
        plt.show()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        '--show',
        action='store_true',
        help='Display the figures in Matplotlib.',
    )
    main(save=not parser.parse_args().show)
