"""Implementation of the beam section class."""

from __future__ import annotations  # To have clean hints of ArrayLike in docs

import math
import typing as t
import warnings

import numpy as np
from numpy.typing import ArrayLike
from scipy.linalg import lu_factor, lu_solve
from scipy.optimize import brentq
from shapely import MultiPolygon
from shapely.ops import unary_union

import structuralcodes.core._section_results as s_res
from structuralcodes.geometry import (
    CompoundGeometry,
    PointGeometry,
    SurfaceGeometry,
)
from structuralcodes.materials.basic import ElasticMaterial

from ..core.base import Section, SectionCalculator
from ..core.errors import InformationWarning, NoConvergenceWarning
from .section_integrators import SectionIntegrator, integrator_factory


class BeamSection(Section):
    """This is the implementation of the beam section.

    The section is a 2D geometry where Y axis is horizontal while Z axis is
    vertical.

    The moments and curvatures around Y and Z axes are assumed positive
    according to RHR.

    Attributes:
        geometry (Union(SurfaceGeometry, CompoundGeometry)): The geometry of
            the section.
        name (str): The name of the section.
        section_calculator (BeamSectionCalculator): The object responsible
            for performing different calculations on the section (e.g. bending
            strength, moment curvature, etc.).
    """

    geometry: CompoundGeometry
    section_calculator: BeamSectionCalculator

    def __init__(
        self,
        geometry: t.Union[SurfaceGeometry, CompoundGeometry],
        name: t.Optional[str] = None,
        integrator: t.Literal['marin', 'fiber'] = 'marin',
        **kwargs,
    ) -> None:
        """Initialize a BeamSection.

        Arguments:
            geometry (Union(SurfaceGeometry, CompoundGeometry)): The geometry
                of the section.
            name (str): The name of the section.
            integrator (str): The name of the SectionIntegrator to use.
            kwargs (dict): A collection of keyword arguments to pass on to the
                section calculator.

        Note:
            The BeamSection uses a BeamSectionCalculator for all
            calculations. The BeamSectionCalculator uses a SectionIntegrator
            for integrating over the section. Any additional keyword arguments
            used when creating the BeamSection are passed on to the
            SectionCalculator to customize the behaviour. See
            BeamSectionCalculator for available keyword arguments.
        """
        super().__init__(name=name, base_name='BeamSection')
        # Since only CompoundGeometry has the attribute geometries,
        # if a SurfaceGeometry is input, we create a CompoundGeometry
        # with only that geometry contained. After that all algorithms
        # work as usal.
        if isinstance(geometry, SurfaceGeometry):
            geometry = CompoundGeometry([geometry])
        self.geometry = geometry
        self.section_calculator = BeamSectionCalculator(
            sec=self, integrator=integrator, **kwargs
        )
        self._gross_properties = None

    @property
    def gross_properties(self) -> s_res.SectionProperties:
        """Return the gross properties of the section."""
        if self._gross_properties is None:
            self._gross_properties = (
                self.section_calculator._calculate_gross_section_properties()
            )
        return self._gross_properties


class BeamSectionCalculator(SectionCalculator):
    """Calculator class implementing analysis algorithms for code checks."""

    integrator: SectionIntegrator
    section: BeamSection

    def __init__(
        self,
        sec: BeamSection,
        integrator: t.Literal['marin', 'fiber'] = 'marin',
        **kwargs,
    ) -> None:
        """Initialize the BeamSectionCalculator.

        Arguments:
            section (BeamSection): The section object.
            integrator (str): The SectionIntegrator to be used for computations
                (default = 'marin').

        Note:
            When using `fiber` integrator the kwarg `mesh_size` can be used to
            specify a dimensionless number (between 0 and 1) specifying the
            size of the resulting mesh.
        """
        super().__init__(section=sec)
        # Select the integrator if specified
        self.integrator = integrator_factory(integrator)()
        # Mesh size used for Fibre integrator
        self.mesh_size = kwargs.get('mesh_size', 0.01)
        # triangulated_data used for Fibre integrator
        self.integration_data = None
        # Maximum and minimum axial load
        self._n_max = None
        self._n_min = None

    def _calculate_gross_section_properties(self) -> s_res.SectionProperties:
        """Calculates the gross section properties of the BeamSection.

        This function is private and called when the section is created.
        It stores the result into the result object.

        Returns:
            SectionProperties: The gross properties of the section.
        """
        # It will use the algorithms for beam sections
        gp = s_res.SectionProperties()

        # Computation of perimeter using shapely
        polygon = unary_union(
            [geo.polygon for geo in self.section.geometry.geometries]
        )
        if isinstance(polygon, MultiPolygon):
            gp.perimeter = 0.0
            warnings.warn(
                'Perimiter computation for a multi polygon is not defined.',
                category=InformationWarning,
            )
        else:
            gp.perimeter = polygon.exterior.length

        # Computation of area: this is taken directly from shapely
        gp.area = self.section.geometry.area
        # Computation of surface area, reinforcement area, EA (axial rigidity)
        # and mass: Morten -> problem with units! how do we deal with it?
        for geo in self.section.geometry.geometries:
            gp.ea += geo.area * geo.material.constitutive_law.get_tangent(
                eps=0
            )
            if geo.density is not None:
                # this assumes area in mm2 and density in kg/m3
                gp.mass += geo.area * geo.density * 1e-9

        for geo in self.section.geometry.point_geometries:
            gp.ea += geo.area * geo.material.constitutive_law.get_tangent(
                eps=0
            )
            gp.area_reinforcement += geo.area
            if geo.density is not None:
                # this assumes area in mm2 and density in kg/m3
                gp.mass += geo.area * geo.density * 1e-9

        # Computation of area moments
        #
        # Implementation idea:
        # Using integrator: we need to compute the following integrals:
        # E Sy = integr(E*z*dA)
        # E Sz = integr(E*y*dA)
        # E Iyy = integr(E*z*z*dA)
        # E Izz = integr(E*y*y*dA)
        # E Iyz = integr(E*y*z*dA)
        #
        # The first can be imagined as computing axial force
        # by integration of a E*z stress;
        # since eps = eps_a + ky * z - kz * y
        # E*z is the stress corresponding to an elastic material
        # with stiffness E and strain equal to z (i.e. eps_a and kz = 0,
        # ky = 1 )
        #
        # With the same idea we can integrate the other quantities.

        def compute_area_moments(geometry, material=None):
            # create a new dummy geometry from the original one
            # with dummy material
            geometry = geometry.from_geometry(
                geo=geometry, new_material=material
            )
            # Integrate a dummy strain profile for getting first and
            # second moment respect y axis and product moment
            (
                sy,
                iyy,
                iyz,
                integration_data,
            ) = self.integrator.integrate_strain_response_on_geometry(
                geometry,
                [0, 1, 0],
                # even if tempted we should not pass integration data here,
                # since the materials are different!
                integration_data=None,
                mesh_size=self.mesh_size,
            )
            # Change sign due to moment sign convention
            iyz *= -1
            # Integrate a dummy strain profile for getting first
            # and second moment respect z axis and product moment
            (
                sz,
                izy,
                izz,
                _,
            ) = self.integrator.integrate_strain_response_on_geometry(
                geometry,
                [0, 0, -1],
                integration_data=integration_data,
                mesh_size=self.mesh_size,
            )
            # Change sign due to moment sign convention
            izz *= -1

            # Compute reasonable value for absolute tolerance for checking iyz
            rel_tol = 1e-9
            abs_tol = 0.5 * (iyy + izz) * rel_tol

            # Check calculated cross moment
            if not math.isclose(iyz, izy, rel_tol=rel_tol, abs_tol=abs_tol):
                error_str = 'Something went wrong with computation of '
                error_str += f'moments of area: iyz = {iyz}, izy = {izy}.\n'
                error_str += 'They should be equal but are not!'
                raise RuntimeError(error_str)

            return sy, sz, iyy, izz, iyz

        # Create a dummy material for integration of area moments
        # This is used for J, S etc, not for E_J E_S etc
        dummy_mat = ElasticMaterial(E=1, density=1)
        # Computation of moments of area (material-independet)
        # Note: this could be un-meaningfull when many materials
        # are combined
        gp.sy, gp.sz, gp.iyy, gp.izz, gp.iyz = compute_area_moments(
            geometry=self.section.geometry, material=dummy_mat
        )

        # Computation of moments of area times E
        gp.e_sy, gp.e_sz, gp.e_iyy, gp.e_izz, gp.e_iyz = compute_area_moments(
            geometry=self.section.geometry
        )

        # Compute Centroid coordinates
        gp.cy = gp.e_sz / gp.ea
        gp.cz = gp.e_sy / gp.ea

        # Compute of moments of area relative to yz centroidal axes
        translated_geometry = self.section.geometry.translate(
            dx=-gp.cy, dy=-gp.cz
        )
        _, _, gp.iyy_c, gp.izz_c, gp.iyz_c = compute_area_moments(
            geometry=translated_geometry, material=dummy_mat
        )

        # Computation of moments of area times E
        _, _, gp.e_iyy_c, gp.e_izz_c, gp.e_iyz_c = compute_area_moments(
            geometry=translated_geometry
        )

        # Compute principal axes of inertia and principal inertia
        def find_principal_axes_moments(iyy, izz, iyz):
            eigres = np.linalg.eig(np.array([[iyy, iyz], [iyz, izz]]))
            max_idx = np.argmax(eigres[0])
            min_idx = 0 if max_idx == 1 else 1
            # The principal values are cast to real type to ensure no imaginary
            # part is present
            i11 = np.real(eigres[0][max_idx])
            i22 = np.real(eigres[0][min_idx])
            theta = np.real(
                np.arccos(np.dot(np.array([1, 0]), eigres[1][:, max_idx]))
            )
            return i11, i22, theta

        gp.i11, gp.i22, gp.theta = find_principal_axes_moments(
            gp.iyy_c, gp.izz_c, gp.iyz_c
        )
        gp.e_i11, gp.e_i22, gp.e_theta = find_principal_axes_moments(
            gp.e_iyy_c, gp.e_izz_c, gp.e_iyz_c
        )

        return gp

    def get_balanced_failure_strain(
        self, geom: CompoundGeometry, yielding: bool = False
    ) -> t.Tuple[float, float, float]:
        """Returns the strain profile corresponding to balanced failure.

        This is found from all ultimate strains for all materials, checking
        the minimum value of curvature.

        Arguments:
            geom (CompoundGeometry): The compund geometry.
            yielding (bool): consider yielding instead of ultimate strain,
                default = False.

        Returns:
            Tuple(float, float, List): It returns a tuple with, 1) Value of y
            coordinate for negative failure, 2) Value of y coordinate for
            positive failure, 3) Strain profile as a list with three values:
            axial strain, curvature y*, curvature z* (assumed zero since in the
            rotated frame y*z* it is a case of uniaxial bending).
        """
        chi_min = 1e10
        # Check if the section is a reinforced concrete section:
        # If it is, we need to obtain the "yield" strain of concrete
        # (-0.002 for default parabola-rectangle concrete)
        is_rc_section = self.section.geometry.reinforced_concrete

        # Pre-process all data to avoid expensive calls in the double loop
        # below
        geom_strain_data = {}
        all_geometries = geom.geometries + geom.point_geometries

        for g in all_geometries:
            # Initialize empty dict
            geom_strain_data.setdefault(
                g,
                {
                    'eps_p': None,
                    'eps_n': None,
                    'y_p': None,
                    'y_n': None,
                },
            )

            # Find ultimate strain given the 'yielding' arg to the function
            geom_strain_data[g]['eps_p'] = (
                g.material.constitutive_law.get_ultimate_strain(
                    yielding=yielding
                )[1]
            )

            # Find bounding coordinate
            if isinstance(g, SurfaceGeometry):
                geom_strain_data[g]['y_p'] = g.polygon.bounds[1]
            elif isinstance(g, PointGeometry):
                geom_strain_data[g]['y_p'] = g._point.coords[0][1]

            if isinstance(g, SurfaceGeometry):
                geom_strain_data[g]['y_n'] = g.polygon.bounds[3]
            elif isinstance(g, PointGeometry):
                geom_strain_data[g]['y_n'] = g._point.coords[0][1]

            # If the geometry is not concrete, don't get the yield strain
            # If it is not a reinforced concrete section, return
            # the yield strain if asked.
            is_concrete_geom = isinstance(g, SurfaceGeometry) and g.concrete

            use_yielding = (
                yielding
                if (
                    (is_rc_section and is_concrete_geom) or (not is_rc_section)
                )
                else False
            )

            geom_strain_data[g]['eps_n'] = (
                g.material.constitutive_law.get_ultimate_strain(
                    yielding=use_yielding
                )[0]
            )
        for g, this_geom_strain_data in geom_strain_data.items():
            # This is left on purpose: even if tempted we should not do
            # this check:
            # if g != other_g:
            eps_p = this_geom_strain_data['eps_p']
            y_p = this_geom_strain_data['y_p']
            for _, other_geom_strain_data in geom_strain_data.items():
                eps_n = other_geom_strain_data['eps_n']
                y_n = other_geom_strain_data['y_n']
                if y_p >= y_n:
                    continue
                chi = -(eps_p - eps_n) / (y_p - y_n)

                if chi < chi_min:
                    chi_min = chi
                    eps_0 = eps_n + chi_min * y_n
                    y_n_min = y_n
                    y_p_min = y_p

        y_p, y_n = y_p_min, y_n_min

        # In standard CRS negative curvature stretches bottom fiber
        strain = [eps_0, -chi_min, 0]
        return (y_n, y_p, strain)

    def _find_equilibrium_fixed_pivot(
        self,
        geom: CompoundGeometry,
        n: float,
        yielding: bool = False,
        max_iter: int = 100,
        tol: float = 1e-2,
    ) -> t.List[float]:
        r"""Find the equilibrium changing curvature fixed a pivot.
        The algorithm uses bisection algorithm between curvature
        of balanced failure and 0. Selected the pivot point as
        the top or the bottom one, the neutral axis is lowered or
        raised respectively.

        Arguments:
            geom (CompoundGeometry): A geometry in the rotated reference
                system.
            n (float): Value of external axial force needed to be equilibrated.
            yielding (bool): If true, the yielding strain is used as the
                ultimate one, therefore finding yielding strength and not
                ultimate strength
            max_iter (int): the maximum number of iterations in the iterative
                process (default = 100).
            tol (float): the tolerance for convergence test in terms of
                $\deltaN_a - \deltaN_b$ (default = 1e-2).

        Returns:
            List(float): 3 floats: Axial strain at (0,0), and curvatures of y*
            and z* axes. Note that being uniaxial bending,
            curvature along z* is 0.0.
        """
        # 1. Start with a balanced failure: this is found from all ultimate
        # strains for all materials, checking the minimum curvature value
        y_n, y_p, strain = self.get_balanced_failure_strain(geom, yielding)
        eps_p = strain[0] + strain[1] * y_p
        eps_n = strain[0] + strain[1] * y_n
        # Integrate this strain profile corresponding to balanced failure
        (
            n_int,
            _,
            _,
            integration_data,
        ) = self.integrator.integrate_strain_response_on_geometry(
            geom,
            strain,
            integration_data=self.integration_data,
            mesh_size=self.mesh_size,
        )
        # save the triangulation data
        if self.integration_data is None and integration_data is not None:
            self.integration_data = integration_data

        # Check if there is equilibrium with this strain distribution
        chi_a = strain[1]
        dn_a = n_int - n
        # It may occur that dn_a is already almost zero (in equilibrium)
        if abs(dn_a) <= 1e-2:
            # return the equilibrium position
            return [strain[0], chi_a, 0]
        chi_b = -1e-13
        if n_int < n:
            # Too much compression, raise NA
            pivot = y_p
            strain_pivot = eps_p
        else:
            # Too much tension, lower NA
            pivot = y_n
            strain_pivot = eps_n
        eps_0 = strain_pivot - chi_b * pivot
        n_int, _, _, _ = self.integrator.integrate_strain_response_on_geometry(
            geom, [eps_0, chi_b, 0], integration_data=self.integration_data
        )
        dn_b = n_int - n
        it = 0
        while (abs(dn_a - dn_b) > tol) and (it < max_iter):
            chi_c = (chi_a + chi_b) / 2.0
            eps_0 = strain_pivot - chi_c * pivot
            (
                n_int,
                _,
                _,
                _,
            ) = self.integrator.integrate_strain_response_on_geometry(
                geom, [eps_0, chi_c, 0], integration_data=self.integration_data
            )
            dn_c = n_int - n
            if dn_c * dn_a < 0:
                chi_b = chi_c
                dn_b = dn_c
            else:
                chi_a = chi_c
                dn_a = dn_c
            it += 1
        if it >= max_iter:
            msg = 'BeamSectionCalculator::_find_equilibrium_fixed_pivot\n\t'
            msg += 'Maximum number of iterations reached.'
            msg += f' Last iteration reached a unbalance of {dn_c:.3e}'
            warnings.warn(
                message=msg,
                category=NoConvergenceWarning,
            )
        # Found equilibrium
        # Return the strain distribution
        return [eps_0, chi_c, 0]

    def _eps0_admissible_bounds(
        self, geom: CompoundGeometry, curv: float
    ) -> t.Tuple[float, float]:
        r"""Return the admissible range of eps_0 for a fixed curvature.

        For a fixed curvature the strain is linear over the section,
        $\varepsilon = \varepsilon_0 + \chi y$. Each geometry must remain
        within its ultimate strains, and since the strain is linear it is
        sufficient to check the extreme coordinates of each geometry. The
        intersection of all the admissible intervals gives the range
        [eps_0_min, eps_0_max] where no material has failed.

        Arguments:
            geom (CompoundGeometry): The (rotated) geometry.
            curv (float): The value of curvature.

        Returns:
            Tuple(float, float): The minimum and maximum admissible eps_0. If
            eps_0_min > eps_0_max no admissible strain profile exists for the
            given curvature (i.e. the curvature exceeds the ultimate one).
        """
        eps_0_min = -np.inf
        eps_0_max = np.inf
        for g in geom.geometries + geom.point_geometries:
            eps_n, eps_p = g.material.constitutive_law.get_ultimate_strain()
            if isinstance(g, SurfaceGeometry):
                ys = (g.polygon.bounds[1], g.polygon.bounds[3])
            else:
                ys = (g.y,)
            for y in ys:
                eps_0_min = max(eps_0_min, eps_n - curv * y)
                eps_0_max = min(eps_0_max, eps_p - curv * y)
        return eps_0_min, eps_0_max

    def _find_bracket(
        self,
        dn_func: t.Callable[[float], float],
        eps_0_a: float,
        dn_a: float,
        eps_0_min: float,
        eps_0_max: float,
        dn_min: float,
        dn_max: float,
        delta: float = 1e-4,
        num_scan: int = 100,
    ) -> t.Optional[t.Tuple[float, float, float, float]]:
        """Find the bracket containing the zero of dN closest to eps_0_a.

        The admissible range is explored from eps_0_a in both directions,
        alternating sides, with steps that start from delta and grow
        exponentially up to a maximum step max((eps_0_max - eps_0_min) /
        num_scan, delta), then linearly. The first change of sign found gives
        the bracket. In this way:

        - the zero closest to eps_0_a is found, on whichever side it is (up
          to the current step), since both sides advance by the same steps;
          the sign of dN at the bounds would only tell whether the number of
          zeros on that side is odd or even, not where the first one is;
        - dN is checked only at the ends of each step, so two zeros (or a
          zero and a jump) in the same step are jumped over; since no step
          is longer than the maximum step, this cannot happen for two zeros
          farther apart than the maximum step;
        - the search is cheap when delta is a good estimate of the move of
          the solution (e.g. from the two previous steps of a
          moment-curvature analysis), and the doubling of the step recovers
          quickly when it is not.

        The starting point eps_0_a is not clipped here: it must be already
        inside the admissible range (_find_equilibrium_fixed_curvature clips
        the solution of the previous step before calling this method).

        Returns:
            Optional[Tuple[float, float, float, float]]: eps_0_l, dn_l,
            eps_0_r, dn_r, or None if no change of sign is found.

        Raises:
            ValueError: If eps_0_a is outside the admissible range.
        """
        # This should not be needed, here just for extra-safety:
        if not eps_0_min <= eps_0_a <= eps_0_max:
            raise ValueError(
                f'The starting point eps_0_a = {eps_0_a:.6e} is outside the '
                f'admissible range [{eps_0_min:.6e}, {eps_0_max:.6e}].'
            )
        # The maximum step is not lower than the estimate delta: when the
        # solution moves by more than range / num_scan in one step, a lower
        # cap would cut the steps after the first one, and the search would
        # continue linearly
        max_step = max((eps_0_max - eps_0_min) / num_scan, delta)
        step = delta
        # The dictionaries are keyed by the side of the search: +1 towards
        # eps_0_max, -1 towards eps_0_min
        # Last point (eps_0, dN) visited on each side, starting from eps_0_a
        prev = {1: (eps_0_a, dn_a), -1: (eps_0_a, dn_a)}
        # Bound of the admissible range (eps_0, dN) on each side: fixed during
        # the search
        admissible_bound = {1: (eps_0_max, dn_max), -1: (eps_0_min, dn_min)}
        # True while the side has not reached its bound yet (False from the
        # start if eps_0_a is already on that side of the admissible range).
        # It specifies whether the search is still active on that side, not
        # whether the bracket has been found.
        active = {1: eps_0_max > eps_0_a, -1: eps_0_min < eps_0_a}
        # The search continues while at least one side is still active
        while any(active.values()):
            for side in (1, -1):
                if not active[side]:
                    continue
                eps_p, dn_p = prev[side]
                eps_b = eps_p + side * step
                if side * (eps_b - admissible_bound[side][0]) >= 0:
                    eps_b, dn_b = admissible_bound[side]
                    active[side] = False
                else:
                    dn_b = dn_func(eps_b)
                if dn_p * dn_b <= 0:
                    return (eps_p, dn_p, eps_b, dn_b)
                prev[side] = (eps_b, dn_b)
            step = min(2 * step, max_step)
        return None

    def _find_equilibrium_fixed_curvature(
        self,
        geom: CompoundGeometry,
        n: float,
        curv: float,
        eps_0: float,
        max_iter: int = 100,
        tol: float = 1e-2,
        eps_0_step: t.Optional[float] = None,
    ) -> t.Tuple[float, float, float]:
        r"""Find strain profile with equilibrium with fixed curvature.

        Given curvature and external axial force, find the strain profile that
        makes internal and external axial force in equilibrium.

        The search of eps_0 is restricted to the admissible range where no
        material exceeds its ultimate strain:

        1. dN is computed at eps_0 (clipped to the admissible range) and at
           the two bounds. If dN is (almost) zero at a bound, that bound is
           the solution (e.g. last step of a moment-curvature analysis).
        2. The bracket containing the zero closest to eps_0 is searched in
           both directions, with steps starting from eps_0_step (if given)
           that grow exponentially up to a maximum value.
        3. The zero is found within the bracket with Brent's method.

        Arguments:
            geom (CompounGeometry): The geometry.
            n (float): The external axial load.
            curv (float): The value of curvature.
            eps_0 (float): A first attempt for eps_0, the axial strain at the
                reference point (e.g. the solution of the previous step of a
                moment-curvature analysis). It is clipped to the admissible
                range.
            max_iter (int): the maximum number of iterations in the iterative
                process (default = 100).
            tol (float): the tolerance on the unbalance of axial force
                $|\Delta N|$ for accepting a solution (default = 1e-2).
                Brent's method iterates on eps_0 down to machine precision,
                so tol does not stop the iterations: it is used to accept
                a solution (also at eps_0, at the bounds of the admissible
                range and at the ends of the bracket) and to detect jumps
                of $\Delta N$ across zero.
            eps_0_step (Optional[float]): An estimate of the move of eps_0
                from the given first attempt to the solution, used as first
                step of the bracket search. Only its absolute value is used,
                since the search explores both directions; values lower than
                1e-7 are raised to 1e-7 (default = None, i.e. 1e-4).
                calculate_moment_curvature extrapolates it from the two
                previous steps.

        Returns:
            Tuple(float, float, float): The axial strain and the two
            curvatures.
        """
        # Cache of computed values: Brent's method evaluates again the ends
        # of the bracket, which are already known
        cache = {}

        def _dn(eps):
            if eps in cache:
                return cache[eps]
            n_int, _, _, integration_data = (
                self.integrator.integrate_strain_response_on_geometry(
                    geom,
                    [eps, curv, 0],
                    integration_data=self.integration_data,
                )
            )
            if self.integration_data is None and integration_data is not None:
                self.integration_data = integration_data
            cache[eps] = n_int - n
            return cache[eps]

        eps_0_min, eps_0_max = self._eps0_admissible_bounds(geom, curv)
        if eps_0_min > eps_0_max:
            msg = (
                'BeamSectionCalculator::_find_equilibrium_fixed_curvature\n\t'
                f'The curvature {curv:.6e} exceeds the ultimate curvature: no '
                'strain profile exists where all materials are within their '
                'ultimate strains.'
            )
            warnings.warn(message=msg, category=NoConvergenceWarning)
            return [eps_0, curv, 0]

        # Start from previous position of N.A., clipped to admissible range
        eps_0_a = min(max(eps_0, eps_0_min), eps_0_max)
        dn_a = _dn(eps_0_a)
        # It may occur that dn_a is already almost zero (in equilibrium)
        if abs(dn_a) <= tol:
            return [eps_0_a, curv, 0]

        # Unbalance at the bounds of the admissible range
        dn_min = _dn(eps_0_min)
        dn_max = _dn(eps_0_max)
        # The solution may lie exactly on a bound (e.g. the last step of a
        # moment-curvature analysis, where one material is exactly at its
        # ultimate strain)
        for eps_bound, dn_bound in ((eps_0_max, dn_max), (eps_0_min, dn_min)):
            if abs(dn_bound) <= tol:
                return [eps_bound, curv, 0]

        delta = max(abs(eps_0_step), 1e-7) if eps_0_step else 1e-4
        bracket = self._find_bracket(
            _dn, eps_0_a, dn_a, eps_0_min, eps_0_max, dn_min, dn_max, delta
        )
        if bracket is None:
            msg = (
                'BeamSectionCalculator::_find_equilibrium_fixed_curvature\n\t'
                f'No equilibrium can be found for curvature {curv:.6e}: '
                'the unbalance does not change sign in the admissible range '
                f'eps_0 = [{eps_0_min:.6e}, {eps_0_max:.6e}] '
                f'(dN = [{dn_min:.3e}, {dn_max:.3e}]).'
            )
            warnings.warn(message=msg, category=NoConvergenceWarning)
            return [eps_0_a, curv, 0]
        eps_l, dn_l, eps_r, dn_r = bracket
        for eps_c, dn_c in ((eps_l, dn_l), (eps_r, dn_r)):
            if abs(dn_c) <= tol:
                return [eps_c, curv, 0]

        # Find the zero inside the bracket with Brent's method
        eps_0_c, info = brentq(
            _dn,
            min(eps_l, eps_r),
            max(eps_l, eps_r),
            xtol=1e-14,
            rtol=4 * np.finfo(float).eps,
            maxiter=max_iter,
            full_output=True,
            disp=False,
        )
        dn_c = _dn(eps_0_c)
        if not info.converged:
            msg = 'BeamSectionCalculator::_find_equilibrium_fixed_curvature'
            msg += '\n\tMaximum number of iterations reached. '
            msg += f' Last iteration reached a unbalance of {dn_c:.3e}'
            warnings.warn(message=msg, category=NoConvergenceWarning)
        elif abs(dn_c) > tol:
            # The bracket collapsed on a point where dN jumps across zero
            msg = (
                'BeamSectionCalculator::_find_equilibrium_fixed_curvature\n\t'
                f'No equilibrium can be found for curvature {curv:.6e}: '
                f'dN jumps across zero at eps_0 = {eps_0_c:.6e} '
                f'(unbalance {dn_c:.3e}).'
            )
            warnings.warn(message=msg, category=NoConvergenceWarning)
        return [eps_0_c, curv, 0]

    def calculate_limit_axial_load(self):
        """Compute axial force limits for uniform section strain.

        The method takes the compressive and tensile strain limits from the
        balanced failure profile. It applies each strain uniformly across the
        section with both curvatures set to zero and integrates the resulting
        stresses to obtain the axial force. Materials can develop different
        stresses under the same strain.

        Returns:
            tuple[float, float]: Axial force limits ``(n_min, n_max)``.
        """
        # Find balanced failure to get strain limits
        y_n, y_p, strain = self.get_balanced_failure_strain(
            geom=self.section.geometry, yielding=False
        )
        eps_p = strain[0] + strain[1] * y_p
        eps_n = strain[0] + strain[1] * y_n

        n_min, _, _, integration_data = (
            self.integrator.integrate_strain_response_on_geometry(
                self.section.geometry,
                [eps_n, 0, 0],
                integration_data=self.integration_data,
                mesh_size=self.mesh_size,
            )
        )
        n_max, _, _, _ = self.integrator.integrate_strain_response_on_geometry(
            self.section.geometry,
            [eps_p, 0, 0],
            integration_data=integration_data,
        )

        if self.integration_data is None and integration_data is not None:
            self.integration_data = integration_data
        return n_min, n_max

    @property
    def n_min(self) -> float:
        """Return minimum axial load.

        In most situations, this is the capacity in compression.
        """
        if self._n_min is None:
            self._n_min, self._n_max = self.calculate_limit_axial_load()
        return self._n_min

    @property
    def n_max(self) -> float:
        """Return maximum axial load.

        In most situations, this is the capacity in tension.
        """
        if self._n_max is None:
            self._n_min, self._n_max = self.calculate_limit_axial_load()
        return self._n_max

    def check_axial_load(self, n: float):
        """Check if axial load n is within section limits.

        Raises:
            ValueError: If axial load cannot be carried by the section.
        """
        if n < self.n_min or n > self.n_max:
            error_str = f'Axial load {n} cannot be taken by section.\n'
            error_str += f'n_min = {self.n_min} / n_max = {self.n_max}'
            raise ValueError(error_str)

    def _rotate_integration_data(self, theta: float):
        """Rotate triangulated data of angle theta."""
        rotated_integration_data = []
        for tr in self.integration_data:
            T = np.array(
                [
                    [np.cos(theta), -np.sin(theta)],
                    [np.sin(theta), np.cos(theta)],
                ]
            )
            coords = np.vstack((tr[0], tr[1]))
            coords_r = T @ coords
            rotated_integration_data.append(
                (coords_r[0, :], coords_r[1, :], tr[2], tr[3])
            )
        self.integration_data = rotated_integration_data

    @t.overload
    def integrate_strain_profile(
        self, strain: ArrayLike, integrate: t.Literal['stress'] = 'stress'
    ) -> s_res.IntegrateStrainForceResult: ...

    @t.overload
    def integrate_strain_profile(
        self, strain: ArrayLike, integrate: t.Literal['modulus']
    ) -> s_res.IntegrateStrainStiffnessResult: ...

    def integrate_strain_profile(
        self,
        strain: ArrayLike,
        integrate: t.Literal['stress', 'modulus'] = 'stress',
    ) -> t.Union[
        s_res.IntegrateStrainForceResult, s_res.IntegrateStrainStiffnessResult
    ]:
        """Integrate a strain profile returning stress resultants or tangent
        section stiffness matrix.

        Arguments:
            strain (ArrayLike): Represents the deformation plane. The strain
                should have three entries representing respectively: axial
                strain (At 0,0 coordinates), curv_y, curv_z.
            integrate (str): a string indicating the quantity to integrate over
                the section. It can be 'stress' or 'modulus'. When 'stress'
                is selected, the return value will be the stress resultants N,
                My, Mz, while if 'modulus' is selected, the return will be the
                tangent section stiffness matrix (default is 'stress').

        Returns:
            Returns:
            IntegrateStrainForcesResult
                When ``integrate="stress"``.

            IntegrateStrainStiffnessResult
                When ``integrate="modulus"``.

        Examples:
            result = self.integrate_strain_profile(strain,integrate='modulus')
            # `result` will contain the tangent stiffness matrix (a 3x3 array)

            result = self.integrate_strain_profile(strain)
            # `result` will contain section forces (N, My, Mz)

        Raises:
            ValueError: If a unkown value is passed to the `integrate`
            parameter.
        """
        result = self.integrator.integrate_strain_response_on_geometry(
            geo=self.section.geometry,
            strain=strain,
            integrate=integrate,
            integration_data=self.integration_data,
            mesh_size=self.mesh_size,
        )

        # Save triangulation data for future use
        if self.integration_data is None and result[-1] is not None:
            self.integration_data = result[-1]

        # manage the returning from integrate_strain_response_on_geometry:
        # this function returns one of the two:
        # a. float, float, float, integration_data
        #       (i.e. N, My, Mz, integration_data)
        # b. (NDArray, integration_data)
        #       (i.e. section stiff matrix, integration_data)
        # We need to return only forces or stifness
        # (without triangulation data)
        if integrate == 'stress':
            return s_res.IntegrateStrainForceResult(
                eps_a=strain[0],
                chi_y=strain[1],
                chi_z=strain[2],
                n=result[0],
                m_y=result[1],
                m_z=result[2],
                section=self.section,
            )
        if integrate == 'modulus':
            return s_res.IntegrateStrainStiffnessResult(tangent=result[0])
        raise Exception(
            'integrate argument not valid. Valid options: stress and modulus'
        )

    def calculate_bending_strength(
        self, theta=0, n=0, max_iter: int = 100, tol: float = 1e-2
    ) -> s_res.UltimateBendingMomentResults:
        r"""Calculates the bending strength for given inclination of n.a. and
        axial load.

        Arguments:
            theta (float): Inclination of n.a. respect to section y axis in
                radians, default = 0.
            n (float): Axial load applied to the section (+: tension, -:
                compression), default = 0.
            max_iter (int): the maximum number of iterations in the iterative
                bisection process (default = 100).
            tol (float): the tolerance for convergence test in terms of
                $\deltaN_a - \deltaN_b$ (default = 1e-2).

        Returns:
            UltimateBendingMomentResults: The results from the calculation.

        Note:
            If the equilibrium cannot be found, a NoConvergenceWarning is
            raised (by default an error). If it is not an error for the
            warnings filters of the user (e.g. it is ignored), the result of
            the last iteration is returned: it may not be in equilibrium, and
            its axial force n is the one of the returned strain profile, not
            the given one.
        """
        # Check if the section can carry the axial load
        self.check_axial_load(n=n)

        # Compute the bending strength with the bisection algorithm
        # Rotate the section of angle theta
        rotated_geom = self.section.geometry.rotate(-theta)
        if self.integration_data is not None:
            # Rotate also triangulated data!
            self._rotate_integration_data(-theta)

        # Find the strain distribution corresponding to failure and equilibrium
        # with external axial force
        strain = self._find_equilibrium_fixed_pivot(
            rotated_geom, n, max_iter=max_iter, tol=tol
        )
        # Compute the internal forces with this strain distribution
        N, My, Mz, _ = self.integrator.integrate_strain_response_on_geometry(
            geo=rotated_geom,
            strain=strain,
            integration_data=self.integration_data,
        )

        # Rotate back to section CRS TODO Check
        T = np.array(
            [[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]]
        )
        M = T @ np.array([[My], [Mz]])
        if self.integration_data is not None:
            # Rotate back also triangulated data!
            self._rotate_integration_data(theta)
        # Rotate also curvature!
        strain_rotated = T @ np.array([[strain[1]], [strain[2]]])

        # Create result object
        res = s_res.UltimateBendingMomentResults()
        res.theta = theta
        res.n = N
        res.chi_y = strain_rotated[0, 0]
        res.chi_z = strain_rotated[1, 0]
        res.eps_a = strain[0]
        res.m_y = M[0, 0]
        res.m_z = M[1, 0]
        res.section = self.section

        return res

    def _prepare_chi_array(
        self,
        rotated_geom,
        n,
        num_pre_yield,
        num_post_yield,
        chi_first,
        max_iter,
        tol,
    ):
        # Find ultimate curvature from the strain distribution
        # corresponding to failure and equilibrium with external axial
        # force
        # This could not converge, let's catch the warning to customize
        # the message
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always', NoConvergenceWarning)
            strain = self._find_equilibrium_fixed_pivot(
                rotated_geom, n, max_iter=max_iter, tol=tol
            )
            chi_ultimate = strain[1]
        # Other warnings (e.g. a RuntimeWarning raised by a constitutive
        # law) may be recorded before the NoConvergenceWarning: look for
        # it among all the recorded warnings. The other recorded warnings
        # are discarded.
        warn = next(
            (x for x in w if issubclass(x.category, NoConvergenceWarning)),
            None,
        )
        if warn is not None:
            new_msg = (
                f'\nBeamSectionCalculator::calculate_moment_curvature'
                f'\n\tNo convergence during computation of ultimate'
                f' curvature. Please check results properly.\n'
                f'{warn.message}'
            )
            warnings.warn(new_msg, NoConvergenceWarning)
        # Find the yielding curvature
        # This could not converge, let's catch the warning to customize
        # the message
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always', NoConvergenceWarning)
            strain = self._find_equilibrium_fixed_pivot(
                rotated_geom, n, yielding=True, max_iter=max_iter, tol=tol
            )
            chi_yield = strain[1]
        # Other warnings (e.g. a RuntimeWarning raised by a constitutive
        # law) may be recorded before the NoConvergenceWarning: look for
        # it among all the recorded warnings. The other recorded warnings
        # are discarded.
        warn = next(
            (x for x in w if issubclass(x.category, NoConvergenceWarning)),
            None,
        )
        if warn is not None:
            new_msg = (
                f'\nBeamSectionCalculator::calculate_moment_curvature'
                f'\n\tNo convergence during computation of yielding'
                f' curvature. Please check results properly.\n'
                f'{warn.message}'
            )
            warnings.warn(new_msg, NoConvergenceWarning)

        if chi_ultimate * chi_yield < 0:
            # They cannot have opposite signs!
            raise ValueError(
                'Curvature at yield and ultimate cannot have opposite signs!'
            )

        # Make sure the sign of the first curvature matches the sign of the
        # yield curvature
        chi_first *= -1.0 if chi_first * chi_yield < 0 else 1.0

        # The first curvature should be less than the yield curvature
        if abs(chi_first) >= abs(chi_yield):
            chi_first = chi_yield / num_pre_yield

        # Define the array of curvatures
        if abs(chi_ultimate) <= abs(chi_yield) + 1e-8:
            # We don't want a plastic branch in the analysis
            # this is done to speed up analysis
            chi = np.linspace(chi_first, chi_yield, num_pre_yield)
        else:
            chi = np.concatenate(
                (
                    np.linspace(
                        chi_first,
                        chi_yield,
                        num_pre_yield - 1,
                        endpoint=False,
                    ),
                    np.linspace(chi_yield, chi_ultimate, num_post_yield + 1),
                )
            )
        return chi

    def calculate_moment_curvature(
        self,
        theta: float = 0.0,
        n: float = 0.0,
        chi_first: float = 1e-8,
        num_pre_yield: int = 10,
        num_post_yield: int = 10,
        chi: t.Optional[ArrayLike] = None,
        max_iter: int = 100,
        tol: float = 1e-2,
    ) -> s_res.MomentCurvatureResults:
        r"""Calculates the moment-curvature relation for given inclination of
        n.a. and axial load.

        Arguments:
            theta (float): Inclination of n.a. respect to y axis in radians,
                default = 0.
            n (float): Axial load applied to the section (+: tension, -:
                compression), default = 0.
            chi_first (float): The first value of the curvature, default =
                1e-8.
            num_pre_yield (int): Number of points before yielding. Note that
                the yield curvature will be at the num_pre_yield-th point in
                the result array, default = 10.
            num_post_yield (int): Number of points after yielding, default =
                10.
            chi (Optional[ArrayLike]): An ArrayLike with curvatures to
                calculate the moment response for. If chi is None, the array is
                constructed from chi_first, num_pre_yield and num_post_yield.
                If chi is not None, chi_first, num_pre_yield and num_post_yield
                are disregarded, and the provided chi is used directly in the
                calculations.
            max_iter (int): the maximum number of iterations in the iterative
                process (default = 100).
            tol (float): the tolerance on the unbalance of axial force
                (default = 1e-2). It is used as $|\Delta N_a - \Delta N_b|$
                in the bisection for the yield and ultimate curvatures, and
                as $|\Delta N|$ for accepting the equilibrium at each step
                (see _find_equilibrium_fixed_curvature). NOTE: in future PR,
                this will be uniformly used as $|\Delta_N|$ for all the steps,
                and the bisection will be done on $|\Delta_N|$ instead of
                $|\Delta N_a - \Delta N_b|$.

        Returns:
            MomentCurvatureResults: The calculation results.

        Note:
            If the equilibrium cannot be found at a step, a
            NoConvergenceWarning is raised and the analysis is stopped at
            that step. By default the warnings of StructuralCodes are errors,
            so an exception is raised. If the NoConvergenceWarning is not an
            error for the warnings filters of the user (e.g. it is ignored),
            the results contain only the previous steps, all in equilibrium.
            A lack of convergence in the computation of the yield or
            ultimate curvature (when chi is None) raises a
            NoConvergenceWarning too, but it does not stop the analysis.

            The warnings of other categories raised during the computation
            of the steps and of the yield and ultimate curvatures (e.g. by a
            constitutive law) are not shown.
        """
        # Check if the section can carry the axial load
        self.check_axial_load(n=n)

        # Create an empty response object
        res = s_res.MomentCurvatureResults()
        res.section = self.section
        res.n = n
        # Rotate the section of angle theta
        rotated_geom = self.section.geometry.rotate(-theta)
        if self.integration_data is not None:
            # Rotate also triangulated data!
            self._rotate_integration_data(-theta)

        if chi is None:
            chi = self._prepare_chi_array(
                rotated_geom,
                n,
                num_pre_yield,
                num_post_yield,
                chi_first,
                max_iter,
                tol,
            )

        # prepare results
        eps_a = np.zeros_like(chi)
        my = np.zeros_like(chi)
        mz = np.zeros_like(chi)
        chi_y = np.zeros_like(chi)
        chi_z = np.zeros_like(chi)
        # Previous position of strain at (0,0)
        strain = [0, 0, 0]
        # For each value of curvature
        for i, curv in enumerate(chi):
            # find the new position of neutral axis for maintaining equilibrium
            # store the information in the results object for the current
            # value of curvature
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter('always', NoConvergenceWarning)
                # Estimate the change of eps_0 from the previous two steps
                # (scaled with the curvature increment): used as first step
                # of the bracket search
                eps_0_step = None
                if i >= 2 and chi[i - 1] != chi[i - 2]:
                    eps_0_step = (
                        (eps_a[i - 1] - eps_a[i - 2])
                        * (curv - chi[i - 1])
                        / (chi[i - 1] - chi[i - 2])
                    )
                strain = self._find_equilibrium_fixed_curvature(
                    rotated_geom,
                    n,
                    curv,
                    strain[0],
                    max_iter=max_iter,
                    tol=tol,
                    eps_0_step=eps_0_step,
                )
                (
                    _,
                    My,
                    Mz,
                    _,
                ) = self.integrator.integrate_strain_response_on_geometry(
                    geo=rotated_geom,
                    strain=strain,
                    integration_data=self.integration_data,
                )
                # Rotate back to section CRS
                T = np.array(
                    [
                        [np.cos(theta), -np.sin(theta)],
                        [np.sin(theta), np.cos(theta)],
                    ]
                )
                M = T @ np.array([[My], [Mz]])
                eps_a[i] = strain[0]
                my[i] = M[0, 0]
                mz[i] = M[1, 0]
                chi_mat = T @ np.array([[curv], [0]])
                chi_y[i] = chi_mat[0, 0]
                chi_z[i] = chi_mat[1, 0]
            # Other warnings (e.g. a RuntimeWarning raised by a constitutive
            # law) may be recorded before the NoConvergenceWarning: look for
            # it among all the recorded warnings. The other recorded warnings
            # are discarded.
            warn = next(
                (x for x in w if issubclass(x.category, NoConvergenceWarning)),
                None,
            )
            if warn is not None:
                new_msg = (
                    f'\nBeamSectionCalculator::calculate_moment_curvature\n'
                    f'\tNo convergence during computation of step {i}.'
                    f' The computation is stopped at the current step\n'
                    f'{warn.message}'
                )
                warnings.warn(new_msg, NoConvergenceWarning)
                chi_y = chi_y[:i]
                chi_z = chi_z[:i]
                eps_a = eps_a[:i]
                my = my[:i]
                mz = mz[:i]
                break

        if self.integration_data is not None:
            # Rotate back also triangulated data!
            self._rotate_integration_data(theta)
        res.chi_y = chi_y
        res.chi_z = chi_z
        res.eps_a = eps_a
        res.m_y = my
        res.m_z = mz

        return res

    def _process_num_strain_profiles(
        self,
        num: int = 35,
        min_1: int = 1,
        min_2: int = 2,
        min_3: int = 15,
        min_4: int = 10,
        min_5: int = 3,
        min_6: int = 4,
    ):
        """Return number of strain profiles for each field given the total
        number of strain profiles.

        If the total number of strain profiles is given by user, divide this
        for every field according to a default pre-defined discretization
        for each field (1, 2, 15, 10, 3, 4 for fields 1 to 6). For each field
        if the user set a desired minimum number of strain profiles, guarantee
        to create a number of strain profiles greater or equal to the desired
        one. Therefore the function never return less strain profiles than
        desired.

        Arguments:
            num (int): Total number of strain profiles (Optional, default =
                35). If specified num and num_1, ..., num_6 the total number of
                num may be different.
            min_1 (int): Minimum number of strain profiles in field 1
                (Optional, default = 1).
            min_2 (int): Minimum number of strain profiles in field 2
                (Optional, default = 2).
            min_3 (int): Minimum number of strain profiles in field 3
                (Optional, default = 15).
            min_4 (int): Minimum number of strain profiles in field 4
                (Optional, default = 10).
            min_5 (int): Minimum number of strain profiles in field 5
                (Optional, default = 3).
            min_6 (int): Minimum number of strain profiles in field 6
                (Optional, default = 4).

        Return:
            (int, int, int, int, int, int): 6-tuple of int number representing
            number of strain profiles for each field.
        """
        n1_attempt = int(num / 35 * 1)
        n2_attempt = int(num / 35 * 2)
        n3_attempt = int(num / 35 * 15)
        n4_attempt = int(num / 35 * 10)
        n5_attempt = int(num / 35 * 3)
        n6_attempt = int(num / 35 * 4)
        num_1 = max(n1_attempt, min_1)
        num_2 = max(n2_attempt, min_2)
        num_3 = max(n3_attempt, min_3)
        num_4 = max(n4_attempt, min_4)
        num_5 = max(n5_attempt, min_5)
        num_6 = max(n6_attempt, min_6)
        return (num_1, num_2, num_3, num_4, num_5, num_6)

    def calculate_nm_interaction_domain(
        self,
        theta: float = 0,
        num_1: int = 1,
        num_2: int = 2,
        num_3: int = 15,
        num_4: int = 10,
        num_5: int = 3,
        num_6: int = 4,
        num: t.Optional[int] = None,
        type_1: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_2: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_3: t.Literal['linear', 'geometric', 'quadratic'] = 'geometric',
        type_4: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_5: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_6: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        complete_domain: bool = False,
    ) -> s_res.NMInteractionDomainResult:
        """Calculate the NM interaction domain.

        Arguments:
            theta (float): Inclination of n.a. respect to y axis in radians
                (Optional, default = 0).
            num_1 (int): Number of strain profiles in field 1
                (Optional, default = 1).
            num_2 (int): Number of strain profiles in field 2
                (Optional, default = 2).
            num_3 (int): Number of strain profiles in field 3
                (Optional, default = 15).
            num_4 (int): Number of strain profiles in field 4
                (Optional, default = 10).
            num_5 (int): Number of strain profiles in field 5
                (Optional, default = 3).
            num_6 (int): Number of strain profiles in field 6
                (Optional, default = 4).
            num (int): Total number of strain profiles (Optional, default =
                None). If specified num and num_1, ..., num_6 the total number
                of num may be different.
            type_1 (str): Type of spacing for field 1. 'linear' for a
                linear spacing, 'geometric' for a geometric spacing 'quadratic'
                for a quadratic spacing (default = 'linear').
            type_2 (str): Type of spacing for field 2 (default = 'linear'). See
                type_1 for options.
            type_3 (str): Type of spacing for field 3 (default = 'geometric').
                See type_1 for options.
            type_4 (str): Type of spacing for field 4 (default = 'linear'). See
                type_1 for options.
            type_5 (str): Type of spacing for field 5 (default = 'linear'). See
                type_1 for options.
            type_6 (str): Type of spacing for field 6 (default = 'linear'). See
                type_1 for options.
            complete_domain (bool): Flag to indicate if only the part of the
                domain related to the negative moment is returned (False), or
                if the positive part of the domain is also included (True).

        Returns:
            NMInteractionDomain: The calculation results.
        """
        # Prepare the results
        res = s_res.NMInteractionDomainResult()
        res.theta = theta

        # Process num if given.
        if num is not None:
            num_1, num_2, num_3, num_4, num_5, num_6 = (
                self._process_num_strain_profiles(
                    num, num_1, num_2, num_3, num_4, num_5, num_6
                )
            )

        # Get ultimate strain profiles for theta = theta
        strains, field_num = self._compute_ultimate_strain_profiles(
            theta=theta,
            num_1=num_1,
            num_2=num_2,
            num_3=num_3,
            num_4=num_4,
            num_5=num_5,
            num_6=num_6,
            type_1=type_1,
            type_2=type_2,
            type_3=type_3,
            type_4=type_4,
            type_5=type_5,
            type_6=type_6,
        )

        if complete_domain:
            # Add strain profiles for theta = (theta + pi)
            additional_strains, additional_field_num = (
                self._compute_ultimate_strain_profiles(
                    theta=theta + np.pi,
                    num_1=num_1,
                    num_2=num_2,
                    num_3=num_3,
                    num_4=num_4,
                    num_5=num_5,
                    num_6=num_6,
                    type_1=type_1,
                    type_2=type_2,
                    type_3=type_3,
                    type_4=type_4,
                    type_5=type_5,
                    type_6=type_6,
                )
            )
            strains = np.concatenate((strains, additional_strains[-2::-1]))
            field_num = np.concatenate(
                (field_num, additional_field_num[-2::-1])
            )

        # integrate all strain profiles
        forces = np.zeros_like(strains)
        for i, strain in enumerate(strains):
            N, My, Mz, integration_data = (
                self.integrator.integrate_strain_response_on_geometry(
                    geo=self.section.geometry,
                    strain=strain,
                    integration_data=self.integration_data,
                    mesh_size=self.mesh_size,
                )
            )
            if self.integration_data is None and integration_data is not None:
                self.integration_data = integration_data
            forces[i, 0] = N
            forces[i, 1] = My
            forces[i, 2] = Mz

        # Save to results
        res.num_points = len(strains)
        res.strains = strains
        res.forces = forces
        res.field_num = field_num

        return res

    def _compute_ultimate_strain_profiles(
        self,
        theta: float = 0,
        num_1: int = 1,
        num_2: int = 2,
        num_3: int = 15,
        num_4: int = 10,
        num_5: int = 3,
        num_6: int = 4,
        type_1: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_2: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_3: t.Literal['linear', 'geometric', 'quadratic'] = 'geometric',
        type_4: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_5: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_6: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
    ):
        """Return an array of ultimate strain profiles.

        Arguments:
            theta (float): The angle of neutral axis.
            num_1 (int): Number of strain profiles in field 1
                (Optional, default = 1).
            num_2 (int): Number of strain profiles in field 2
                (Optional, default = 2).
            num_3 (int): Number of strain profiles in field 3
                (Optional, default = 15).
            num_4 (int): Number of strain profiles in field 4
                (Optional, default = 10).
            num_5 (int): Number of strain profiles in field 5
                (Optional, default = 3).
            num_6 (int): Number of strain profiles in field 6
                (Optional, default = 4).
            type_1 (literal): Type of spacing for field 1. 'linear' for a
                linear spacing, 'geometric' for a geometric spacing 'quadratic'
                for a quadratic spacing (Optional default = 'linear').
            type_2 (literal): Type of spacing for field 2 (default = 'linear').
                See type_1 for options.
            type_3 (literal): Type of spacing for field 3 (default =
                'geometric'). See type_1 for options.
            type_4 (literal): Type of spacing for field 4 (default = 'linear').
                See type_1 for options.
            type_5 (literal): Type of spacing for field 5 (default = 'linear').
                See type_1 for options.
            type_6 (literal): Type of spacing for field 6 (default = 'linear').
                See type_1 for options.
        """
        rotated_geom = self.section.geometry.rotate(-theta)

        # Find yield failure
        y_n, y_p, strain = self.get_balanced_failure_strain(
            geom=rotated_geom, yielding=True
        )
        eps_p_y = strain[0] + strain[1] * y_p
        eps_n_y = strain[0] + strain[1] * y_n
        # Find balanced failure: this defines the transition
        # between fields 2 and 3
        y_n, y_p, strain = self.get_balanced_failure_strain(
            geom=rotated_geom, yielding=False
        )
        eps_p_b = strain[0] + strain[1] * y_p
        eps_n_b = strain[0] + strain[1] * y_n

        # get h of the rotated geometry
        _, _, min_y, _ = rotated_geom.calculate_extents()
        h = y_n - min_y

        def _np_space(a, b, n, type, endpoint):
            if n < 0:
                raise ValueError(
                    'Number of discretizations cannot be negative!'
                )
            if type.lower() == 'linear':
                return np.linspace(a, b, n, endpoint=endpoint)
            if type.lower() == 'geometric':
                if b != 0 and a != 0:
                    return np.geomspace(a, b, n, endpoint=endpoint)
                small_value = 1e-10
                if b == 0:
                    b = small_value * np.sign(a)
                    return np.append(
                        np.geomspace(a, b, n - 1, endpoint=endpoint), 0
                    )
                if a == 0:
                    a = small_value * np.sign(b)
                    return np.insert(
                        np.geomspace(a, b, n - 1, endpoint=endpoint), 0, 0
                    )
            if type.lower() == 'quadratic':
                quadratic_spaced = (np.linspace(0, 1, n) ** 2) * (a - b) + b
                return quadratic_spaced[::-1]
            raise ValueError(f'Type of spacing not known: {type}')

        # For generation of fields 1 and 2 pivot on positive strain
        field_num = np.repeat(
            [1, 2, 3, 4, 5, 6], [num_1, num_2, num_3, num_4, num_5, num_6]
        )
        # Field 1: pivot on positive strain
        eps_n = _np_space(eps_p_b, 0, num_1, type_1, endpoint=False)
        eps_p = np.zeros_like(eps_n) + eps_p_b
        # Field 2: pivot on positive strain
        eps_n = np.append(
            eps_n, _np_space(0, eps_n_b, num_2, type_2, endpoint=False)
        )
        eps_p = np.append(eps_p, np.zeros(num_2) + eps_p_b)
        # For fields 3-4-5 pivot on negative strain
        # Field 3: pivot on negative strain
        eps_n = np.append(eps_n, np.zeros(num_3) + eps_n_b)
        eps_p = np.append(
            eps_p, _np_space(eps_p_b, eps_p_y, num_3, type_3, endpoint=False)
        )
        # Field 4: pivot on negative strain
        eps_n = np.append(eps_n, np.zeros(num_4) + eps_n_b)
        eps_p = np.append(
            eps_p, _np_space(eps_p_y, 0, num_4, type_4, endpoint=False)
        )
        # Field 5: pivot on negative strain
        eps_p_lim = eps_n_b * (h - (y_n - y_p)) / h
        eps_n = np.append(eps_n, np.zeros(num_5) + eps_n_b)
        eps_p = np.append(
            eps_p, _np_space(0, eps_p_lim, num_5, type_5, endpoint=False)
        )
        # Field 6: pivot on eps_n_y point or eps_n_b
        # If reinforced concrete section pivot on eps_n_y (default -0.002)
        # otherwise pivot on eps_n_b (in top chord)
        if self.section.geometry.reinforced_concrete:
            z_pivot = y_n - (1 - eps_n_y / eps_n_b) * h
            eps_p_6 = np.append(
                _np_space(
                    eps_p_lim, eps_n_y, num_6 - 1, type_6, endpoint=False
                ),
                eps_n_y,
            )
            eps_n_6 = (
                -(eps_n_y - eps_p_6) * (z_pivot - y_n) / (z_pivot - y_p)
                + eps_n_y
            )
        else:
            eps_n_6 = np.zeros(num_6) + eps_n_b
            eps_p_6 = np.append(
                _np_space(
                    eps_p_lim, eps_n_b, num_6 - 1, type_6, endpoint=False
                ),
                eps_n_b,
            )
        eps_n = np.append(eps_n, eps_n_6)
        eps_p = np.append(eps_p, eps_p_6)

        # compute strain components
        kappa_y = (eps_n - eps_p) / (y_n - y_p)
        eps_a = eps_n - kappa_y * y_n

        # rotate back components to work in section CRS
        T = np.array(
            [[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]]
        )
        components = np.vstack((kappa_y, np.zeros_like(kappa_y)))
        rotated_components = T @ components
        return np.column_stack((eps_a, rotated_components.T)), field_num

    def calculate_nmm_interaction_domain(
        self,
        num_theta: int = 33,
        num_1: int = 1,
        num_2: int = 2,
        num_3: int = 15,
        num_4: int = 10,
        num_5: int = 3,
        num_6: int = 4,
        num: t.Optional[int] = None,
        type_1: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_2: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_3: t.Literal['linear', 'geometric', 'quadratic'] = 'geometric',
        type_4: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_5: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
        type_6: t.Literal['linear', 'geometric', 'quadratic'] = 'linear',
    ) -> s_res.NMMInteractionDomainResult:
        """Calculates the NMM interaction domain.

        Arguments:
            num_theta (int): Number of discretization of angle of neutral axis
                (Optional, Default = 33).
            num_1 (int): Number of strain profiles in field 1
                (Optional, default = 1).
            num_2 (int): Number of strain profiles in field 2
                (Optional, default = 2).
            num_3 (int): Number of strain profiles in field 3
                (Optional, default = 15).
            num_4 (int): Number of strain profiles in field 4
                (Optional, default = 10).
            num_5 (int): Number of strain profiles in field 5
                (Optional, default = 3).
            num_6 (int): Number of strain profiles in field 6
                (Optional, default = 4).
            num (int): Total number of strain profiles (Optional, default =
                None). If specified num and num_1, ..., num_6 the total number
                of num may be different.
            type_1 (literal): Type of spacing for field 1. 'linear' for a
                linear spacing, 'geometric' for a geometric spacing 'quadratic'
                for a quadratic spacing (Optional default = 'linear').
            type_2 (literal): Type of spacing for field 2 (default = 'linear').
                See type_1 for options.
            type_3 (literal): Type of spacing for field 3 (default =
                'geometric'). See type_1 for options.
            type_4 (literal): Type of spacing for field 4 (default = 'linear').
                See type_1 for options.
            type_5 (literal): Type of spacing for field 5 (default = 'linear').
                See type_1 for options.
            type_6 (literal): Type of spacing for field 6 (default = 'linear').
                See type_1 for options.

        Returns:
            NMInteractionDomain: The calculation results.
        """
        res = s_res.NMMInteractionDomainResult()
        res.num_theta = num_theta

        # Process num if given.
        if num is not None:
            num_1, num_2, num_3, num_4, num_5, num_6 = (
                self._process_num_strain_profiles(
                    num, num_1, num_2, num_3, num_4, num_5, num_6
                )
            )

        # cycle for all n_thetas
        thetas = np.linspace(0, np.pi * 2, num_theta)
        # Initialize an empty array with the correct shape
        strains = np.empty((0, 3))
        num_points = 0
        for theta in thetas:
            # Get ultimate strain profiles for theta angle
            strain, field_num = self._compute_ultimate_strain_profiles(
                theta=theta,
                num_1=num_1,
                num_2=num_2,
                num_3=num_3,
                num_4=num_4,
                num_5=num_5,
                num_6=num_6,
                type_1=type_1,
                type_2=type_2,
                type_3=type_3,
                type_4=type_4,
                type_5=type_5,
                type_6=type_6,
            )
            if num_points == 0:
                num_points = len(strain)
            if num_points != len(strain):
                raise AssertionError(
                    'All strain arrays should have the same number of points!'
                )
            strains = np.vstack((strains, strain))

        # integrate all strain profiles
        forces = np.zeros_like(strains)
        for i, strain in enumerate(strains):
            N, My, Mz, integration_data = (
                self.integrator.integrate_strain_response_on_geometry(
                    geo=self.section.geometry,
                    strain=strain,
                    integration_data=self.integration_data,
                )
            )
            if self.integration_data is None and integration_data is not None:
                self.integration_data = integration_data
            forces[i, 0] = N
            forces[i, 1] = My
            forces[i, 2] = Mz

        # Save to results
        res.num_points = num_points
        res.strains = strains
        res.forces = forces
        res.field_num = field_num

        return res

    def calculate_mm_interaction_domain(
        self,
        n: float = 0,
        num_theta: int = 33,
        max_iter: int = 100,
        tol: float = 1e-2,
    ) -> s_res.MMInteractionDomainResult:
        r"""Calculate the My-Mz interaction domain.

        Arguments:
            n (float): Axial force, default = 0.
            n_theta (int): Number of discretization for theta, default = 33.
            max_iter (int): the maximum number of iterations in the iterative
                process (default = 100).
            tol (float): the tolerance for convergence test in terms of
                $\deltaN_a - \deltaN_b$ (default = 1e-2).

        Return:
            MMInteractionDomain: The calculation results.

        Note:
            If the bending strength cannot be found for an angle, a
            NoConvergenceWarning is raised (by default an error). If it is
            not an error for the warnings filters of the user (e.g. it is
            ignored), the computation continues with the other angles, and
            the point of that angle may not be in equilibrium (see
            calculate_bending_strength). The warnings of other categories
            raised during the computation are not shown.
        """
        # Prepare the results
        res = s_res.MMInteractionDomainResult()
        res.num_theta = num_theta
        # Create array of thetas
        res.theta = np.linspace(0, np.pi * 2, num_theta)
        # Initialize the result's arrays
        res.forces = np.zeros((num_theta, 3))
        res.strains = np.zeros((num_theta, 3))
        # Compute strength for given angle of NA
        for i, th in enumerate(res.theta):
            # If for some reason there is the warning of non convergence,
            # catch it and raise it with a custom message
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter('always', NoConvergenceWarning)
                res_bend_strength = self.calculate_bending_strength(
                    theta=th, n=n, max_iter=max_iter, tol=tol
                )
            # Other warnings (e.g. a RuntimeWarning raised by a constitutive
            # law) may be recorded before the NoConvergenceWarning: look for
            # it among all the recorded warnings. The other recorded warnings
            # are discarded.
            warn = next(
                (x for x in w if issubclass(x.category, NoConvergenceWarning)),
                None,
            )
            if warn is not None:
                new_msg = (
                    '\nBeamSectionCalculator::'
                    'calculate_mm_interaction_domain\n'
                    f'\tNo convergence during computation with theta {th}.'
                    f'\n{warn.message}'
                )
                warnings.warn(new_msg, NoConvergenceWarning)
            # Save forces
            res.forces[i, 0] = n
            res.forces[i, 1] = res_bend_strength.m_y
            res.forces[i, 2] = res_bend_strength.m_z
            # Save strains
            res.strains[i, 0] = res_bend_strength.eps_a
            res.strains[i, 1] = res_bend_strength.chi_y
            res.strains[i, 2] = res_bend_strength.chi_z

        return res

    def calculate_strain_profile(
        self,
        n,
        my,
        mz,
        initial: bool = False,
        max_iter: int = 15,
        tol: float = 1e-7,
    ) -> s_res.StrainProfileResult:
        """Get the strain plane for a given axial force and biaxial bending.

        Args:
            n (float): Axial load.
            my (float): Bending moment around y-axis.
            mz (float): Bending moment around z-axis.
            initial (bool): If True the modified newton with initial tangent is
                used (default = False).
            max_iter (int): the maximum number of iterations in the iterative
                process (default = 15).
            tol (float): the tolerance for convergence test in terms of strain
                increment (default = 1e-7).

        Returns:
            StrainProfileResult: A custom object of class StrainProfileResult
                that contains the results. Note that the to_list() method
                returns as a list only the strain profile coefficients. These
                can be for instanced passed to `integrate_strain_profile`.
        """
        # Get the gometry
        geom = self.section.geometry

        # Collect loads in a numpy array
        loads = np.array([n, my, mz], dtype=float)

        # Compute initial tangent stiffness matrix
        stiffness_tangent, integration_data = (
            self.integrator.integrate_strain_response_on_geometry(
                geom,
                [0, 0, 0],
                integrate='modulus',
                integration_data=self.integration_data,
            )
        )
        # eventually save the triangulation data
        if self.integration_data is None and integration_data is not None:
            self.integration_data = integration_data

        # Calculate strain plane with Newton Rhapson Iterative method
        num_iter = 0
        converged = False
        strain = np.zeros(3, dtype=float)

        # Calculate the initial response and residuals. Note that the initial
        # residual might be different from the applied loads if any initial
        # strain is present
        response = self.integrate_strain_profile(strain=strain).asarray()
        residual = loads - response

        residual_history = []
        strain_history = []

        # Factorize once the stiffness matrix if using initial
        if initial:
            # LU factorization
            # (maybe also Choelesky could work if matrix always SPD?)
            lu, piv = lu_factor(stiffness_tangent)

        # Do Newton loops
        while True:
            # Check if number of iterations exceeds the maximum
            if num_iter > max_iter:
                break

            if initial:
                # Solve using the decomposed matrix
                delta_strain = lu_solve((lu, piv), residual)
            else:
                # Calculate the current tangent stiffness
                stiffness_tangent = self.integrate_strain_profile(
                    strain=strain, integrate='modulus'
                ).asarray()

                # Solve using the current tangent stiffness
                delta_strain = np.linalg.solve(stiffness_tangent, residual)

            # Update the strain
            strain += delta_strain

            # Calculate response and residuals
            response = self.integrate_strain_profile(strain=strain).asarray()
            residual = loads - response

            # Append to history variables
            residual_history.append(residual.copy())
            strain_history.append(strain.copy())

            # Check for convergence:
            if np.linalg.norm(delta_strain) < tol:
                converged = True
                break

            num_iter += 1

        # Create the results object
        res = s_res.StrainProfileResult(
            eps_a=float(strain[0]),
            chi_y=float(strain[1]),
            chi_z=float(strain[2]),
            n_ext=float(n),
            m_y_ext=float(my),
            m_z_ext=float(mz),
            n=float(response[0]),
            m_y=float(response[1]),
            m_z=float(response[2]),
            max_iter=max_iter,
            tolerance=tol,
            used_initial_tangent=initial,
            iterations=num_iter + 1,
            converged=converged,
            residual=residual.copy(),
            residual_history=residual_history.copy(),
            strain_history=strain_history.copy(),
            section=self.section,
        )

        if num_iter >= max_iter:
            warnings.warn(
                message=(
                    'Maximum number of iterations reached. '
                    'Please review the strain profile carefully.'
                ),
                category=NoConvergenceWarning,
            )

        return res
