"""Strength reduction factors according to ACI 318-25, Chapter 21."""

import math
import typing as t

from ..aci318_19._strength_reduction import (
    phi_bearing,
    phi_shear,
    phi_torsion,
    section_classification,
)
from ..aci318_19._strength_reduction import phi_flexure as _table_phi

__all__ = [
    'phi_flexure',
    'phi_shear',
    'phi_bearing',
    'phi_torsion',
    'section_classification',
]


def phi_flexure(
    eps_t: float,
    fy: float,
    Es: float = 200000.0,
    transverse: t.Literal['spiral', 'other'] = 'other',
    *,
    Pn: float = 0.0,
    Pn_bal: t.Optional[float] = None,
    fcAg: t.Optional[float] = None,
) -> float:
    """Strength reduction factor for flexure and combined compression.

    Supply all three force inputs in N for ACI 318-25 Sec. 21.2.2.3.
    Pn is nominal compression, Pn_bal is balanced nominal compression and
    fcAg is specified concrete strength times gross area. Omitting them
    gives the strain table only, suitable for pure flexure.

    ACI 318-25, Table 21.2.2. The factor depends on the net tensile strain
    eps_t at the extreme tension steel layer, the yield strain eps_ty = fy/Es,
    and the type of transverse reinforcement.

    The transition from 0.65 (other) or 0.75 (spiral) to 0.90 is
    linear from eps_ty through eps_ty + 0.003 before the axial cap.

    Args:
        eps_t (float): Net tensile strain at extreme tension steel layer
            (dimensionless). Positive in tension.
        fy (float): Specified yield strength of reinforcement in MPa.
            Must be > 0.
        Es (float): Modulus of elasticity of reinforcement in MPa.
            Defaults to 200000.0 per Section 20.2.2.2.
        transverse (Literal['spiral', 'other']): Type of transverse
            reinforcement. 'spiral' gives a higher phi in the
            compression-controlled and transition zones.

    Returns:
        float: Strength reduction factor phi.

    Raises:
        ValueError: If fy <= 0 or Es <= 0 or transverse is not valid.
    """
    phi = _table_phi(eps_t, fy, Es, transverse)
    phi_cc = 0.75 if transverse == 'spiral' else 0.65
    if not math.isfinite(Pn):
        raise ValueError('Pn must be finite')
    if Pn > 0:
        if (
            Pn_bal is None
            or fcAg is None
            or fcAg <= 0
            or not math.isfinite(Pn_bal)
            or not math.isfinite(fcAg)
        ):
            raise ValueError('Compression requires Pn_bal and positive fcAg')
        lower = 0.1 * fcAg
        if lower <= Pn <= Pn_bal and Pn_bal > lower:
            fraction = (Pn - lower) / (Pn_bal - lower)
            phi = min(phi, 0.9 - (0.9 - phi_cc) * fraction)
    return phi
