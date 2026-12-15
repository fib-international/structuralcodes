"""Flexural strength functions according to ACI 318-19, Ch. 22.2-22.3."""

import math

from scipy.optimize import brentq

from ._concrete_material_properties import beta1
from ._units import PSI_TO_MPA

# ---------------------------------------------------------------------------
# Equilibrium helpers
# ---------------------------------------------------------------------------


def stress_block_depth_sr(
    As: float,
    fy: float,
    fc: float,
    b: float,
) -> float:
    """Depth of equivalent rectangular stress block for a singly-reinforced
    section.

    ACI 318-19, Sec. 22.2.2.4.1.  Derived from horizontal force equilibrium:
    ``a = As * fy / (0.85 * fc * b)``.

    Args:
        As (float): Area of tension reinforcement in mm².
        fy (float): Specified yield strength of reinforcement in MPa.
        fc (float): Specified compressive strength of concrete in MPa.
        b (float): Width of compression face in mm.

    Returns:
        float: Stress-block depth *a* in mm.
    """
    if As < 0 or min(fy, fc, b) <= 0:
        raise ValueError('Invalid steel area, material strengths or width')
    return As * fy / (0.85 * fc * b)


def stress_block_depth_dr(
    As: float,
    As_prime: float,
    fy: float,
    fy_prime: float,
    fc: float,
    b: float,
) -> float:
    """Block depth in mm assuming both layers yield inside their zones.

    The compression layer must lie entirely in the block. Use
    Mn_doubly_reinforced to check compatibility at a specified depth.
    """
    net = As * fy - As_prime * (fy_prime - 0.85 * fc)
    if net <= 0:
        raise ValueError('No positive block depth under assumed yielding')
    return net / (0.85 * fc * b)


def neutral_axis_depth(a: float, beta1: float) -> float:
    """Depth to neutral axis from the compression face.

    ACI 318-19, Sec. 22.2.2.4.1:  ``c = a / beta1``.

    Args:
        a (float): Depth of equivalent rectangular stress block in mm.
        beta1 (float): Stress-block factor (dimensionless).

    Returns:
        float: Neutral-axis depth *c* in mm.
    """
    return a / beta1


def eps_t_from_c(
    c: float,
    dt: float,
    eps_cu: float = 0.003,
) -> float:
    """Net tensile strain in the extreme tension reinforcement.

    ACI 318-19, Sec. 22.2.2.1.  Linear strain compatibility:
    ``eps_t = eps_cu * (dt - c) / c``.

    Args:
        c (float): Neutral-axis depth in mm.
        dt (float): Distance from extreme compression fibre to extreme tension
            reinforcement in mm.
        eps_cu (float): Maximum usable concrete compressive strain. Defaults to
            0.003 per Sec. 22.2.2.1.

    Returns:
        float: Net tensile strain eps_t (dimensionless, positive in tension).
    """
    return eps_cu * (dt - c) / c


def eps_s_prime(
    c: float,
    d_prime: float,
    eps_cu: float = 0.003,
) -> float:
    """Strain in compression reinforcement.

    ACI 318-19, Sec. 22.2.2.1.  Linear strain compatibility:
    ``eps_s' = eps_cu * (c - d') / c``.

    Args:
        c (float): Neutral-axis depth in mm.
        d_prime (float): Distance from extreme compression fibre to centroid of
            compression reinforcement in mm.
        eps_cu (float): Maximum usable concrete compressive strain. Defaults to
            0.003 per Sec. 22.2.2.1.

    Returns:
        float: Compression steel strain (dimensionless, positive in
            compression).
    """
    return eps_cu * (c - d_prime) / c


# ---------------------------------------------------------------------------
# Nominal moment strength
# ---------------------------------------------------------------------------


def Mn_singly_reinforced(
    As: float,
    fy: float,
    fc: float,
    b: float,
    d: float,
) -> float:
    """Nominal flexural strength of a singly-reinforced rectangular section.

    ACI 318-19, Sec. 22.2 and 22.3.1.1, assuming tension steel yields
    at Es = 200 GPa. For nonyielding steel use ACISection.
    ``Mn = As * fy * (d - a/2)``
    where *a* is obtained from :func:`stress_block_depth_sr`.

    Args:
        As (float): Area of tension reinforcement in mm².
        fy (float): Specified yield strength of reinforcement in MPa.
        fc (float): Specified compressive strength of concrete in MPa.
        b (float): Width of compression face in mm.
        d (float): Distance from extreme compression fibre to centroid of
            tension reinforcement in mm.

    Returns:
        float: Nominal moment strength *Mn* in N·mm.
    """
    if As <= 0 or d <= 0:
        raise ValueError('Positive steel area and depth required')
    a = stress_block_depth_sr(As, fy, fc, b)
    if eps_t_from_c(a / beta1(fc), d) < fy / 200000:
        raise ValueError('Tension steel does not yield. Use ACISection.')
    return As * fy * (d - a / 2.0)


def Mn_doubly_reinforced(
    As: float,
    As_prime: float,
    fy: float,
    fy_prime: float,
    fc: float,
    b: float,
    d: float,
    d_prime: float,
) -> float:
    """Nominal flexural strength of a doubly-reinforced rectangular section.

    Sections 22.2 and 22.3.1.1. Both layers use a 200 GPa elastic
    modulus and a yield plateau. The compression layer displaces
    concrete when inside the block. Layers are idealized at their
    centroids. Use ACISection for individual bar geometry.

    Args:
        As: Tension layer area in mm2.
        As_prime: Compression layer area in mm2.
        fy: Tension steel yield strength in MPa.
        fy_prime: Compression steel yield strength in MPa.
        fc: Concrete strength in MPa.
        b: Rectangular width in mm.
        d: Tension layer depth in mm.
        d_prime: Compression layer depth in mm.
    """
    if (
        not 0 < d_prime < d
        or min(As, fy, fy_prime, fc, b) <= 0
        or As_prime < 0
    ):
        raise ValueError('Invalid layer depths, areas, strengths or width')
    if As_prime == 0:
        return Mn_singly_reinforced(As, fy, fc, b, d)
    beta = beta1(fc)

    def forces(c, inside):
        tension = As * min(fy, 200000 * eps_t_from_c(c, d))
        compression = As_prime * (
            min(fy_prime, 200000 * eps_s_prime(c, d_prime))
            - (0.85 * fc if inside else 0)
        )
        return 0.85 * fc * b * beta * c + compression - tension, compression

    # A discrete layer changes net stress at the block boundary.
    # Never bracket across that jump or accept an ambiguous root.
    moments = []
    split = d_prime / beta
    for lo, hi, inside in ((d_prime, min(split, d), False), (split, d, True)):

        def residual(c, inside=inside):
            return forces(c, inside)[0]

        if lo < hi and residual(lo) <= 0 <= residual(hi):
            c = brentq(residual, lo, hi)
            a = beta * c
            moments.append(
                0.85 * fc * b * a * (d - a / 2)
                + forces(c, inside)[1] * (d - d_prime)
            )
    if len(moments) != 1:
        raise ValueError(
            'No unique compression-layer solution. Use ACISection.'
        )
    return moments[0]


def As_min_slab(b: float, h: float) -> float:
    """Minimum flexural reinforcement area for a nonprestressed one-way slab.

    ACI 318-19, Sec. 7.6.1.1: ``As,min = 0.0018 Ag``. The ratio does not
    depend on the grade of reinforcement. ACI 318-19 gives the same ratio in
    Sec. 24.4.3.2. The reduced ratios for yield strengths above 60,000 psi
    belong to editions before 2019.

    Args:
        b (float): Width of slab strip in mm.
        h (float): Overall slab thickness in mm.

    Returns:
        float: Minimum reinforcement area As,min in mm2.
    """
    return 0.0018 * b * h


def As_min_beam(
    fc: float,
    fy: float,
    bw: float,
    d: float,
) -> float:
    """Minimum flexural reinforcement area for a rectangular beam.

    ACI 318-19, Sec. 9.6.1.2:
    Use the larger of 3 sqrt(fc) and 200 psi, limiting fy to 80 ksi.

    Args:
        fc (float): Specified compressive strength of concrete in MPa.
        fy (float): Specified yield strength of reinforcement in MPa.
        bw (float): Web width of beam in mm.
        d (float): Distance from extreme compression fibre to centroid of
            tension reinforcement in mm.

    Returns:
        float: Minimum steel area *As_min* in mm².
    """
    if min(fc, fy, bw, d) <= 0:
        raise ValueError('Positive material strengths and dimensions required')
    ratio = max(3 * math.sqrt(fc / PSI_TO_MPA), 200) / min(
        fy / PSI_TO_MPA, 80000
    )
    return ratio * bw * d


def As_max_check(
    eps_t: float,
    fy: float,
    Es: float = 200000.0,
) -> bool:
    """Check whether the section is tension-controlled (maximum steel check).

    ACI 318-19, Sec. 21.2.2.  Returns ``True`` when the net tensile strain
    satisfies the tension-controlled limit:
    ``eps_t >= fy/Es + 0.003``.

    Args:
        eps_t (float): Net tensile strain at extreme tension steel
            (dimensionless).
        fy (float): Specified yield strength of reinforcement in MPa.
        Es (float): Modulus of elasticity of reinforcement in MPa. Defaults to
            200 000 MPa per Sec. 20.2.2.2.

    Returns:
        bool: ``True`` if tension-controlled; ``False`` otherwise.
    """
    return eps_t >= fy / Es + 0.003


# ---------------------------------------------------------------------------
# Design helper
# ---------------------------------------------------------------------------


def As_required(
    Mu: float,
    phi: float,
    fy: float,
    fc: float,
    b: float,
    d: float,
) -> float:
    """Required tension reinforcement area for a given factored moment.

    Solves the quadratic that results from setting
    ``Mu = phi * As * fy * (d - As*fy / (1.7*fc*b))``.

    Expanding and rearranging:
    ``(fy²/(1.7*fc*b)) * As² - fy*d * As + Mu/phi = 0``

    Returns the smaller root only for a tension-controlled section.
    Use phi = 1 only to invert a nominal moment. Apply member limits
    and minimum reinforcement separately.

    Args:
        Mu (float): Factored design moment in N·mm.
        phi (float): Strength reduction factor (dimensionless).
        fy (float): Specified yield strength of reinforcement in MPa.
        fc (float): Specified compressive strength of concrete in MPa.
        b (float): Width of compression face in mm.
        d (float): Effective depth in mm.

    Returns:
        float: Required steel area *As* in mm².

    Raises:
        ValueError: If the discriminant is negative (section is undersized for
            the given moment).
    """
    if Mu < 0 or not 0 < phi <= 1 or min(fy, fc, b, d) <= 0:
        raise ValueError('Invalid moment, reduction factor or section inputs')
    a_coeff = fy**2 / (1.7 * fc * b)
    b_coeff = -fy * d
    c_coeff = Mu / phi
    discriminant = b_coeff**2 - 4.0 * a_coeff * c_coeff
    if discriminant < 0.0:
        raise ValueError(
            f'Discriminant is negative ({discriminant:.6g}): '
            'section is undersized for the given factored moment.'
        )
    area = 2 * c_coeff / (-b_coeff + math.sqrt(discriminant))
    c = stress_block_depth_sr(area, fy, fc, b) / beta1(fc)
    if c and not As_max_check(eps_t_from_c(c, d), fy):
        raise ValueError('Section is not tension-controlled')
    return area
