"""One-way slab design rules according to ACI 318-19, Chapter 7."""

# ---------------------------------------------------------------------------
# Module-level constants
# ---------------------------------------------------------------------------

from ._units import IN_TO_MM, PCF_TO_KGM3, PSI_TO_MPA

THICKNESS_RATIOS = {
    'simply_supported': 20,
    'one_end_continuous': 24,
    'both_ends_continuous': 28,
    'cantilever': 10,
}


# ---------------------------------------------------------------------------
# Minimum thickness
# ---------------------------------------------------------------------------


def min_thickness(
    span: float,
    support_condition: str,
    fy: float = 420.0,
    lightweight: bool = False,
    wc: float = 2320.0,
) -> float:
    """Minimum slab thickness for one-way slabs not supporting partitions.

    ACI 318-19, Table 7.3.1.1.  Returns the minimum overall thickness *h*
    (in mm) for the given span and support condition.

    Modifications applied when applicable:

    - **Sec. 7.3.1.1.1**: For reinforcement with *fy* other than 60 ksi,
      multiply the table value by ``(0.4 + fy_psi / 100 000)``.
    - **Sec. 7.3.1.1.2**: For lightweight concrete, multiply the table value
      by ``max(1.65 - 0.005 * wc_pcf, 1.09)``.

    Both factors are applied cumulatively when both conditions are present.

    Args:
        span (float): Clear span length in mm.
        support_condition (str): One of ``'simply_supported'``,
            ``'one_end_continuous'``, ``'both_ends_continuous'``, or
            ``'cantilever'``.
        fy (float): Specified yield strength of reinforcement in MPa.
            The Grade 60 designation accepts 420 MPa or exactly 60 ksi.
        lightweight (bool): ``True`` if lightweight concrete is used.
            Defaults to ``False``.
        wc (float): Supply 90 to 115 pcf in kg/m³ for lightweight slabs.

    Returns:
        float: Minimum slab thickness *h* in mm.

    Raises:
        ValueError: If *support_condition* is not one of the recognised keys
            in :data:`THICKNESS_RATIOS`.
    """
    if span <= 0 or fy <= 0:
        raise ValueError('Positive span and yield strength required')
    if support_condition not in THICKNESS_RATIOS:
        raise ValueError(
            f"Unknown support condition '{support_condition}'. "
            f"Must be one of: {list(THICKNESS_RATIOS.keys())}."
        )

    ratio = THICKNESS_RATIOS[support_condition]
    h = span / ratio

    # Sec. 7.3.1.1.1, fy adjustment (applies when fy != 60 ksi)
    fy_psi = fy / PSI_TO_MPA
    if fy != 420.0 and abs(fy_psi - 60000) > 1e-6:
        h *= 0.4 + fy_psi / 100000.0

    # Sec. 7.3.1.1.2, lightweight concrete adjustment
    if lightweight:
        wc_pcf = round(wc / PCF_TO_KGM3, 10)
        if not 90 <= wc_pcf <= 115:
            raise ValueError('Lightweight modifier requires 90 to 115 pcf')
        h *= max(1.65 - 0.005 * wc_pcf, 1.09)

    return h


# ---------------------------------------------------------------------------
# Shrinkage and temperature reinforcement
# ---------------------------------------------------------------------------


def As_shrinkage_temperature(b: float, h: float) -> float:
    """Minimum shrinkage and temperature reinforcement area for a slab.

    ACI 318-19, Sec. 24.4.3.2: the ratio of deformed shrinkage and
    temperature reinforcement area to gross concrete area is at least
    0.0018. ACI 318-19, Sec. 24.4.3.2, is the same. The ratio does not
    depend on the grade of reinforcement.

    Args:
        b (float): Width of slab strip in mm.
        h (float): Overall slab thickness in mm.

    Returns:
        float: Minimum shrinkage and temperature reinforcement area in mm2.
    """
    return 0.0018 * b * h


# ---------------------------------------------------------------------------
# Bar spacing limits
# ---------------------------------------------------------------------------


def max_bar_spacing_flexure(h: float, *, fs: float, cover: float) -> float:
    """Maximum centre-to-centre spacing of flexural reinforcement in a slab.

    ACI 318-19, Sec. 7.7.2.2 and Table 24.3.2 use service steel stress
    fs (MPa) and clear cover (mm) for nonprestressed deformed bars.
    Also apply Sec. 7.7.2.3:  ``s_max = min(3h, 18 in.)``.

    Args:
        h (float): Overall slab thickness in mm.

    Returns:
        float: Maximum bar spacing in mm.
    """
    if fs <= 0 or cover < 0 or h <= 0:
        raise ValueError('Invalid service stress, cover or thickness')
    ratio = 40000 * PSI_TO_MPA / fs
    limit = min(
        3 * h,
        18 * IN_TO_MM,
        15 * IN_TO_MM * ratio - 2.5 * cover,
        12 * IN_TO_MM * ratio,
    )
    if limit <= 0:
        raise ValueError('No positive spacing satisfies Table 24.3.2')
    return limit


def max_bar_spacing_shrinkage(h: float) -> float:
    """Maximum centre-to-centre spacing of shrinkage and temperature
    reinforcement.

    ACI 318-19, Sec. 7.7.6.2.1:  ``s_max = min(5h, 18 in.)``.

    Args:
        h (float): Overall slab thickness in mm.

    Returns:
        float: Maximum bar spacing in mm.
    """
    return min(5.0 * h, 18 * IN_TO_MM)


# ---------------------------------------------------------------------------
# Shear critical section
# ---------------------------------------------------------------------------


def shear_critical_section_offset(
    d: float,
    *,
    reaction_compresses: bool,
    top_loading: bool,
    concentrated_load_between: bool,
) -> float:
    """Permitted offset in mm for a nonprestressed slab, Sec. 7.4.3.2.

    Return zero when the support region cannot use shear at d.
    """
    if d <= 0:
        raise ValueError('d must be positive')
    if reaction_compresses and top_loading and not concentrated_load_between:
        return d
    return 0.0
