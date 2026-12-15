"""Concrete material properties according to ACI 318-19, Chapter 19."""

import math

from ._units import PCF_TO_KGM3, PSI_TO_MPA

LAMBDA_FACTORS = {
    'normalweight': 1.0,
    'sand-lightweight': 0.85,
    'all-lightweight': 0.75,
}


def Ec(fc: float, wc: float = 2320.0) -> float:
    """Modulus of elasticity of concrete.

    ACI 318-19, Eq. (19.2.2.1a).

    Args:
        fc (float): Specified compressive strength of concrete in MPa.
            Must be > 0.
        wc (float): Unit weight of concrete in kg/m3. Must be in the
            range 90 to 160 pcf. Defaults to 2320.0 (normalweight).

    Returns:
        float: Modulus of elasticity Ec in MPa.

    Raises:
        ValueError: If fc <= 0 or wc is outside 90 to 160 pcf.
    """
    if fc <= 0:
        raise ValueError(f'fc must be positive, got {fc}')
    if not (90 - 1e-10 <= wc / PCF_TO_KGM3 <= 160 + 1e-10):
        raise ValueError(f'wc must be in the range 90 to 160 pcf, got {wc}')
    return 33 * (wc / PCF_TO_KGM3) ** 1.5 * math.sqrt(fc * PSI_TO_MPA)


def fr(fc: float, lambda_: float = 1.0) -> float:
    """Modulus of rupture of concrete.

    ACI 318-19, Eq. 19.2.3.1.

    Args:
        fc (float): Specified compressive strength of concrete in MPa.
            Must be > 0.
        lambda_ (float): Lightweight modification factor. Must be in
            (0, 1]. Defaults to 1.0 (normalweight).

    Returns:
        float: Modulus of rupture fr in MPa.

    Raises:
        ValueError: If fc <= 0 or the lightweight factor is not in (0, 1].
    """
    if fc <= 0:
        raise ValueError(f'fc must be positive, got {fc}')
    if not (0 < lambda_ <= 1.0):
        raise ValueError(f'lambda_ must be in (0, 1], got {lambda_}')
    return 7.5 * lambda_ * math.sqrt(fc * PSI_TO_MPA)


def beta1(fc: float) -> float:
    """Whitney stress block depth factor.

    ACI 318-19, Table 22.2.2.4.3.

    Args:
        fc (float): Specified compressive strength of concrete in MPa.
            Must be > 0.

    Returns:
        float: Stress block depth factor beta1 (dimensionless).

    Raises:
        ValueError: If fc <= 0.
    """
    if fc <= 0:
        raise ValueError(f'fc must be positive, got {fc}')
    fc_ksi = fc / (1000 * PSI_TO_MPA)
    return min(0.85, max(0.65, 0.85 - 0.05 * (fc_ksi - 4)))


def eps_cu() -> float:
    """Maximum usable compressive strain in concrete.

    ACI 318-19, Section 22.2.2.1.

    Returns:
        float: Ultimate concrete strain (dimensionless), equal to 0.003.
    """
    return 0.003


def alpha1() -> float:
    """Stress block intensity factor.

    ACI 318-19, Section 22.2.2.4.1.

    Returns:
        float: Stress block intensity factor alpha1 (dimensionless),
        equal to 0.85.
    """
    return 0.85


def lambda_factor(concrete_type: str) -> float:
    """Lightweight modification factor lambda for concrete.

    ACI 318-19, Table 19.2.4.1(b).

    Args:
        concrete_type (str): Type of concrete. Must be one of
            'normalweight', 'sand-lightweight', or 'all-lightweight'.

    Returns:
        float: Lightweight modification factor lambda (dimensionless).

    Raises:
        ValueError: If concrete_type is not a recognised value.
    """
    value = LAMBDA_FACTORS.get(concrete_type)
    if value is None:
        valid = ', '.join(f"'{k}'" for k in LAMBDA_FACTORS)
        raise ValueError(
            f"Unknown concrete type '{concrete_type}'. "
            f'Valid types are: {valid}.'
        )
    return value
