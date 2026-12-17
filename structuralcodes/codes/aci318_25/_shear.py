"""One-way shear strength functions according to ACI 318-25, Ch. 22.5.

Units: every function takes and returns SI units (MPa, mm, mm2, N), as the
rest of the library does. The expressions of ACI 318-25 are written in
inch-pound units, with empirical coefficients on sqrt(f'c) in psi. Each
function applies the Code expression in that form and converts with exact
factors, so that every coefficient below is the one printed in the Code.

Edition: the expressions were read in ACI 318-25 and compared with
ACI 318-19. Differences are recorded in the docstring of the function they
affect. The size effect factor lambda_s departs from ACI 318-25 as printed,
see :func:`lambda_s`.
"""

import math
import typing as t

from ..aci318_19._shear import (
    _MM_PER_IN,
    _SQRT_FC_LIMIT_PSI,
    Av_min_per_s,
    Vc_simplified,
    Vn,
    Vs,
    _sqrt_fc,
    _vc,
    beam_min_shear_required,
    check_cross_section,
    exceeds_concrete_shear_strength,
    max_stirrup_spacing,
)

__all__ = [
    'Av_min_per_s',
    'Vc_detailed',
    'Vc_simplified',
    'Vn',
    'Vs',
    'beam_min_shear_required',
    'check_cross_section',
    'exceeds_concrete_shear_strength',
    'lambda_s',
    'max_stirrup_spacing',
]


SizeEffect = t.Literal['318-19', '318-25-printed']


def lambda_s(d: float, *, size_effect: SizeEffect = '318-19') -> float:
    """Size effect factor for effective depth d in mm, Eq. 22.5.5.1.3.

    The default uses the ACI 318-19 square root pending clarification.
    The supplied 318-25 printing omits it. Select '318-25-printed' to
    reproduce that equation. The default gives higher resistance above
    254 mm where the size term governs.
    """
    if not math.isfinite(d) or d <= 0:
        raise ValueError('d must be finite and positive')
    ratio = min(1.0, 2.0 / (1 + d / (10 * _MM_PER_IN)))
    if size_effect == '318-19':
        return math.sqrt(ratio)
    if size_effect == '318-25-printed':
        return ratio
    raise ValueError('Unknown size effect equation')


def Vc_detailed(
    fc: float,
    bw: float,
    d: float,
    rho_w: float,
    Nu: float = 0.0,
    Ag: float = 0.0,
    lambda_concrete: float = 1.0,
    has_min_shear_reinforcement: bool = False,
    apply_lower_bound: bool = True,
    *,
    size_effect: SizeEffect = '318-19',
) -> float:
    """Nominal one-way shear strength provided by concrete.

    ACI 318-25, Table 22.5.5.1, with f'c in psi and lengths in inches:

    - Eq. (b), for Av >= Av,min:
      ``Vc = [8 lambda rho_w^(1/3) sqrt(f'c) + Nu / (6 Ag)] bw d``
    - Eq. (c), for Av < Av,min:
      ``Vc = [8 lambda_s lambda rho_w^(1/3) sqrt(f'c) + Nu / (6 Ag)] bw d``

    Limits applied:

    - Sec. 22.5.3.1: sqrt(f'c) is not taken greater than 100 psi. The
      relaxation of Sec. 22.5.3.2 is not implemented.
    - Sec. 22.5.5.1.2: Nu / (6 Ag) is not taken greater than 0.05 f'c.
    - Sec. 22.5.5.1.1: Vc is not taken greater than
      ``5 lambda sqrt(f'c) bw d``, and need not be taken less than
      ``lambda sqrt(f'c) bw d`` unless the element is in net axial tension
      or Sec. 18.6.5.2 or 18.7.6.2.1 applies.
    - Table 22.5.5.1, Note 2: Vc is not taken less than zero.

    Note:
        The lower bound of Sec. 22.5.5.1.1 is not in ACI 318-19. Set
        ``apply_lower_bound=False`` with the default size effect for 318-19, or
        where Sec. 18.6.5.2 or 18.7.6.2.1 applies.

    Args:
        fc (float): Specified compressive strength of concrete in MPa.
        bw (float): Web width in mm.
        d (float): Effective depth in mm.
        rho_w (float): Longitudinal reinforcement ratio As / (bw d).
        Nu (float): Factored axial force in N, positive in compression and
            negative in tension. Defaults to 0.
        Ag (float): Gross area of the section in mm2. Required if Nu is not
            zero.
        lambda_concrete (float): Lightweight concrete factor lambda.
            Defaults to 1.0.
        has_min_shear_reinforcement (bool): True if Av >= Av,min, which
            selects Eq. (b). Defaults to False, which selects Eq. (c).
        size_effect: '318-19' (default) or '318-25-printed' for Eq. (c).
        apply_lower_bound (bool): Apply the lower bound of Sec. 22.5.5.1.1.
            The bound is never applied when Nu is negative.

    Returns:
        float: Nominal concrete shear strength Vc in N.

    Raises:
        ValueError: If fc, bw, d or rho_w is not positive, or if Nu is not
            zero and Ag is not positive.
    """
    size = lambda_s(d, size_effect=size_effect)
    Vc = _vc(
        fc,
        bw,
        d,
        rho_w,
        Nu,
        Ag,
        lambda_concrete,
        1.0 if has_min_shear_reinforcement else size,
    )
    if apply_lower_bound and Nu >= 0:
        root = _sqrt_fc(fc, _SQRT_FC_LIMIT_PSI)
        Vc = max(Vc, lambda_concrete * root * bw * d)
    return Vc
