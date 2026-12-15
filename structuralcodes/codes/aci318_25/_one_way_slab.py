"""ACI 318-25 provisions unchanged from ACI 318-19."""

from ..aci318_19._one_way_slab import (
    THICKNESS_RATIOS,
    As_shrinkage_temperature,
    max_bar_spacing_flexure,
    max_bar_spacing_shrinkage,
    min_thickness,
    shear_critical_section_offset,
)

__all__ = [
    'THICKNESS_RATIOS',
    'min_thickness',
    'As_shrinkage_temperature',
    'max_bar_spacing_flexure',
    'max_bar_spacing_shrinkage',
    'shear_critical_section_offset',
]
