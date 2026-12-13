"""PFC profiles."""

from shapely import (
    Polygon,
)

from ._base_profile import BaseProfile
from ._common_functions import _create_parallel_U_section


class PFC(BaseProfile):
    """Simple class for representing a PFC profile.

    British parallel flange channels PFC 100 - 430. The dimensions are taken
    from the ArcelorMittal Long Carbon Europe "Sales Programme", where they
    are given as "Dimensions: BS 4-1: 2005". The profiles are selected with
    names such as 'PFC100x50x10', made of the height h in mm, the width b in
    mm and the mass per metre in kg/m given in the designation.
    """

    parameters = {
        'PFC100x50x10': {
            'h': 100.0,
            'b': 50.0,
            'tw': 5.0,
            'tf': 8.5,
            'r': 9.0,
        },
        'PFC125x65x15': {
            'h': 125.0,
            'b': 65.0,
            'tw': 5.5,
            'tf': 9.5,
            'r': 12.0,
        },
        'PFC150x75x18': {
            'h': 150.0,
            'b': 75.0,
            'tw': 5.5,
            'tf': 10.0,
            'r': 12.0,
        },
        'PFC150x90x24': {
            'h': 150.0,
            'b': 90.0,
            'tw': 6.5,
            'tf': 12.0,
            'r': 12.0,
        },
        'PFC180x75x20': {
            'h': 180.0,
            'b': 75.0,
            'tw': 6.0,
            'tf': 10.5,
            'r': 12.0,
        },
        'PFC180x90x26': {
            'h': 180.0,
            'b': 90.0,
            'tw': 6.5,
            'tf': 12.5,
            'r': 12.0,
        },
        'PFC200x75x23': {
            'h': 200.0,
            'b': 75.0,
            'tw': 6.0,
            'tf': 12.5,
            'r': 12.0,
        },
        'PFC200x90x30': {
            'h': 200.0,
            'b': 90.0,
            'tw': 7.0,
            'tf': 14.0,
            'r': 12.0,
        },
        'PFC230x75x26': {
            'h': 230.0,
            'b': 75.0,
            'tw': 6.5,
            'tf': 12.5,
            'r': 12.0,
        },
        'PFC230x90x32': {
            'h': 230.0,
            'b': 90.0,
            'tw': 7.5,
            'tf': 14.0,
            'r': 12.0,
        },
        'PFC260x75x28': {
            'h': 260.0,
            'b': 75.0,
            'tw': 7.0,
            'tf': 12.0,
            'r': 12.0,
        },
        'PFC260x90x35': {
            'h': 260.0,
            'b': 90.0,
            'tw': 8.0,
            'tf': 14.0,
            'r': 12.0,
        },
        'PFC300x90x41': {
            'h': 300.0,
            'b': 90.0,
            'tw': 9.0,
            'tf': 15.5,
            'r': 12.0,
        },
        'PFC300x100x46': {
            'h': 300.0,
            'b': 100.0,
            'tw': 9.0,
            'tf': 16.5,
            'r': 15.0,
        },
        'PFC380x100x54': {
            'h': 380.0,
            'b': 100.0,
            'tw': 9.5,
            'tf': 17.5,
            'r': 15.0,
        },
        'PFC430x100x64': {
            'h': 430.0,
            'b': 100.0,
            'tw': 11.0,
            'tf': 19.0,
            'r': 15.0,
        },
    }

    @classmethod
    def get_polygon(cls, name: str) -> Polygon:
        """Returns a shapely polygon representing a PFC section."""
        parameters = cls.parameters.get(name)
        if parameters is None:
            raise ValueError(
                f"Profile '{name}' not found in PFC sections. "
                "Select a valid profile (available ones: "
                f"{cls.profiles()})"
            )
        return _create_parallel_U_section(**parameters)

    @classmethod
    def profiles(cls) -> list:
        """Returns a list containing all available profiles."""
        return list(cls.parameters.keys())

    def __init__(self, name: str) -> None:
        """Creates a new PFC object."""
        parameters = self.parameters.get(name)
        if parameters is None:
            raise ValueError(
                f"Profile '{name}' not found in PFC sections. "
                "Select a valid profile (available ones: "
                f"{self.profiles()})"
            )
        super().__init__()
        self._h = parameters.get('h')
        self._b = parameters.get('b')
        self._tw = parameters.get('tw')
        self._tf = parameters.get('tf')
        self._r = parameters.get('r')

        self._polygon = _create_parallel_U_section(
            h=self._h,
            b=self._b,
            tw=self._tw,
            tf=self._tf,
            r=self._r,
        )

    @property
    def polygon(self) -> Polygon:
        """Returns shapely Polygon of section.

        Returns:
            Polygon: The representation of the PFC section.
        """
        return self._polygon

    @property
    def h(self) -> float:
        """Returns height of PFC section.

        Returns:
            float: Height h of PFC section.
        """
        return self._h

    @property
    def b(self) -> float:
        """Returns width of PFC section.

        Returns:
            float: Width b of PFC section.
        """
        return self._b

    @property
    def tw(self) -> float:
        """Returns thickness of web of PFC section.

        Returns:
            float: Web thickness tw of PFC section.
        """
        return self._tw

    @property
    def tf(self) -> float:
        """Returns thickness of flange of PFC section.

        Returns:
            float: Flange thickness tf of PFC section.
        """
        return self._tf

    @property
    def r(self) -> float:
        """Returns fillet radius of PFC section.

        Returns:
            float: Fillet radius r of PFC section.
        """
        return self._r
