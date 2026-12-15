"""HL profiles."""

from shapely import (
    Polygon,
)

from ._base_profile import BaseProfile
from ._common_functions import (
    _create_I_section,
)


class HL(BaseProfile):
    """Simple class for representing an HL profile.

    HL 920-1100 profiles. The dimensions are taken from the ArcelorMittal
    Long Carbon Europe "Sales Programme", where they are given as
    "Dimensions: ASTM A 6/A 6M - 07". The profiles are selected with names
    such as 'HL920x344' or 'HL1000M'.
    """

    parameters = {
        'HL920x342': {
            'h': 912.0,
            'b': 418.0,
            'tw': 19.3,
            'tf': 32.0,
            'r': 24.0,
        },
        'HL920x365': {
            'h': 916.0,
            'b': 419.0,
            'tw': 20.3,
            'tf': 34.3,
            'r': 24.0,
        },
        'HL920x387': {
            'h': 921.0,
            'b': 420.0,
            'tw': 21.3,
            'tf': 36.6,
            'r': 24.0,
        },
        'HL920x417': {
            'h': 928.0,
            'b': 422.0,
            'tw': 22.5,
            'tf': 39.9,
            'r': 24.0,
        },
        'HL920x446': {
            'h': 933.0,
            'b': 423.0,
            'tw': 24.0,
            'tf': 42.7,
            'r': 24.0,
        },
        'HL920x488': {
            'h': 942.0,
            'b': 422.0,
            'tw': 25.9,
            'tf': 47.0,
            'r': 24.0,
        },
        'HL920x534': {
            'h': 950.0,
            'b': 425.0,
            'tw': 28.4,
            'tf': 51.1,
            'r': 24.0,
        },
        'HL920x585': {
            'h': 960.0,
            'b': 427.0,
            'tw': 31.0,
            'tf': 55.9,
            'r': 24.0,
        },
        'HL920x653': {
            'h': 972.0,
            'b': 431.0,
            'tw': 34.5,
            'tf': 62.0,
            'r': 24.0,
        },
        'HL920x784': {
            'h': 996.0,
            'b': 437.0,
            'tw': 40.9,
            'tf': 73.9,
            'r': 24.0,
        },
        'HL920x967': {
            'h': 1028.0,
            'b': 446.0,
            'tw': 50.0,
            'tf': 89.9,
            'r': 24.0,
        },
        'HL920x344': {
            'h': 927.0,
            'b': 418.0,
            'tw': 19.3,
            'tf': 32.0,
            'r': 19.0,
        },
        'HL920x368': {
            'h': 931.0,
            'b': 419.0,
            'tw': 20.3,
            'tf': 34.3,
            'r': 19.0,
        },
        'HL920x390': {
            'h': 936.0,
            'b': 420.0,
            'tw': 21.3,
            'tf': 36.6,
            'r': 19.0,
        },
        'HL920x420': {
            'h': 943.0,
            'b': 422.0,
            'tw': 22.5,
            'tf': 39.9,
            'r': 19.0,
        },
        'HL920x449': {
            'h': 948.0,
            'b': 423.0,
            'tw': 24.0,
            'tf': 42.7,
            'r': 19.0,
        },
        'HL920x491': {
            'h': 957.0,
            'b': 422.0,
            'tw': 25.9,
            'tf': 47.0,
            'r': 19.0,
        },
        'HL920x537': {
            'h': 965.0,
            'b': 425.0,
            'tw': 28.4,
            'tf': 51.1,
            'r': 19.0,
        },
        'HL920x588': {
            'h': 975.0,
            'b': 427.0,
            'tw': 31.0,
            'tf': 55.9,
            'r': 19.0,
        },
        'HL920x656': {
            'h': 987.0,
            'b': 431.0,
            'tw': 34.5,
            'tf': 62.0,
            'r': 19.0,
        },
        'HL920x725': {
            'h': 999.0,
            'b': 434.0,
            'tw': 38.1,
            'tf': 68.1,
            'r': 19.0,
        },
        'HL920x787': {
            'h': 1011.0,
            'b': 437.0,
            'tw': 40.9,
            'tf': 73.9,
            'r': 19.0,
        },
        'HL920x970': {
            'h': 1043.0,
            'b': 446.0,
            'tw': 50.0,
            'tf': 89.9,
            'r': 19.0,
        },
        'HL1000AA': {
            'h': 982.0,
            'b': 400.0,
            'tw': 16.5,
            'tf': 27.1,
            'r': 30.0,
        },
        'HL1000A': {
            'h': 990.0,
            'b': 400.0,
            'tw': 16.5,
            'tf': 31.0,
            'r': 30.0,
        },
        'HL1000B': {
            'h': 1000.0,
            'b': 400.0,
            'tw': 19.0,
            'tf': 36.1,
            'r': 30.0,
        },
        'HL1000M': {
            'h': 1008.0,
            'b': 402.0,
            'tw': 21.1,
            'tf': 40.0,
            'r': 30.0,
        },
        'HL1000x443': {
            'h': 1012.0,
            'b': 402.0,
            'tw': 23.6,
            'tf': 41.9,
            'r': 30.0,
        },
        'HL1000x483': {
            'h': 1020.0,
            'b': 404.0,
            'tw': 25.4,
            'tf': 46.0,
            'r': 30.0,
        },
        'HL1000x539': {
            'h': 1030.0,
            'b': 407.0,
            'tw': 28.4,
            'tf': 51.1,
            'r': 30.0,
        },
        'HL1000x554': {
            'h': 1032.0,
            'b': 408.0,
            'tw': 29.5,
            'tf': 52.0,
            'r': 30.0,
        },
        'HL1000x591': {
            'h': 1040.0,
            'b': 409.0,
            'tw': 31.0,
            'tf': 55.9,
            'r': 30.0,
        },
        'HL1000x642': {
            'h': 1048.0,
            'b': 412.0,
            'tw': 34.0,
            'tf': 60.0,
            'r': 30.0,
        },
        'HL1000x748': {
            'h': 1068.0,
            'b': 417.0,
            'tw': 39.0,
            'tf': 70.0,
            'r': 30.0,
        },
        'HL1000x883': {
            'h': 1092.0,
            'b': 424.0,
            'tw': 45.5,
            'tf': 82.0,
            'r': 30.0,
        },
        'HL1100A': {
            'h': 1090.0,
            'b': 400.0,
            'tw': 18.0,
            'tf': 31.0,
            'r': 20.0,
        },
        'HL1100B': {
            'h': 1100.0,
            'b': 400.0,
            'tw': 20.0,
            'tf': 36.0,
            'r': 20.0,
        },
        'HL1100M': {
            'h': 1108.0,
            'b': 402.0,
            'tw': 22.0,
            'tf': 40.0,
            'r': 20.0,
        },
        'HL1100R': {
            'h': 1118.0,
            'b': 405.0,
            'tw': 26.0,
            'tf': 45.0,
            'r': 20.0,
        },
    }

    @classmethod
    def get_polygon(cls, name: str) -> Polygon:
        """Returns a shapely polygon representing an HL section."""
        parameters = cls.parameters.get(name)
        if parameters is None:
            raise ValueError(
                f"Profile '{name}' not found in HL sections. "
                "Select a valid profile (available ones: "
                f"{cls.profiles()})"
            )
        return _create_I_section(**parameters)

    @classmethod
    def profiles(cls) -> list:
        """Returns a list containing all available profiles."""
        return list(cls.parameters.keys())

    def __init__(self, name: str) -> None:
        """Creates a new HL object."""
        parameters = self.parameters.get(name)
        if parameters is None:
            raise ValueError(
                f"Profile '{name}' not found in HL sections. "
                "Select a valid profile (available ones: "
                f"{self.profiles()})"
            )
        super().__init__()
        self._h = parameters.get('h')
        self._b = parameters.get('b')
        self._tw = parameters.get('tw')
        self._tf = parameters.get('tf')
        self._r = parameters.get('r')
        self._polygon = _create_I_section(**parameters)

    @property
    def polygon(self) -> Polygon:
        """Returns shapely Polygon of section.

        Returns:
            Polygon: Polygon representation of the HL section.
        """
        return self._polygon

    @property
    def h(self) -> float:
        """Returns Height of HL section.

        Returns:
            float: Height h of HL section.
        """
        return self._h

    @property
    def b(self) -> float:
        """Returns width of HL section.

        Returns:
            float: Width b of HL section.
        """
        return self._b

    @property
    def tw(self) -> float:
        """Returns thickness of web of HL section.

        Returns:
            float: Web thickness tw of HL section.
        """
        return self._tw

    @property
    def tf(self) -> float:
        """Returns thickness of flange of HL section.

        Returns:
            float: Flange thickness tf of HL section.
        """
        return self._tf

    @property
    def r(self) -> float:
        """Returns fillet radius of HL section.

        Returns:
            float: Fillet radius r of HL section.
        """
        return self._r
