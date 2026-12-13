"""IPE profiles."""

from shapely import (
    Polygon,
)

from ._base_profile import BaseProfile
from ._common_functions import (
    _create_I_section,
)


class IPE(BaseProfile):
    """Simple class for representing an IPE profile.

    IPE 80-600 in accordance with standard Euronorm 19-57.

    The IPE AA (80-240), IPE A (80-600) and IPE O (180-600) profiles are
    included as well. Their dimensions are taken from the ArcelorMittal Long
    Carbon Europe "Sales Programme" (2007 edition) and are in accordance with
    the mill standard of the producer. They are selected with names such as
    'IPEAA80', 'IPEA80' and 'IPEO180'. A numeric name always refers to the
    plain IPE series, e.g. 80 gives 'IPE80'.
    """

    parameters = {
        'IPE80': {'h': 80.0, 'b': 46.0, 'tw': 3.8, 'tf': 5.2, 'r': 5.0},
        'IPE100': {'h': 100.0, 'b': 55.0, 'tw': 4.1, 'tf': 5.7, 'r': 7.0},
        'IPE120': {'h': 120.0, 'b': 64.0, 'tw': 4.4, 'tf': 6.3, 'r': 7.0},
        'IPE140': {'h': 140.0, 'b': 73.0, 'tw': 4.7, 'tf': 6.9, 'r': 7.0},
        'IPE160': {'h': 160.0, 'b': 82.0, 'tw': 5.0, 'tf': 7.4, 'r': 9.0},
        'IPE180': {'h': 180.0, 'b': 91.0, 'tw': 5.3, 'tf': 8.0, 'r': 9.0},
        'IPE200': {'h': 200.0, 'b': 100.0, 'tw': 5.6, 'tf': 8.5, 'r': 12.0},
        'IPE220': {'h': 220.0, 'b': 110.0, 'tw': 5.9, 'tf': 9.2, 'r': 12.0},
        'IPE240': {'h': 240.0, 'b': 120.0, 'tw': 6.2, 'tf': 9.8, 'r': 15.0},
        'IPE270': {'h': 270.0, 'b': 135.0, 'tw': 6.6, 'tf': 10.2, 'r': 15.0},
        'IPE300': {'h': 300.0, 'b': 150.0, 'tw': 7.1, 'tf': 10.7, 'r': 15.0},
        'IPE330': {'h': 330.0, 'b': 160.0, 'tw': 7.5, 'tf': 11.5, 'r': 18.0},
        'IPE360': {'h': 360.0, 'b': 170.0, 'tw': 8.0, 'tf': 12.7, 'r': 18.0},
        'IPE400': {'h': 400.0, 'b': 180.0, 'tw': 8.6, 'tf': 13.5, 'r': 21.0},
        'IPE450': {'h': 450.0, 'b': 190.0, 'tw': 9.4, 'tf': 14.6, 'r': 21.0},
        'IPE500': {'h': 500.0, 'b': 200.0, 'tw': 10.2, 'tf': 16.0, 'r': 21.0},
        'IPE550': {'h': 550.0, 'b': 210.0, 'tw': 11.1, 'tf': 17.2, 'r': 24.0},
        'IPE600': {'h': 600.0, 'b': 220.0, 'tw': 12.0, 'tf': 19.0, 'r': 24.0},
        'IPEAA80': {'h': 78.0, 'b': 46.0, 'tw': 3.2, 'tf': 4.2, 'r': 5.0},
        'IPEAA100': {'h': 97.6, 'b': 55.0, 'tw': 3.6, 'tf': 4.5, 'r': 7.0},
        'IPEAA120': {'h': 117.0, 'b': 64.0, 'tw': 3.8, 'tf': 4.8, 'r': 7.0},
        'IPEAA140': {'h': 136.6, 'b': 73.0, 'tw': 3.8, 'tf': 5.2, 'r': 7.0},
        'IPEAA160': {'h': 156.4, 'b': 82.0, 'tw': 4.0, 'tf': 5.6, 'r': 7.0},
        'IPEAA180': {'h': 176.4, 'b': 91.0, 'tw': 4.3, 'tf': 6.2, 'r': 9.0},
        'IPEAA200': {'h': 196.4, 'b': 100.0, 'tw': 4.5, 'tf': 6.7, 'r': 12.0},
        'IPEAA220': {'h': 216.4, 'b': 110.0, 'tw': 4.7, 'tf': 7.4, 'r': 12.0},
        'IPEAA240': {'h': 236.4, 'b': 120.0, 'tw': 4.8, 'tf': 8.0, 'r': 15.0},
        'IPEA80': {'h': 78.0, 'b': 46.0, 'tw': 3.3, 'tf': 4.2, 'r': 5.0},
        'IPEA100': {'h': 98.0, 'b': 55.0, 'tw': 3.6, 'tf': 4.7, 'r': 7.0},
        'IPEA120': {'h': 117.6, 'b': 64.0, 'tw': 3.8, 'tf': 5.1, 'r': 7.0},
        'IPEA140': {'h': 137.4, 'b': 73.0, 'tw': 3.8, 'tf': 5.6, 'r': 7.0},
        'IPEA160': {'h': 157.0, 'b': 82.0, 'tw': 4.0, 'tf': 5.9, 'r': 9.0},
        'IPEA180': {'h': 177.0, 'b': 91.0, 'tw': 4.3, 'tf': 6.5, 'r': 9.0},
        'IPEA200': {'h': 197.0, 'b': 100.0, 'tw': 4.5, 'tf': 7.0, 'r': 12.0},
        'IPEA220': {'h': 217.0, 'b': 110.0, 'tw': 5.0, 'tf': 7.7, 'r': 12.0},
        'IPEA240': {'h': 237.0, 'b': 120.0, 'tw': 5.2, 'tf': 8.3, 'r': 15.0},
        'IPEA270': {'h': 267.0, 'b': 135.0, 'tw': 5.5, 'tf': 8.7, 'r': 15.0},
        'IPEA300': {'h': 297.0, 'b': 150.0, 'tw': 6.1, 'tf': 9.2, 'r': 15.0},
        'IPEA330': {'h': 327.0, 'b': 160.0, 'tw': 6.5, 'tf': 10.0, 'r': 18.0},
        'IPEA360': {'h': 357.6, 'b': 170.0, 'tw': 6.6, 'tf': 11.5, 'r': 18.0},
        'IPEA400': {'h': 397.0, 'b': 180.0, 'tw': 7.0, 'tf': 12.0, 'r': 21.0},
        'IPEA450': {'h': 447.0, 'b': 190.0, 'tw': 7.6, 'tf': 13.1, 'r': 21.0},
        'IPEA500': {'h': 497.0, 'b': 200.0, 'tw': 8.4, 'tf': 14.5, 'r': 21.0},
        'IPEA550': {'h': 547.0, 'b': 210.0, 'tw': 9.0, 'tf': 15.7, 'r': 24.0},
        'IPEA600': {'h': 597.0, 'b': 220.0, 'tw': 9.8, 'tf': 17.5, 'r': 24.0},
        'IPEO180': {'h': 182.0, 'b': 92.0, 'tw': 6.0, 'tf': 9.0, 'r': 9.0},
        'IPEO200': {'h': 202.0, 'b': 102.0, 'tw': 6.2, 'tf': 9.5, 'r': 12.0},
        'IPEO220': {'h': 222.0, 'b': 112.0, 'tw': 6.6, 'tf': 10.2, 'r': 12.0},
        'IPEO240': {'h': 242.0, 'b': 122.0, 'tw': 7.0, 'tf': 10.8, 'r': 15.0},
        'IPEO270': {'h': 274.0, 'b': 136.0, 'tw': 7.5, 'tf': 12.2, 'r': 15.0},
        'IPEO300': {'h': 304.0, 'b': 152.0, 'tw': 8.0, 'tf': 12.7, 'r': 15.0},
        'IPEO330': {'h': 334.0, 'b': 162.0, 'tw': 8.5, 'tf': 13.5, 'r': 18.0},
        'IPEO360': {'h': 364.0, 'b': 172.0, 'tw': 9.2, 'tf': 14.7, 'r': 18.0},
        'IPEO400': {'h': 404.0, 'b': 182.0, 'tw': 9.7, 'tf': 15.5, 'r': 21.0},
        'IPEO450': {'h': 456.0, 'b': 192.0, 'tw': 11.0, 'tf': 17.6, 'r': 21.0},
        'IPEO500': {'h': 506.0, 'b': 202.0, 'tw': 12.0, 'tf': 19.0, 'r': 21.0},
        'IPEO550': {'h': 556.0, 'b': 212.0, 'tw': 12.7, 'tf': 20.2, 'r': 24.0},
        'IPEO600': {'h': 610.0, 'b': 224.0, 'tw': 15.0, 'tf': 24.0, 'r': 24.0},
    }

    @classmethod
    def get_polygon(cls, name: str) -> Polygon:
        """Returns a shapely polygon representing an IPE section."""
        if isinstance(name, (float, int)):
            name = f'IPE{int(name):0d}'
        parameters = cls.parameters.get(name)
        if parameters is None:
            raise ValueError(
                f"Profile '{name}' not found in IPE sections. "
                "Select a valid profile (available ones: "
                f"{cls.profiles()})"
            )
        return _create_I_section(**parameters)

    @classmethod
    def profiles(cls) -> list:
        """Returns a list containing all available profiles."""
        return list(cls.parameters.keys())

    def __init__(self, name: str) -> None:
        """Creates a new IPE object."""
        if isinstance(name, (float, int)):
            name = f'IPE{int(name):0d}'
        parameters = self.parameters.get(name)
        if parameters is None:
            raise ValueError(
                f"Profile '{name}' not found in IPE sections. "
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
            Polygon: The represention of the IPE section.
        """
        return self._polygon

    @property
    def h(self) -> float:
        """Returns height of IPE section.

        Returns:
            float: Height h of IPE section.
        """
        return self._h

    @property
    def b(self) -> float:
        """Returns width of IPE section.

        Returns:
            float: Width b of IPE section.
        """
        return self._b

    @property
    def tw(self) -> float:
        """Returns thickness of web of IPE section.

        Returns:
            float: Web thickness tw of IPE section.
        """
        return self._tw

    @property
    def tf(self) -> float:
        """Returns thickness of flange of IPE section.

        Returns:
            float: Flange thickness tw of IPE section.
        """
        return self._tf

    @property
    def r(self) -> float:
        """Returns fillet radius of IPE section.

        Returns:
            float: Fillet radius r of IPE section.
        """
        return self._r
