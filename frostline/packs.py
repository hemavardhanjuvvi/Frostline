# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Ice packs on a table: how long until they stop being a danger to the vaccine?"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

LATENT = 333_550.0  # J/kg, melting of ice
ICE_CP, WATER_CP = 2050.0, 4186.0  # J/kg/K
ICE_CONDUCTIVITY = 2.2  # W/m/K


def water_temperature(heat: float, kg: float) -> float:
    """Temperature of ice and water in degC from their heat, counted from solid ice at 0 degC."""
    if 0 <= heat <= kg * LATENT:
        return 0.0
    return heat / (kg * ICE_CP) if heat < 0 else (heat - kg * LATENT) / (kg * WATER_CP)


def safe_jacket(packs: IcePacks, start: float = 25.0) -> float:
    """Water, kg, that takes up all the cold of packs below 0 degC without freezing through.

    It is an energy balance, so it holds whatever the heat-transfer coefficients are.
    """
    return max(-packs.enthalpy, 0.0) / (LATENT + WATER_CP * start)


@dataclass(frozen=True)
class IcePacks:
    """A set of equal packs, described by the heat stored in them.

    Args:
      count: number of packs.
      kg: water in each.
      length, width: size of the large face, m. The thickness follows from the mass.
      enthalpy: heat in all packs together, J, counted from solid ice at 0 degC. Negative while
        the ice is colder than 0, positive once some has melted.
    """

    count: int = 4
    kg: float = 0.4
    length: float = 0.163
    width: float = 0.090
    enthalpy: float = 0.0

    @classmethod
    def frozen(cls, celsius: float = -20.0, **kw) -> IcePacks:
        if celsius > 0:
            raise ValueError("frozen packs cannot be warmer than 0 degC")
        p = cls(**kw)
        return cls(**{**kw, "enthalpy": p.mass * ICE_CP * celsius})

    @property
    def mass(self) -> float:
        return self.count * self.kg

    @property
    def thickness(self) -> float:
        return self.kg / 917.0 / (self.length * self.width)

    @property
    def area(self) -> float:
        """Outer surface of all packs when none touch, m2."""
        a, b, c = self.length, self.width, self.thickness
        return self.count * 2 * (a * b + b * c + a * c)

    def temperature(self, enthalpy: float | None = None) -> float:
        return water_temperature(self.enthalpy if enthalpy is None else enthalpy, self.mass) if self.mass else 0.0

    @property
    def melted(self) -> float:
        """Fraction of the ice that is water."""
        return float(np.clip(self.enthalpy / (self.mass * LATENT), 0, 1)) if self.mass else 0.0

    def biot(self, film: float) -> float:
        """Resistance inside the ice over resistance to the air. Well below 1, one temperature will do."""
        return film * self.thickness / 2 / ICE_CONDUCTIVITY

    def minutes_to(self, melted: float, room: float, film: float = 9.0, exposed: float = 1.0) -> float:
        """Time on a table until this fraction has melted.

        Args:
          room: air temperature, degC.
          film: natural convection plus radiation, W/m2/K. Roughly 6 to 14 for a pack in still air;
            frost and condensation push it up.
          exposed: share of the surface that air can reach. 1 for packs standing apart, about a
            half for packs lying on a table or against each other.
        """
        if room <= 0:
            return np.inf
        g = film * exposed * self.area
        c = self.mass * ICE_CP
        t0 = min(self.temperature(), 0.0)
        warm = c / g * np.log((room - t0) / room)  # Newton heating up to 0 degC
        melt = max(melted * self.mass * LATENT - max(self.enthalpy, 0), 0) / (g * room)
        return float((warm + melt) / 60)

    def conditioned(self, minutes: float, room: float, film: float = 9.0, exposed: float = 1.0) -> IcePacks:
        """The same packs after standing out for some minutes: ice warms, melts, and the water then warms too."""
        g, h = film * exposed * self.area, self.enthalpy
        left, full = minutes * 60.0, self.mass * LATENT
        if not self.mass or not g:
            return self
        if h < 0:
            to_zero = 60 * self.minutes_to(0.0, room, film, exposed)
            if left < to_zero:
                c = self.mass * ICE_CP
                t = room - (room - self.temperature()) * np.exp(-g * left / c)
                return self._with(c * t)
            left, h = left - to_zero, 0.0
        if h <= full and h + g * room * left <= full:
            return self._with(h + g * room * left)
        if h < full:
            left, h = left - (full - h) / (g * room), full
        # All water. In a room below 0 degC it stops at 0 here; refreezing is not followed.
        t = room + (self.temperature(h) - room) * np.exp(-g * left / (self.mass * WATER_CP))
        return self._with(full + self.mass * WATER_CP * max(t, 0.0))

    def _with(self, enthalpy: float) -> IcePacks:
        return IcePacks(self.count, self.kg, self.length, self.width, float(enthalpy))
