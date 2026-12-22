# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""What heat does to a vaccine, and to the indicator stuck on its vial.

Temperatures are in degrees Celsius; rates are per day.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

R = 8.314462618  # J/mol/K
KELVIN = 273.15


@dataclass(frozen=True)
class Arrhenius:
    """A reaction whose rate doubles every so often as it warms.

    Args:
      activation_energy: J/mol.
      rate_at_37: reaction rate at 37 degC, per day. The reaction is complete at 1.
    """

    activation_energy: float
    rate_at_37: float

    @classmethod
    def from_two_points(cls, t1: float, days1: float, t2: float, days2: float) -> Arrhenius:
        """Fit to two times to completion, each at a fixed temperature."""
        if t1 == t2:
            raise ValueError("two different temperatures are needed")
        k1, k2 = 1 / days1, 1 / days2
        ea = R * np.log(k1 / k2) / (1 / (t2 + KELVIN) - 1 / (t1 + KELVIN))
        return cls(ea, k1 * np.exp(-ea / R * (1 / (37 + KELVIN) - 1 / (t1 + KELVIN))))

    def rate(self, celsius):
        """Fraction of the reaction completed per day at this temperature."""
        t = np.asarray(celsius, float) + KELVIN
        return self.rate_at_37 * np.exp(-self.activation_energy / R * (1 / t - 1 / (37 + KELVIN)))

    def days_to_complete(self, celsius) -> float:
        return 1 / self.rate(celsius)

    @property
    def q10(self) -> float:
        """How many times faster the reaction runs for 10 K more, around 25 degC."""
        return float(self.rate(35) / self.rate(25))


# WHO PQS specification E006/IN05.4, table 1a: the slowest a monitor of each type may react.
# Days to end point at +37 degC and at the second listed temperature.
VVM_SPEC = {"VVM30": (30, 25, 193), "VVM14": (14, 25, 90), "VVM7": (7, 25, 45), "VVM2": (2, 5, 225)}


def vvm(kind: str = "VVM30") -> Arrhenius:
    """A vaccine vial monitor that reacts exactly as fast as the WHO specification allows."""
    if kind not in VVM_SPEC:
        raise ValueError(f"unknown monitor {kind!r}; choose from {', '.join(VVM_SPEC)}")
    d37, t2, d2 = VVM_SPEC[kind]
    return Arrhenius.from_two_points(37, d37, t2, d2)


@dataclass(frozen=True)
class Vaccine:
    """What matters about a vaccine on a journey.

    Args:
      name: what it is.
      monitor: the vial monitor type printed on its label.
      freeze_sensitive: whether freezing ruins it.
      freezing_limit: degC. WHO equipment tests allow no excursion below -0.5 degC
        (PQS E003/TS01-VP.1), and that is the limit used here.
      potency: heat kinetics of the vaccine itself, if you have stability data for it. None by
        default: this package ships no invented potency constants.
    """

    name: str
    monitor: str = "VVM30"
    freeze_sensitive: bool = True
    freezing_limit: float = -0.5
    potency: Arrhenius | None = None
