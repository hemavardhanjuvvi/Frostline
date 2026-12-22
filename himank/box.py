# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""A cold box on a journey: ice melting inside, sun outside, a vial in the middle."""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import solve_ivp

from .kinetics import Arrhenius, Vaccine, vvm

ICE_LATENT = 333_550.0  # J/kg
ICE_CP, WATER_CP, AIR_CP = 2050.0, 4186.0, 1005.0


@dataclass(frozen=True)
class ColdBox:
    """A passive container.

    Args:
      litres: internal volume.
      wall_watts_per_kelvin: heat that leaks in per kelvin of difference. A WHO-qualified
        long-range carrier is about 0.2 W/K; a cheap picnic box about 1.5 W/K.
      pack_kg: mass of water in the ice packs.
      pack_start: their temperature when the lid closes. Straight from a freezer this is
        about -20 degC; "conditioned" packs have been left out until they start to sweat, at 0.
      vial_kg: mass of vaccine in the box.
      pack_coupling, vial_coupling: W/K between the air and the packs, and the air and the vials.
      opened: (hour, seconds) pairs. Each opening swaps the air for ambient air.
    """

    litres: float = 20.0
    wall_watts_per_kelvin: float = 0.22
    pack_kg: float = 4.0
    pack_start: float = -20.0
    vial_kg: float = 1.2
    pack_coupling: float = 3.0
    vial_coupling: float = 0.6
    opened: tuple[tuple[float, float], ...] = ()

    def __post_init__(self):
        if self.vial_kg <= 0:
            raise ValueError("a box with no vaccine in it has nothing to simulate")
        if self.pack_kg < 0 or self.wall_watts_per_kelvin <= 0 or self.vial_coupling <= 0:
            raise ValueError("mass must be non-negative and conductances positive")
        if self.pack_kg and self.pack_coupling <= 0:
            raise ValueError("ice packs need a positive coupling to the air")

    @property
    def pack_conductance(self) -> float:
        """W/K from the outside air to melting ice: the wall and the pack coupling in series."""
        return 1 / (1 / self.wall_watts_per_kelvin + 1 / self.pack_coupling)

    @property
    def effective_conductance(self) -> float:
        """W/K from the outside air to the vials when there is no ice: two resistances in series."""
        return 1 / (1 / self.wall_watts_per_kelvin + 1 / self.vial_coupling)

    @property
    def air_capacity(self) -> float:
        """J/K. Small enough that the model treats the air as massless; kept for reference."""
        return 1.2 * self.litres * 1e-3 * AIR_CP

    def energy_to_thaw(self) -> float:
        """Heat the packs can absorb before they are warm water at 0 degC, J."""
        return self.pack_kg * (ICE_LATENT + ICE_CP * max(-self.pack_start, 0))


def indian_day(mean: float = 32.0, swing: float = 8.0, peak_hour: float = 15.0):
    """Ambient temperature on a hot plains day: a sine with its peak in mid-afternoon."""
    return lambda h: mean + swing * np.sin(2 * np.pi * (np.asarray(h) - peak_hour + 6) / 24)


@dataclass
class Journey:
    """The result of carrying vaccine from one place to another."""

    hours: np.ndarray
    ambient: np.ndarray
    air: np.ndarray
    vial: np.ndarray
    pack: np.ndarray
    pack_enthalpy: np.ndarray  # J relative to ice at 0 degC
    ice_fraction: np.ndarray
    monitor: np.ndarray  # fraction of the indicator reaction completed
    potency_lost: np.ndarray
    vaccine: Vaccine

    @property
    def ice_ran_out(self) -> float | None:
        """Hour at which the last ice melted, or None."""
        i = np.argmax(self.ice_fraction <= 0)
        return float(self.hours[i]) if self.ice_fraction[-1] <= 0 else None

    @property
    def froze(self) -> float | None:
        """Hour at which the vaccine first went below its freezing point, or None."""
        below = self.vial < self.vaccine.freezing_point
        return float(self.hours[np.argmax(below)]) if below.any() else None

    @property
    def verdict(self) -> str:
        """What a health worker would do with this vial on arrival."""
        if self.vaccine.freeze_sensitive and self.froze is not None:
            return "discard: frozen"
        if self.monitor[-1] >= 1:
            return "discard: monitor at end point"
        return "use"

    def summary(self) -> str:
        return (f"{self.vaccine.name}: {self.verdict}. Peak vial {self.vial.max():.1f} degC, "
                f"minimum {self.vial.min():.1f} degC, monitor {100 * self.monitor[-1]:.0f} % used, "
                f"potency lost {100 * self.potency_lost[-1]:.1f} %, "
                f"ice {'out at %.1f h' % self.ice_ran_out if self.ice_ran_out else 'left over'}.")  # fmt: skip


def carry(box: ColdBox, vaccine: Vaccine, hours: float, ambient=None, start: float = 5.0,
          monitor_used: float = 0.0, max_step: float = 0.05) -> Journey:  # fmt: skip
    """Carry a box of vaccine for some hours and see what arrives.

    Args:
      ambient: callable giving outside temperature in degC against hours. Default: a hot day.
      start: temperature of the vials and air when the lid closes.
      monitor_used: how much of the vial monitor was already spent before this trip.
    """
    outside = ambient if ambient is not None else indian_day()
    monitor, potency = vvm(vaccine.monitor), vaccine.potency
    # State: vial temperature, pack enthalpy (J, zero when the pack is all ice at 0 degC), and the
    # two reactions. The air holds about 24 J/K against 5000 for the vials, so it is taken as
    # massless: its temperature follows from the balance of the three flows through it. That also
    # keeps the equations from going stiff when the lid is open.
    c_vial = box.vial_kg * WATER_CP
    h_cold = -box.pack_kg * ICE_CP * max(-box.pack_start, 0)
    opened = np.array(box.opened, float).reshape(-1, 2)

    def pack_temperature(h):
        if not box.pack_kg:
            return 0.0  # no packs: the flow to them is zero, so this value is never used
        if h < 0:
            return h / (box.pack_kg * ICE_CP)
        if h < box.pack_kg * ICE_LATENT:
            return 0.0
        return (h - box.pack_kg * ICE_LATENT) / (box.pack_kg * WATER_CP)

    def flows(t, vial, h):
        amb = float(outside(t))
        pack = pack_temperature(h)
        ua = box.wall_watts_per_kelvin
        # While the lid is open, outside air pours in.
        if len(opened) and ((t >= opened[:, 0]) & (t < opened[:, 0] + opened[:, 1] / 3600)).any():
            ua += 50.0
        kp = box.pack_coupling if box.pack_kg else 0.0
        air = (ua * amb + kp * pack + box.vial_coupling * vial) / (ua + kp + box.vial_coupling)
        return air, kp * (air - pack), box.vial_coupling * (air - vial)

    def rhs(t, y):
        vial, h = y[0], y[1]
        _, to_pack, to_vial = flows(t, vial, h)
        # Heat flows are in watts and time is in hours, hence the 3600.
        return [3600 * to_vial / c_vial, 3600 * to_pack, monitor.rate(vial) / 24, potency.rate(vial) / 24]

    t = np.arange(0, hours + 1e-9, max_step)
    sol = solve_ivp(rhs, (0, hours), [start, h_cold, monitor_used, 0.0], t_eval=t, max_step=max_step,
                    rtol=1e-8, atol=[1e-7, 1e-4, 1e-13, 1e-13])  # fmt: skip
    if not sol.success:
        raise RuntimeError(sol.message)
    vial, h, m, p = sol.y
    pack = np.array([pack_temperature(x) for x in h])
    air = np.array([flows(ti, v, hi)[0] for ti, v, hi in zip(t, vial, h)])
    ice = np.clip(1 - np.maximum(h, 0) / (box.pack_kg * ICE_LATENT), 0, 1) if box.pack_kg else np.zeros_like(t)
    return Journey(t, np.asarray(outside(t), float), air, vial, pack, h, ice, m, 1 - np.exp(-p), vaccine)


def condition_packs(box: ColdBox, minutes: float) -> ColdBox:
    """Leave frozen packs out until their surfaces melt; a rough rule of 1 K gained per minute."""
    return replace(box, pack_start=min(0.0, box.pack_start + minutes))


# Representative vaccines. Potency kinetics are illustrative placeholders unless you measure yours.
HEPATITIS_B = Vaccine("Hepatitis B", Arrhenius.from_two_points(37, 30, 45, 7), "VVM30", freeze_sensitive=True)
DTP = Vaccine("DTP", Arrhenius.from_two_points(37, 14, 45, 3), "VVM14", freeze_sensitive=True)
MEASLES = Vaccine("Measles (reconstituted)", Arrhenius.from_two_points(37, 2, 25, 7), "VVM2", freeze_sensitive=False)
