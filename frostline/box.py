# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""A cold box on a journey: ice inside, sun outside, and vials in two places."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp

from .kinetics import Vaccine, vvm
from .packs import LATENT, WATER_CP, IcePacks, water_temperature


@dataclass(frozen=True)
class ColdBox:
    """A passive container.

    Args:
      packs: the ice, or None.
      wall: heat that leaks in per kelvin of difference, W/K.
      vial_kg: mass of vaccine and glass, counted as water.
      pack_air, vial_air: W/K between the air inside and all the packs, and all the vials.
      touching: share of the vials that stand against an ice pack.
      contact: extra W/K between those vials and the packs, through the wall of the vial or carton.
      openings: (hour, seconds) pairs when the lid is open.
      open_lid: W/K added to the wall while it is.
      jacket: kg of water in a liner between the packs and everything else. 0 for a plain carrier.
        Without packs the liner is still there and touches the air and the vials in the same way.
      jacket_start: its temperature when the lid closes, degC.
      pack_jacket: W/K between all the packs and the liner.
    """

    packs: IcePacks | None = field(default_factory=IcePacks.frozen)
    wall: float = 0.35
    vial_kg: float = 0.6
    pack_air: float = 2.0
    vial_air: float = 0.6
    touching: float = 0.3
    contact: float = 0.3
    openings: tuple[tuple[float, float], ...] = ()
    open_lid: float = 5.0
    jacket: float = 0.0
    jacket_start: float = 25.0
    pack_jacket: float = 15.0

    def __post_init__(self):
        if min(self.wall, self.vial_kg, self.pack_air, self.vial_air) <= 0:
            raise ValueError("wall, vial_kg, pack_air and vial_air must be positive")
        if not 0 < self.touching < 1 or self.contact < 0 or self.open_lid < 0:
            raise ValueError("need 0 < touching < 1 and non-negative contact and open_lid")
        if self.jacket < 0 or self.jacket_start < 0 or self.pack_jacket <= 0:
            raise ValueError("need a non-negative jacket that starts as water, and a positive pack_jacket")


def indian_day(mean: float = 32.0, swing: float = 8.0, peak_hour: float = 15.0, start: float = 7.0):
    """Outside temperature against hours since ``start`` o'clock: a sine that peaks mid-afternoon."""
    return lambda h: mean + swing * np.sin(2 * np.pi * (np.asarray(h) + start - peak_hour + 6) / 24)


@dataclass
class Journey:
    """What happened, sampled every few minutes. Temperatures in degC."""

    hours: np.ndarray
    ambient: np.ndarray
    air: np.ndarray
    middle: np.ndarray  # vials away from the ice
    edge: np.ndarray  # vials against the ice
    ice_heat: np.ndarray  # J, see IcePacks.enthalpy
    ice: np.ndarray  # fraction still frozen
    monitor: np.ndarray  # share of the vial monitor used up, on the warmer vials
    potency_lost: np.ndarray | None
    vaccine: Vaccine
    liner: np.ndarray | None = None  # water jacket, if there is one

    @property
    def coldest(self) -> float:
        return float(min(self.middle.min(), self.edge.min()))

    @property
    def warmest(self) -> float:
        return float(max(self.middle.max(), self.edge.max()))

    @property
    def froze_at(self) -> float | None:
        """Hour when any vial first passed the freezing limit."""
        low = np.minimum(self.middle, self.edge) < self.vaccine.freezing_limit
        return float(self.hours[np.argmax(low)]) if low.any() else None

    @property
    def ice_gone_at(self) -> float | None:
        gone = self.ice <= 0
        return float(self.hours[np.argmax(gone)]) if gone.any() else None

    @property
    def concerns(self) -> list[str]:
        """Reasons to hold the vaccine back and follow the programme's own procedure."""
        out = []
        if self.vaccine.freeze_sensitive and self.froze_at is not None:
            out.append(
                f"vials against the ice fell below {self.vaccine.freezing_limit:g} degC at {self.froze_at:.1f} h"
            )
        if self.monitor[-1] >= 1:
            out.append("the vial monitor reached its end point")
        return out


def carry(box: ColdBox, vaccine: Vaccine, hours: float, ambient=None, start: float = 5.0,
          monitor_used: float = 0.0, sample: float = 0.05) -> Journey:  # fmt: skip
    """Carry a box for some hours.

    Args:
      ambient: outside temperature as a function of hours. Default: a hot day from 07:00.
      start: temperature of the vials when the lid closes.
      monitor_used: share of the vial monitor already spent before this trip.
      sample: hours between recorded points.
    """
    outside = ambient if ambient is not None else indian_day()
    label, packs = vvm(vaccine.monitor), box.packs
    potency = vaccine.potency.rate if vaccine.potency else (lambda c: 0.0)
    c_mid = box.vial_kg * (1 - box.touching) * WATER_CP
    c_edge = box.vial_kg * box.touching * WATER_CP
    k_mid, k_edge = box.vial_air * (1 - box.touching), box.vial_air * box.touching
    water = box.jacket
    k_pack = box.pack_air if packs or water else 0.0
    k_touch = box.contact if packs or water else 0.0
    k_liner = box.pack_jacket if packs else 0.0

    def flows(t, mid, edge, heat, lid, wet=0.0):
        amb = float(outside(t))
        ice = packs.temperature(heat) if packs else 0.0
        if water:  # the vials and the air see the liner instead of the ice
            ice, behind = water_temperature(wet, water), ice
        ua = box.wall + (box.open_lid if lid else 0.0)
        # The air weighs a few grams, so it is in balance at every moment.
        air = (ua * amb + k_pack * ice + k_mid * mid + k_edge * edge) / (ua + k_pack + k_mid + k_edge)
        touch = k_touch * (edge - ice)
        cold = k_pack * (air - ice) + touch
        through = k_liner * (ice - behind) if water else cold
        return air, k_mid * (air - mid), k_edge * (air - edge) - touch, through, cold - through

    # Integrate from one lid movement to the next, so that no opening can be stepped over.
    cuts = {0.0, float(hours)}
    for h, s in box.openings:
        cuts |= {min(max(h, 0.0), hours), min(max(h + s / 3600, 0.0), hours)}
    cuts = sorted(cuts)
    y = np.array(
        [
            start,
            start,
            packs.enthalpy if packs else 0.0,
            monitor_used,
            0.0,
            water * (LATENT + WATER_CP * box.jacket_start),
        ]
    )
    grid = np.linspace(0, hours, max(2, round(hours / sample) + 1))
    ts, ys, airs = [], [], []
    for a, b in zip(cuts[:-1], cuts[1:]):
        lid = any(h <= (a + b) / 2 < h + s / 3600 for h, s in box.openings)

        def rhs(t, y, lid=lid):
            _, to_mid, to_edge, to_ice, to_liner = flows(t, y[0], y[1], y[2], lid, y[5])
            # Heat flows are in watts and time in hours, hence the 3600.
            return [3600 * to_mid / c_mid, 3600 * to_edge / c_edge, 3600 * to_ice,
                    label.rate(max(y[0], y[1])) / 24, potency(max(y[0], y[1])) / 24, 3600 * to_liner]  # fmt: skip

        want = np.union1d(grid[(grid >= a) & (grid < b)], [a, b])
        sol = solve_ivp(
            rhs,
            (a, b),
            y,
            t_eval=want,
            max_step=0.1,
            method="LSODA" if water else "RK45",
            rtol=1e-7,
            atol=[1e-6, 1e-6, 1e-2, 1e-12, 1e-12, 1e-2],
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        y = sol.y[:, -1]
        last = b == cuts[-1]
        take = slice(None) if last else slice(None, -1)
        ts.append(sol.t[take])
        ys.append(sol.y[:, take])
        airs += [flows(t, *v[:3], lid, v[5])[0] for t, v in zip(sol.t[take], sol.y.T[take])]
    t, y = np.concatenate(ts), np.concatenate(ys, axis=1)
    ice = np.clip(1 - np.maximum(y[2], 0) / (packs.mass * LATENT), 0, 1) if packs else np.zeros_like(t)
    lost = 1 - np.exp(-y[4]) if vaccine.potency else None
    return Journey(t, np.asarray(outside(t), float) * np.ones_like(t), np.array(airs), y[0], y[1], y[2], ice, y[3], lost, vaccine,
                   np.array([water_temperature(h, water) for h in y[5]]) if water else None)  # fmt: skip
