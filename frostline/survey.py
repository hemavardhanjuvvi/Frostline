# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Nobody knows the heat-transfer coefficients of a real carrier. Try all the plausible ones."""

from __future__ import annotations

import numpy as np

from .box import ColdBox, carry
from .kinetics import Vaccine
from .packs import IcePacks

# Plausible ranges, chosen by engineering judgement and sampled uniformly in the logarithm. They
# are deliberately wide. They are not measurements: narrow them with a logger in your own box.
RANGES = {
    "wall": (0.2, 1.0),  # W/K
    "pack_air": (1.0, 6.0),  # W/K
    "vial_air": (0.2, 2.0),  # W/K
    "touching": (0.1, 0.5),  # share of vials
    "contact": (0.05, 1.0),  # W/K
    "film": (6.0, 14.0),  # W/m2/K, pack on a table
    "exposed": (0.5, 1.0),  # share of pack surface in free air
    "room": (20.0, 35.0),  # degC where the packs stand
    "freezer": (15.0, 25.0),  # degrees below zero
    "pack_jacket": (5.0, 50.0),  # W/K, only matters with a water jacket
}


def draw(n: int, seed: int = 0) -> list[dict[str, float]]:
    """Latin hypercube over RANGES: every parameter is spread evenly over its own range."""
    rng = np.random.default_rng(seed)
    u = {k: (rng.permutation(n) + rng.random(n)) / n for k in RANGES}
    return [{k: float(lo * (hi / lo) ** u[k][i]) for k, (lo, hi) in RANGES.items()} for i in range(n)]


def packs_and_box(p: dict[str, float], minutes: float | None = None, melted: float | None = None, **box) -> ColdBox:
    """One plausible carrier, with packs conditioned for a time or until a fraction has melted.

    Further arguments go to the box: ``jacket=0.15`` puts 150 g of water between the packs and the vials, at the
    temperature of the room unless ``jacket_start`` says otherwise.
    """
    ice = IcePacks.frozen(-p["freezer"])
    table = {"room": p["room"], "film": p["film"], "exposed": p["exposed"]}
    if melted is not None:
        minutes = ice.minutes_to(melted, **table)
    ice = ice.conditioned(minutes or 0.0, **table)
    keys = ("wall", "pack_air", "vial_air", "touching", "contact", "pack_jacket")
    return ColdBox(packs=ice, **{**{k: p[k] for k in keys}, "jacket_start": p["room"], **box})


def coldest_vials(cases, vaccine: Vaccine, hours: float = 10.0, **kw) -> np.ndarray:
    """Lowest temperature of any vial in each plausible carrier."""
    return np.array([carry(packs_and_box(p, **kw), vaccine, hours, sample=0.02).coldest for p in cases])
