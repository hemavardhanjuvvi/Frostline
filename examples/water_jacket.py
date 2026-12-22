# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Can a carrier be made safe without asking anyone to condition the packs?

    python examples/water_jacket.py          # about a minute

Packs straight from the freezer, 300 plausible carriers, a ten-hour day at up to 40 degC. Two ways to protect the
vials: insulate them from the ice, or put a jacket of water in between. Writes docs/water_jacket.npz.
"""

from pathlib import Path

import numpy as np

from frostline import IcePacks, Vaccine, carry, draw, packs_and_box, safe_jacket

SHOT = Vaccine("freeze-sensitive, VVM30")
FOAM = np.array([1, 0.7, 0.5, 0.35, 0.2, 0.1, 0.05])  # what is left of the heat flow between vials and ice
WATER = np.array([0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.2])  # kg


def extremes(box) -> tuple[float, float, float]:
    j = carry(box, SHOT, 10, sample=0.02)
    return j.coldest, j.warmest, j.ice[-1]


if __name__ == "__main__":
    cases = draw(300)
    foam = np.array(
        [
            [extremes(packs_and_box({**c, "pack_air": c["pack_air"] * f, "contact": c["contact"] * f})) for c in cases]
            for f in FOAM
        ]
    )
    water = np.array([[extremes(packs_and_box(c, jacket=float(m))) for c in cases] for m in WATER])
    loose = np.array([[extremes(packs_and_box(c, melted=0.05)) for c in cases]])
    for name, levels, x in (
        ("heat flow left", FOAM, foam),
        ("water, kg", WATER, water),
        ("packs conditioned", [0], loose),
    ):
        for level, r in zip(levels, x):
            cold, warm = r[:, 0] < SHOT.freezing_limit, r[:, 1] > 10
            print(
                f"{name} {level:5g}: below -0.5 in {cold.mean():6.1%}, above 10 in {warm.mean():6.1%}, neither in {(~cold & ~warm).mean():6.1%}, ice left {r[:, 2].mean():.0%}"
            )
    print(
        f"enough whatever the coefficients, packs at -25 and water at 25 degC: {1000 * safe_jacket(IcePacks.frozen(-25), 25):.0f} g"
    )
    np.savez_compressed(
        Path(__file__).parent.parent / "docs/water_jacket.npz",
        foam_levels=FOAM,
        water_levels=WATER,
        foam=foam,
        water=water,
        loose=loose,
    )
