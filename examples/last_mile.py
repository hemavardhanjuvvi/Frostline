# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""A day's outreach session, carried on a motorcycle, and what reaches the children.

    python examples/last_mile.py

Writes docs/last_mile.npz for tools/figures.py.
"""

from pathlib import Path

import numpy as np

from himank import DTP, HEPATITIS_B, MEASLES, ColdBox, carry, condition_packs, indian_day

# Leave at 07:00, ride two hours, hold a session where the box is opened every ten minutes,
# ride back. The ambient day peaks at 15:00.
AMBIENT = indian_day(mean=32, swing=8, peak_hour=15)
SESSION = tuple((2.0 + k / 6, 45) for k in range(36))  # 45 s per opening, six an hour


def box(pack_start: float, pack_kg: float = 2.4, **kw) -> ColdBox:
    return ColdBox(litres=8, wall_watts_per_kelvin=0.35, pack_kg=pack_kg, pack_start=pack_start,
                   vial_kg=0.6, opened=SESSION, **kw)  # fmt: skip


def day(hour: float):
    return AMBIENT(hour + 7.0)


if __name__ == "__main__":
    out, hours = {}, 10.0
    for name, b in {
        "packs straight from the freezer": box(-20.0),
        "packs conditioned for 25 minutes": condition_packs(box(-20.0), 25),
        "no ice at all": ColdBox(litres=8, wall_watts_per_kelvin=0.35, pack_kg=0, vial_kg=0.6, opened=SESSION),
    }.items():
        print(f"\n== {name}")
        for vaccine in (HEPATITIS_B, DTP, MEASLES):
            j = carry(b, vaccine, hours, ambient=day, start=5.0)
            print("  " + j.summary())
            out[f"{name}|{vaccine.name}"] = np.stack([j.hours, j.vial, j.ambient, j.monitor, j.potency_lost])

    # How long must the packs sit out before the vials stay above freezing? It depends on how
    # much frozen mass is in the box, so sweep both.
    minutes = np.arange(0, 46, 2.5)
    masses = np.array([1.2, 1.8, 2.4, 3.0, 3.6])
    floor = np.array([[carry(condition_packs(box(-20.0, pack_kg=m), float(w)), HEPATITIS_B, hours,
                             ambient=day, start=5.0).vial.min() for w in minutes] for m in masses])  # fmt: skip
    out |= {"minutes": minutes, "masses": masses, "floor": floor, "freezing": HEPATITIS_B.freezing_point}
    print("\nminutes of conditioning needed to keep the vials above freezing:")
    for m, row in zip(masses, floor):
        safe = minutes[np.argmax(row > HEPATITIS_B.freezing_point)] if (row > HEPATITIS_B.freezing_point).any() else None
        print(f"  {m:.1f} kg of ice: {safe if safe is not None else 'more than %g' % minutes[-1]:>4} min"
              f"   (unconditioned the vials reach {row[0]:.1f} degC)")  # fmt: skip
    np.savez_compressed(Path(__file__).parent.parent / "docs/last_mile.npz", **out)
