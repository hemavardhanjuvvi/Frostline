# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Is there a safe number of minutes to leave ice packs out? Ask every plausible carrier.

    python examples/last_mile.py          # about a minute

A ten-hour outreach day at up to 40 degC. Writes docs/last_mile.npz for tools/figures.py.
"""

from pathlib import Path

import numpy as np

from frostline import ColdBox, IcePacks, Vaccine, carry, coldest_vials, draw

SHOT = Vaccine("freeze-sensitive, VVM30")
MINUTES = np.arange(0, 41, 5)

if __name__ == "__main__":
    cases = draw(300)
    to_zero, to_slush = (
        np.array([IcePacks.frozen(-c["freezer"]).minutes_to(m, c["room"], c["film"], c["exposed"]) for c in cases])
        for m in (0.0, 0.05)
    )
    for name, x in (("reach 0 degC", to_zero), ("5 % melted", to_slush)):
        print(f"packs {name}: {x.min():.0f} to {x.max():.0f} min, half of them by {np.median(x):.0f} min")
    cold = np.array([coldest_vials(cases, SHOT, minutes=float(m)) for m in MINUTES])
    slush = coldest_vials(cases, SHOT, melted=0.05)
    for m, c in zip(MINUTES, cold):
        print(f"{m:3d} min on the table: vials below -0.5 degC in {100 * np.mean(c < -0.5):5.1f} % of carriers")
    print(f"until the ice is loose: {100 * np.mean(slush < -0.5):5.1f} %, coldest vial {slush.min():.1f} degC")
    one = {k: carry(ColdBox(packs=p), SHOT, 10) for k, p in {
        "frozen": IcePacks.frozen(-20), "loose": IcePacks.frozen(-20).conditioned(60, 25), "none": None}.items()}  # fmt: skip
    print("vial monitor used on the day the vials froze:", f"{100 * one['frozen'].monitor[-1]:.2f} %")
    np.savez_compressed(Path(__file__).parent.parent / "docs/last_mile.npz", minutes=MINUTES, cold=cold, slush=slush,
                        to_zero=to_zero, to_slush=to_slush, hours=one["frozen"].hours,
                        **{f"{k}_{w}": getattr(j, w) for k, j in one.items() for w in ("edge", "middle", "ambient")})  # fmt: skip
