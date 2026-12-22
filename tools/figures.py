# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Draw docs/last_mile.png from the npz that examples/last_mile.py writes."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).parent.parent
sys.path.insert(0, str(root))
plt.style.use(root / "tools/style.mplstyle")
d = np.load(root / "docs/last_mile.npz")
freezing = float(d["freezing"])

fig, (a, b) = plt.subplots(1, 2, figsize=(9.8, 3.5), layout="constrained")
labels = {"packs straight from the freezer": "straight from the freezer",
          "packs conditioned for 25 minutes": "conditioned 25 min", "no ice at all": "no ice"}  # fmt: skip
for i, (key, label) in enumerate(labels.items()):
    t, vial, ambient, *_ = d[f"{key}|Hepatitis B"]
    a.plot(t, vial, label=label)
    if i == 0:
        a.plot(t, ambient, color="#191919", lw=1, ls=(0, (4, 3)), label="outside")
a.axhspan(-6, freezing, color="#257de0", alpha=0.10, lw=0)
a.annotate("vaccine ruined below here", (0.2, freezing), xytext=(0, -14), textcoords="offset points",
           fontsize=8.5, color="#666666")  # fmt: skip
a.set(title="A day's outreach, 07:00 to 17:00", xlabel="hours", ylabel="vial temperature (°C)", ylim=(-6, 46))
a.legend(loc="upper left", ncols=2)

# Five lines need five hues: the default cycle has three and would repeat them.
for m, row, colour in zip(d["masses"], d["floor"], ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]):
    b.plot(d["minutes"], row, marker="o", ms=3.5, color=colour, label=f"{m:.1f} kg")
b.axhline(freezing, color="#191919", lw=1, ls=(0, (4, 3)))
b.annotate("freezing", (44, freezing), xytext=(-4, 4), textcoords="offset points", ha="right",
           fontsize=8.5, color="#666666")  # fmt: skip
b.set(title="Leave the packs out before you load them", xlabel="minutes of conditioning",
      ylabel="coldest the vials get (°C)")  # fmt: skip
b.legend(loc="lower right", ncols=3, title="ice in the box", columnspacing=1.1)
fig.savefig(root / "docs/last_mile.png")
