# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Draw docs/last_mile.png from the npz that examples/last_mile.py writes."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).parent.parent
plt.style.use(root / "tools/style.mplstyle")
d = np.load(root / "docs/last_mile.npz")
fig, (a, b) = plt.subplots(1, 2, figsize=(9.8, 3.6), layout="constrained")
a.plot(d["hours"], d["frozen_edge"], label="vials against packs from the freezer")
a.plot(d["hours"], d["frozen_middle"], label="vials in the middle, same box")
a.plot(d["hours"], d["loose_edge"], label="vials against packs with loose ice")
a.axhline(-0.5, color="#191919", lw=1, ls=(0, (4, 3)))
a.annotate("WHO limit, -0.5 °C", (9.9, -0.5), xytext=(0, -12), textcoords="offset points", ha="right", fontsize=8.5, color="#666666")  # fmt: skip
a.set(title="One carrier, one hot day", xlabel="hours since the lid closed", ylabel="vial temperature (°C)", ylim=(-10, 14))
a.legend(loc="upper right")
risk = 100 * (d["cold"] < -0.5).mean(axis=1)
b.plot(d["minutes"], risk, marker="o", ms=5, label="carriers with vials below -0.5 °C")
t = np.linspace(0, 70, 200)
b.plot(t, [100 * np.mean(d["to_zero"] > x) for x in t], label="packs still colder than 0 °C")
b.set(title="300 plausible carriers", xlabel="minutes the packs stood out", ylabel="share of carriers (%)", ylim=(0, 103), xlim=(0, 70))
b.legend(loc="upper right")
fig.savefig(root / "docs/last_mile.png")
