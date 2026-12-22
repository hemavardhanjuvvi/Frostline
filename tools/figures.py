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
a.set(
    title="One carrier, one hot day",
    xlabel="hours since the lid closed",
    ylabel="vial temperature (°C)",
    ylim=(-10, 14),
)
a.legend(loc="upper right")
risk = 100 * (d["cold"] < -0.5).mean(axis=1)
b.plot(d["minutes"], risk, marker="o", ms=5, label="carriers with vials below -0.5 °C")
t = np.linspace(0, 70, 200)
b.plot(t, [100 * np.mean(d["to_zero"] > x) for x in t], label="packs still colder than 0 °C")
b.set(
    title="300 plausible carriers",
    xlabel="minutes the packs stood out",
    ylabel="share of carriers (%)",
    ylim=(0, 103),
    xlim=(0, 70),
)
b.legend(loc="upper right")
fig.savefig(root / "docs/last_mile.png")

d = np.load(root / "docs/water_jacket.npz")
fig, (a, b) = plt.subplots(1, 2, figsize=(9.8, 3.6), layout="constrained", sharey=True)
for ax, key, x in ((a, "foam", 100 * (1 - d["foam_levels"])), (b, "water", 1000 * d["water_levels"])):
    cold, warm = d[key][:, :, 0] < -0.5, d[key][:, :, 1] > 10
    ax.plot(x, 100 * cold.mean(axis=1), marker="o", ms=5, label="vials below -0.5 °C")
    ax.plot(x, 100 * warm.mean(axis=1), marker="s", ms=5, ls=(0, (5, 2)), label="vials above 10 °C")
    ax.plot(x, 100 * (~cold & ~warm).mean(axis=1), marker="D", ms=5, color="#2a7f5e", label="neither")
a.set(title="Insulate the vials from the ice", xlabel="heat flow blocked (%)", ylabel="share of 300 carriers (%)", ylim=(-3, 103))
b.set(title="Put water in between", xlabel="water in the jacket (g)")
a.legend(loc=(0.02, 0.22))
fig.savefig(root / "docs/water_jacket.png")
