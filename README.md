# Himank

[![Tests](https://github.com/hemu171/Himank/actions/workflows/test.yml/badge.svg)](https://github.com/hemu171/Himank/actions/workflows/test.yml) ![Licence: PolyForm Noncommercial 1.0.0](https://img.shields.io/badge/licence-PolyForm%20Noncommercial%201.0.0-blue)

**What the journey does to a vial of vaccine: the heat, the ice, the indicator on the label.**

A vaccine carrier is a box, some frozen water and a day on a motorcycle. Two things can ruin what is inside: too much heat, which the little indicator on each vial is designed to catch, and freezing, which it is not. Freezing is the one that gets missed. A liquid vaccine with an aluminium adjuvant is destroyed the first time it goes below zero, the vial looks completely normal afterwards, and surveys keep finding that a large share of vials have been frozen somewhere in the chain — most often by the ice packs meant to protect them.

Himank puts both on the same timeline: a heat-flow model of the box, Arrhenius kinetics for the indicator and for the vaccine, and a record of every minute the vial spent below freezing.

![A day's outreach session, and how long ice packs must be conditioned](docs/last_mile.png)

## What it says about a day in the field

An 8-litre carrier, a session where the lid opens every ten minutes, 07:00 to 17:00, on a day that reaches 40 °C:

- **Ice straight from the freezer takes the vials to −2 °C within two hours.** Hepatitis B and DTP are finished, and nothing about the vial would tell you. The indicator reads almost unused, because it only measures heat.
- **Leaving the packs out until they begin to sweat fixes it, and the time needed scales with how much ice you are carrying:** about 3 minutes for 1.8 kg, 8 minutes for 3.6 kg. Under 1.2 kg the box never gets cold enough to freeze anything. That is a number a supervisor can act on.
- **Going without ice is not the safe alternative.** The vials track the day and reach 37 °C, and reconstituted measles loses 9 % of its potency and 9 % of its indicator in a single session.

## Use it

```sh
pip install git+https://github.com/hemu171/Himank
```

```python
from himank import ColdBox, HEPATITIS_B, carry, condition_packs, indian_day

box = ColdBox(litres=8, wall_watts_per_kelvin=0.35, pack_kg=2.4, pack_start=-20,
              vial_kg=0.6, opened=tuple((2 + k / 6, 45) for k in range(36)))
trip = carry(box, HEPATITIS_B, hours=10, ambient=indian_day(mean=32, swing=8))
print(trip.summary())
# Hepatitis B: discard: frozen. Peak vial 5.7 degC, minimum -1.8 degC, monitor 0 % used...

print(carry(condition_packs(box, 25), HEPATITIS_B, 10, ambient=indian_day()).verdict)   # use
```

`trip` carries the whole history: `hours`, `vial`, `air`, `pack`, `ice_fraction`, `monitor`, `potency_lost`, plus `froze`, `ice_ran_out` and `verdict`. Ambient is any function of hours, so you can feed it a logger's readings.

The indicator on its own:

```python
from himank import vvm
m = vvm("VVM30")
print(m.days_to_complete(37), m.days_to_complete(25), m.q10)   # 30.0, 193.0, 4.8
```

## Where the numbers come from

- **The vial monitors** are fitted to the WHO PQS performance specification E006/IN05.4, table 1a, which gives the days each type may take to reach its end point at two temperatures. The fit uses both, and the fitted rate is then checked against the third figure in the table — the life at +5 °C — which it was not given.
- **That check passes, and it says something.** VVM30, VVM14 and VVM7 all come out at 119 kJ/mol, within 0.1 % of each other, so WHO's four categories are one chemistry run at four speeds. The fitted rates clear the +5 °C lives the table requires, with years to spare. VVM2 sits apart at 106 kJ/mol, as a different formulation should.
- **Potency kinetics are illustrative.** The vaccines here carry plausible Arrhenius constants, not values from a manufacturer's stability file. Put your own in; the structure is the point.
- **Ice** uses the real latent heat and specific heats of water. The box is a heat leak, an ice node with a phase change, and the vials; the air is treated as massless, which it nearly is at 24 J/K against 5000 for the vials.

## What the tests check

| Check | Agreement |
|---|---|
| Monitor rates against the WHO table, both fitted points, all four types | exact |
| Fitted rates against the +5 °C lives in the table, which are not fitted | all clear, 119 kJ/mol across three types |
| An ice-free box against the exact exponential relaxation | 0.05 °C |
| Ice melting time against the leak through wall and pack coupling in series | 2 % |
| Heat in through the walls against heat into the ice and the vials | 0.2 % |
| Indicator advance over a flat hold against its rated rate, at 10, 30 and 37 °C | 0.1 % |
| A trip split in two against the same trip in one go | 10⁻⁶ |
| The result against halving the time step | 0.02 °C |

## Limits

- **One box, one temperature.** The vials are a single lump, so this cannot tell you that the vial against the ice pack froze while the one in the middle did not — which is how it usually happens in the field. For that you need a spatial model, and the freezing numbers here are the average vial, not the worst.
- The wall conductance, pack coupling and the rule that conditioning gains about 1 K per minute are reasonable figures, not measurements of any particular carrier. Measure yours: run the box with a logger and fit `wall_watts_per_kelvin` to the warm-up.
- Freezing is treated as a threshold crossing. Real damage depends on how far below zero, for how long, and on supercooling, which can delay freezing well past 0 °C.
- Potency loss is one first-order reaction. Real vaccines lose potency by several routes at once, and lyophilised ones behave differently from liquid.
- Nothing here is a substitute for a validated temperature monitor on a real shipment.

## Licence

[PolyForm Noncommercial 1.0.0](LICENSE): free for research, teaching and personal use. See [COMMERCIAL.md](COMMERCIAL.md) for company use.
