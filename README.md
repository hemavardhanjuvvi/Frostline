# Frostline

[![Tests](https://github.com/hemavardhanjuvvi/Frostline/actions/workflows/test.yml/badge.svg)](https://github.com/hemavardhanjuvvi/Frostline/actions/workflows/test.yml) ![Licence: PolyForm Noncommercial 1.0.0](https://img.shields.io/badge/licence-PolyForm%20Noncommercial%201.0.0-blue)

**A vaccine carrier on a hot day: heat, melting ice, and vials that can freeze next to it.**

> **This is a research model, not guidance.** For real vaccine, follow your programme's procedure and WHO's. Version 0.1 of this README gave conditioning times of 3 to 8 minutes. They came from a warming rate I had assumed, they were far too short, and they are withdrawn.

**Try it live: [hemavardhanjuvvi.github.io/Frostline](https://hemavardhanjuvvi.github.io/Frostline/).** Move a slider and 300 different carriers are worked out again in your browser.

Carriers are kept cold with frozen water packs. Many vaccines are ruined by freezing, and a pack straight from the freezer is at about −20 °C. So packs are first *conditioned*: left out until the ice inside is at 0 °C and moves when the pack is shaken.

How long does that take, and what happens if it is cut short? The answer depends on heat-transfer coefficients that nobody knows for a given box. Frostline does not pick values for them. It tries every plausible combination and reports what survives.

![Left: vials against frozen packs fall below the limit within minutes. Right: share of carriers at risk against conditioning time](docs/last_mile.png)

## What survives

300 carriers, with nine unknowns drawn from wide ranges, on a ten-hour day that reaches 40 °C:

- **No number of minutes is right.** The packs reach 0 °C after anything from 10 to 64 minutes, depending on the room, the freezer and how the packs are laid out. PATH found the same kind of spread by experiment: [up to 39 minutes](https://www.path.org/our-impact/resources/study-separation-distance-during-ice-pack-conditioning/) from arrangement alone.
- **Packs straight from the freezer are a danger in most boxes.** Vials fall below −0.5 °C in 87 % of them.
- **The shake test works, and does not depend on any of the unknowns.** A pack holding both ice and water is at 0 °C. On a warm day nothing in the box can get colder than its coldest part. The risk was zero in all 300.
- **The vials against the ice freeze while those in the middle do not.** In the example on the left they differ by 6 °C. A thermometer in the middle of the box would miss it.
- **The vial monitor does not show it.** It is a heat indicator, and on the day the vials froze it used up 0.01 % of its life.

Do not read a safe time off the right-hand plot. Its shape depends on ranges I chose by judgement. The two endpoints do not: ice below 0 °C is a hazard, and ice at 0 °C is not.

## Use it

```sh
pip install git+https://github.com/hemavardhanjuvvi/Frostline
```

```python
from frostline import ColdBox, IcePacks, Vaccine, carry, indian_day

packs = IcePacks.frozen(-20, count=4, kg=0.4)
print(packs.minutes_to(melted=0.05, room=25, film=9, exposed=0.7))   # minutes until the ice is loose

vaccine = Vaccine("mine", monitor="VVM30", freeze_sensitive=True)
trip = carry(ColdBox(packs=packs), vaccine, hours=10, ambient=indian_day(mean=32, swing=8))
print(trip.coldest, trip.froze_at, trip.concerns)
```

`trip` holds the full history: `hours`, `air`, `middle`, `edge`, `ice`, `monitor`. The outside temperature is any function of hours, so a logger's readings will do.

To replace my ranges with your box, log its warm-up once and fit `wall`, `pack_air`, `vial_air` and `contact`. `frostline.draw` and `frostline.coldest_vials` run the survey above.

## How it works

- **Packs on a table** warm by convection and radiation, then melt at 0 °C. Each pack has one temperature. Its Biot number is below 0.1, so that is a fair approximation.
- **The box** is a network: outside air, inside air, ice, vials in the middle, and vials against the ice. The inside air weighs a few grams and is taken to be in balance at every moment. Lid openings start and end exactly on time.
- **The vial monitor** follows Arrhenius kinetics fitted to the slowest reaction that WHO allows for each type ([PQS E006/IN05.4](https://extranet.who.int/prequal/sites/default/files/document_files/WHO_PQS_E006_IN05.4.pdf), table 1a). VVM30, VVM14 and VVM7 all give 119 kJ/mol, because the table keeps the same ratio between 25 and 37 °C for all three.
- **Potency loss** is calculated only if you supply the vaccine's own stability data. The package contains none.

## What the tests check

| Check | Agreement |
|---|---|
| Conditioning against a brute-force integration, frozen through melting | 0.02 % of the latent heat |
| Warming without ice against the exact exponential | 0.001 °C |
| Ice life against the heat leak through the wall and pack resistances | 1 % |
| Energy balance in random boxes with the lid opening and closing | 0.2 % |
| Monitor against both fitted points of the WHO table, all four types | exact |
| Monitor against the table's minimum life at +5 °C, not fitted | clears the minimum |
| Ice at 0 °C never freezes a vial, in random boxes | holds |
| The browser demo against the Python model, 85 random carriers | 0.03 °C |

## Limits

- The ranges in `frostline/survey.py` are engineering judgement. A percentage such as 87 % describes those ranges, not the carriers in use.
- Passing −0.5 °C means a vial is *at risk*. Vaccine can supercool and stay liquid below that. The limit is the one WHO applies when testing refrigerators.
- There are two groups of vials. A real box has a full temperature field, and cartons, foam pads and dead air that change the contact with the ice.
- The day is warm throughout. In a cold climate the surroundings can freeze vaccine without any ice.

## Licence

[PolyForm Noncommercial 1.0.0](LICENSE): free for research, teaching and personal use. See [COMMERCIAL.md](COMMERCIAL.md) for company use.
