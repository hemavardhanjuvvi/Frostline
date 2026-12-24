# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""The browser demo reimplements the model in JavaScript. Hold it to the Python one."""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from frostline import Vaccine, carry, coldest_vials, draw, indian_day
from frostline.packs import IcePacks
from frostline.survey import RANGES, packs_and_box

node = shutil.which("node")
pytestmark = pytest.mark.skipif(not node, reason="needs node")
DEMO = Path(__file__).parent.parent / "demo/carrier.js"


def js(code: str, **data):
    head = f"const H=require({json.dumps(str(DEMO))}),D={json.dumps(data)};"
    run = subprocess.run(
        [node, "-e", head + f"console.log(JSON.stringify((()=>{{{code}}})()))"],
        capture_output=True,
        text=True,
        check=True,
    )
    return json.loads(run.stdout)


def test_conditioning_is_identical():
    cases = draw(40, seed=3)
    got = js(
        "return D.c.map(p=>[H.minutesTo(0,p),H.minutesTo(.05,p),H.conditioned(12,p),H.conditioned(55,p),H.conditioned(3000,p)])", c=cases
    )
    for p, g in zip(cases, got):
        ice, kw = IcePacks.frozen(-p["freezer"]), {k: p[k] for k in ("room", "film", "exposed")}
        want = [
            ice.minutes_to(0, **kw),
            ice.minutes_to(0.05, **kw),
            ice.conditioned(12, **kw).enthalpy,
            ice.conditioned(55, **kw).enthalpy,
            ice.conditioned(3000, **kw).enthalpy,  # all melted, and warming
        ]
        assert g == pytest.approx(want, rel=1e-9)


def test_whole_journeys_agree():
    """Including lid openings, ice that runs out, and the vial monitor."""
    cases, openings = draw(25, seed=5), ((2.0, 60.0), (5.5, 300.0))
    got = js("return D.c.map(p=>{const r=H.carry(p,H.conditioned(20,p),24,H.day(34,8),D.o);"
             "return [r.coldest,r.middle.at(-1),r.edge.at(-1),r.heat.at(-1),r.monitor.at(-1)]})", c=cases, o=openings)  # fmt: skip
    vaccine = Vaccine("test", monitor="VVM30")
    for p, g in zip(cases, got):
        r = carry(packs_and_box(p, minutes=20, openings=openings), vaccine, 24, ambient=indian_day(34, 8), sample=0.02)
        assert g[:3] == pytest.approx([r.coldest, r.middle[-1], r.edge[-1]], abs=0.02)
        assert g[3] == pytest.approx(r.ice_heat[-1], abs=500) and g[4] == pytest.approx(r.monitor[-1], rel=2e-3)


def test_water_jacket_agrees():
    """The page solves the jacket exactly within each step; Python uses a stiff integrator."""
    cases = [{**p, "jacket": m} for p, m in zip(draw(40, seed=11), np.linspace(0.03, 0.4, 40))]
    got = js("return D.c.map(p=>{const r=H.carry(p,H.conditioned(0,p),10,H.day(32,8),[[3,60]],.01);return [H.carry(p,H.conditioned(0,p),10,H.day(32,8),[[3,60]],.04).coldest,r.middle.at(-1),r.edge.at(-1),r.heat.at(-1)]})", c=cases)  # fmt: skip
    for p, g in zip(cases, got):
        r = carry(
            packs_and_box(p, minutes=0, jacket=p["jacket"], openings=((3.0, 60.0),)),
            Vaccine("test"),
            10,
            ambient=indian_day(32, 8),
            sample=0.02,
        )
        assert g[:3] == pytest.approx([r.coldest, r.middle[-1], r.edge[-1]], abs=0.1)
        assert g[0] == pytest.approx(r.coldest, abs=0.04)
        assert g[3] == pytest.approx(r.ice_heat[-1], abs=1500)


def test_survey_gives_the_same_verdicts():
    cases = draw(60, seed=9)
    got = js("return D.c.map(p=>H.carry(p,H.conditioned(0,p),10,H.day(32,8)).coldest)", c=cases)
    assert got == pytest.approx(list(coldest_vials(cases, Vaccine("test"))), abs=0.03)
    ranges = js("return H.RANGES")
    assert {k: tuple(v) for k, v in ranges.items()} == {k: v for k, v in RANGES.items() if k in ranges}
    drawn = js("return H.carriers(200)")
    for k, (lo, hi) in ranges.items():
        x = np.array([p[k] for p in drawn])
        assert (
            lo <= x.min()
            and x.max() <= hi
            and np.median(np.log(x)) == pytest.approx(np.log(lo * hi) / 2, abs=0.02 * np.log(hi / lo))
        )
