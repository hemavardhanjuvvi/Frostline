# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
import dataclasses

import numpy as np
import pytest

from frostline import (
    RANGES,
    VVM_SPEC,
    Arrhenius,
    ColdBox,
    IcePacks,
    Vaccine,
    carry,
    coldest_vials,
    draw,
    indian_day,
    packs_and_box,  # fmt: skip
    safe_jacket,
    vvm,
)
from frostline.packs import ICE_CP, LATENT, WATER_CP

SHOT = Vaccine("freeze-sensitive")


def always(c):
    return lambda t: c


# -- the vial monitor ------------------------------------------------------------------------


@pytest.mark.parametrize("kind", list(VVM_SPEC))
def test_monitor_reproduces_the_who_table(kind):
    d37, t2, d2 = VVM_SPEC[kind]
    assert vvm(kind).days_to_complete(37) == pytest.approx(d37)
    assert vvm(kind).days_to_complete(t2) == pytest.approx(d2)


def test_monitor_respects_the_lower_bounds_at_5_degrees():
    """The table also asks for at least 4, 3 and 2 years at +5 degC. Those were not fitted."""
    for kind, years in {"VVM30": 4, "VVM14": 3, "VVM7": 2}.items():
        assert vvm(kind).days_to_complete(5) > 365.25 * years


def test_arrhenius_slope():
    a = Arrhenius(90_000, 0.5)
    t = np.array([5.0, 40.0]) + 273.15
    slope = np.diff(np.log(a.rate(t - 273.15))) / np.diff(1 / t)
    assert -slope[0] * 8.314462618 == pytest.approx(90_000)
    with pytest.raises(ValueError):
        Arrhenius.from_two_points(25, 1, 25, 2)
    with pytest.raises(ValueError):
        vvm("VVM99")


# -- ice packs on a table --------------------------------------------------------------------


def test_conditioning_matches_a_brute_force_integration():
    p, room, film, exposed = IcePacks.frozen(-22), 28.0, 9.0, 0.7
    h, dt = p.enthalpy, 0.05
    for k in range(int(70 * 60 / dt)):
        if k % int(10 * 60 / dt) == 0:
            got = p.conditioned(k * dt / 60, room, film, exposed)
            assert got.enthalpy == pytest.approx(h, abs=2e-4 * p.mass * LATENT)
        h += dt * film * exposed * p.area * (room - p.temperature(h))


def test_time_to_melt_is_consistent_with_conditioning():
    p = IcePacks.frozen(-18)
    for melted in (0.0, 0.02, 0.3):
        q = p.conditioned(p.minutes_to(melted, 25), 25)
        assert q.melted == pytest.approx(melted, abs=1e-9) and q.temperature() == pytest.approx(0, abs=1e-9)
    half = p.conditioned(10, 25)
    assert half.conditioned(half.minutes_to(0.02, 25), 25).melted == pytest.approx(0.02)
    assert p.minutes_to(0, 0) == np.inf


def test_one_temperature_per_pack_is_a_fair_approximation():
    assert IcePacks().biot(RANGES["film"][1]) < 0.1
    with pytest.raises(ValueError):
        IcePacks.frozen(3)


def test_spread_between_arrangements_is_of_the_size_path_measured():
    """PATH timed packs from -25 degC in rooms at 20 to 23 degC and found that arrangement alone
    moves the conditioning time by up to 39 minutes. The model's range should be comparable."""
    p = IcePacks.frozen(-25)
    slow, fast = (p.minutes_to(0.02, 21.5, film=9, exposed=x) for x in RANGES["exposed"])
    assert 15 < slow - fast < 60


# -- the box ---------------------------------------------------------------------------------


def test_warming_without_ice_is_exponential():
    # With equal coupling per kilogram both groups of vials move together: one capacity, two
    # resistances in series.
    box = ColdBox(packs=None, wall=0.5, vial_kg=2.0, vial_air=0.8)
    j = carry(box, SHOT, 20, ambient=always(30))
    tau = 2.0 * WATER_CP * (1 / 0.5 + 1 / 0.8) / 3600
    assert j.middle == pytest.approx(30 - 25 * np.exp(-j.hours / tau), abs=1e-3)
    assert j.edge == pytest.approx(j.middle, abs=1e-6)


def test_ice_lasts_as_long_as_the_leak_allows():
    # Light vials settle at once, so the heat reaches the ice through a fixed network.
    box = ColdBox(packs=IcePacks(), wall=0.5, vial_kg=0.01, contact=0.0)
    j = carry(box, SHOT, 14, ambient=always(30), start=5)
    u = 1 / (1 / box.wall + 1 / box.pack_air)
    assert j.ice_gone_at == pytest.approx(box.packs.mass * LATENT / (u * 30) / 3600, rel=0.01)


@pytest.mark.parametrize("seed", range(3))
def test_energy_is_conserved_with_the_lid_moving(seed):
    case = draw(5, seed)[seed]
    box = packs_and_box(case, minutes=5, openings=((1.0, 120), (3.3, 45), (3.31, 200)))
    j = carry(box, SHOT, 12, sample=0.005)
    lid = np.array([any(h <= t < h + s / 3600 for h, s in box.openings) for t in j.hours])
    leak = (box.wall + box.open_lid * lid) * (j.ambient - j.air)
    # Left-hand rule across lid movements, trapezoid elsewhere.
    dt = np.diff(j.hours) * 3600
    heat = np.sum(np.where(lid[1:] == lid[:-1], (leak[1:] + leak[:-1]) / 2, leak[:-1]) * dt)
    vials = WATER_CP * box.vial_kg * ((1 - box.touching) * (j.middle[-1] - 5) + box.touching * (j.edge[-1] - 5))
    assert heat == pytest.approx(vials + j.ice_heat[-1] - j.ice_heat[0], rel=2e-3)


def test_short_openings_are_not_stepped_over():
    box = ColdBox(packs=None, openings=tuple((h, 20) for h in range(1, 5)))
    shut = carry(dataclasses.replace(box, openings=()), SHOT, 5, ambient=always(40))
    opened = carry(box, SHOT, 5, ambient=always(40))
    # Eighty seconds in all: a small effect, but a fixed-step integrator would miss it altogether.
    assert 0.03 < opened.middle[-1] - shut.middle[-1] < 0.3


def test_vials_never_leave_the_range_of_their_surroundings():
    for case in draw(20, 3):
        j = carry(packs_and_box(case, minutes=8), SHOT, 10)
        low = min(j.ice_heat[0] / (1.6 * ICE_CP), 5)
        for x in (j.middle, j.edge, j.air):
            assert x.min() >= low - 1e-6 and x.max() <= max(j.ambient.max(), 5) + 1e-6


def test_result_does_not_depend_on_the_sampling():
    box = ColdBox(openings=((2.0, 45),))
    a, b = carry(box, SHOT, 10, sample=0.1), carry(box, SHOT, 10, sample=0.01)
    assert a.edge[-1] == pytest.approx(b.edge[-1], abs=1e-3)
    assert a.coldest == pytest.approx(b.coldest, abs=0.02)


# -- what it means ---------------------------------------------------------------------------


def test_ice_at_zero_cannot_freeze_anything():
    """The physics behind the shake test: once ice and water share a pack it is at 0 degC, and
    nothing in a warm-weather box can get colder than its coldest part."""
    assert coldest_vials(draw(60, 1), SHOT, melted=0.02).min() >= 0


def test_ice_from_the_freezer_is_a_danger_in_most_plausible_boxes():
    cold = coldest_vials(draw(60, 1), SHOT, minutes=0)
    assert 0.6 < np.mean(cold < SHOT.freezing_limit) < 1


def test_enough_water_between_ice_and_vials_makes_freezing_impossible():
    """safe_jacket is an energy balance, so it must hold in every box, conditioned or not."""
    for case in draw(40, 4):
        packs = IcePacks.frozen(-case["freezer"])
        box = packs_and_box(case, minutes=0, jacket=safe_jacket(packs, case["room"]))
        assert carry(box, SHOT, 10, sample=0.02).coldest >= 0
    assert safe_jacket(IcePacks.frozen(-25), 25) == pytest.approx(1.6 * 2050 * 25 / (333550 + 4186 * 25))
    assert safe_jacket(IcePacks.frozen(-20).conditioned(200, 25)) == 0


def test_water_jacket_conserves_energy():
    box = packs_and_box(draw(5, 6)[2], minutes=0, jacket=0.1)
    j = carry(box, SHOT, 12, sample=0.002)
    leak = box.wall * (j.ambient - j.air)
    heat = np.sum((leak[1:] + leak[:-1]) / 2 * np.diff(j.hours)) * 3600
    vials = WATER_CP * box.vial_kg * ((1 - box.touching) * (j.middle[-1] - 5) + box.touching * (j.edge[-1] - 5))
    assert j.liner[-1] > 0  # all melted by the end, so its heat follows from its temperature
    water = 0.1 * WATER_CP * (j.liner[-1] - box.jacket_start)
    assert heat == pytest.approx(vials + water + j.ice_heat[-1] - j.ice_heat[0], rel=2e-3)


def test_a_huge_conductance_jacket_of_no_mass_is_no_jacket():
    case = draw(5, 7)[1]
    a = carry(packs_and_box(case, minutes=3), SHOT, 6, sample=0.005)
    b = carry(packs_and_box(case, minutes=3, jacket=1e-4, pack_jacket=1e4), SHOT, 6, sample=0.005)
    assert b.edge[-1] == pytest.approx(a.edge[-1], abs=0.05) and b.coldest == pytest.approx(a.coldest, abs=0.05)


def test_vials_against_the_ice_are_the_ones_at_risk():
    j = carry(ColdBox(), SHOT, 10)
    assert j.edge.min() < j.middle.min() - 1
    assert j.froze_at is not None and "against the ice" in j.concerns[0]
    assert carry(ColdBox(), dataclasses.replace(SHOT, freeze_sensitive=False), 10).concerns == []
    # The vial monitor is a heat indicator. It has nothing to say about this.
    assert j.monitor[-1] < 0.01


def test_monitor_and_potency_over_a_steady_hold():
    v = dataclasses.replace(SHOT, monitor="VVM2", potency=Arrhenius(90_000, 0.2))
    j = carry(ColdBox(packs=None), v, 24, ambient=always(37), start=37)
    assert j.monitor[-1] == pytest.approx(0.5, rel=1e-5)
    assert j.potency_lost[-1] == pytest.approx(1 - np.exp(-0.2), rel=1e-5)
    rest = carry(ColdBox(packs=None), v, 24, ambient=always(37), start=37, monitor_used=j.monitor[-1])
    assert rest.monitor[-1] == pytest.approx(1, rel=1e-5)
    assert carry(ColdBox(), SHOT, 1).potency_lost is None


def test_draw_covers_every_range_evenly():
    cases = draw(50, 2)
    for k, (lo, hi) in RANGES.items():
        x = np.sort([np.log(c[k] / lo) / np.log(hi / lo) for c in cases])
        assert (np.floor(x * 50) == np.arange(50)).all()


def test_day_peaks_when_it_should():
    day = indian_day(mean=30, swing=6, peak_hour=15, start=7)
    h = np.linspace(0, 24, 2401)
    assert h[np.argmax(day(h))] == pytest.approx(8, abs=0.02) and day(8.0) == pytest.approx(36)


def test_impossible_boxes_are_refused():
    for bad in (dict(wall=0), dict(vial_kg=0), dict(touching=1.0), dict(contact=-1)):
        with pytest.raises(ValueError):
            ColdBox(**bad)


def test_melted_packs_warm_towards_the_room():
    p = IcePacks.frozen(-20)
    full = p.mass * LATENT
    melted = dataclasses.replace(p, enthalpy=full + p.mass * WATER_CP * 5)
    assert melted.temperature() == pytest.approx(5)
    # Newton heating of water, from 5 degC.
    k = 9.0 * p.area / (p.mass * WATER_CP)
    assert melted.conditioned(10, 30).temperature() == pytest.approx(30 - 25 * np.exp(-600 * k))
    # One long wait equals many short ones, from frozen through melting to warm water.
    q = p
    for _ in range(200):
        q = q.conditioned(5, 30)
    assert q.temperature() == pytest.approx(p.conditioned(1000, 30).temperature()) and 20 < q.temperature() < 30
    assert melted.conditioned(0, 30) == melted


def test_a_water_jacket_counts_without_packs():
    vaccine, day = SHOT, lambda h: 40.0
    kw = dict(packs=None, jacket_start=5.0)
    plain, wet = (carry(ColdBox(jacket=m, **kw), vaccine, 8, day) for m in (0.0, 2.0))
    assert plain.liner is None and wet.warmest < plain.warmest - 3
    # With no wall to leak through, what the liner gains the vials lose.
    box = ColdBox(jacket=1.0, wall=1e-12, packs=None, jacket_start=20.0)
    j = carry(box, vaccine, 5, day)
    vials = box.vial_kg * WATER_CP * ((1 - box.touching) * (j.middle[-1] - 5) + box.touching * (j.edge[-1] - 5))
    assert vials == pytest.approx(WATER_CP * (20 - j.liner[-1]), rel=1e-4) and vials > 1000
