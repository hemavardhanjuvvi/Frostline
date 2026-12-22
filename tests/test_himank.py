# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
import dataclasses

import numpy as np
import pytest

from himank import VVM_SPEC, Arrhenius, ColdBox, Vaccine, carry, condition_packs, indian_day, vvm
from himank.box import HEPATITIS_B, ICE_LATENT, MEASLES, WATER_CP

STEADY = Vaccine("test", Arrhenius.from_two_points(37, 10, 20, 100), "VVM30")


def flat(t):
    return 30.0


# -- kinetics ------------------------------------------------------------------------------


@pytest.mark.parametrize("kind", list(VVM_SPEC))
def test_monitor_reproduces_the_who_table(kind):
    d37, t2, d2 = VVM_SPEC[kind]
    a = vvm(kind)
    assert a.days_to_complete(37) == pytest.approx(d37)
    assert a.days_to_complete(t2) == pytest.approx(d2)


def test_who_table_is_consistent_with_one_activation_energy():
    """The +5 degC column is not used in the fit, so it is a real check on the table.

    VVM30, VVM14 and VVM7 all imply 119 kJ/mol, and each clears its stated +5 degC life.
    """
    years = {"VVM30": 4, "VVM14": 3, "VVM7": 2}
    energies = []
    for kind, need in years.items():
        a = vvm(kind)
        energies.append(a.activation_energy)
        assert a.days_to_complete(5) / 365.25 > need
    assert np.std(energies) / np.mean(energies) < 0.001
    assert np.mean(energies) == pytest.approx(119_000, rel=0.01)
    # A VVM2 sits on a different chemistry and is fitted to +5 degC, not +25.
    assert vvm("VVM2").activation_energy == pytest.approx(106_000, rel=0.01)


def test_rate_is_arrhenius():
    a = Arrhenius(100_000, 0.5)
    assert a.rate(37) == pytest.approx(0.5)
    assert np.log(a.rate(np.array([0, 20, 40]))) == pytest.approx(
        np.polyval(np.polyfit(1 / (np.array([0, 20, 40]) + 273.15), np.log(a.rate(np.array([0, 20, 40]))), 1),
                   1 / (np.array([0, 20, 40]) + 273.15)))  # fmt: skip
    assert a.q10 > 1
    with pytest.raises(ValueError):
        Arrhenius.from_two_points(25, 1, 25, 2)
    with pytest.raises(ValueError):
        vvm("VVM99")


# -- heat flow -----------------------------------------------------------------------------


def test_an_empty_box_relaxes_exponentially():
    """With no ice, the box is a single capacitance: T approaches ambient as exp(-UA t / C)."""
    box = ColdBox(litres=20, pack_kg=0, vial_kg=2.0, wall_watts_per_kelvin=0.5, vial_coupling=0.8)
    j = carry(box, STEADY, 20, ambient=flat, start=5.0)
    tau = box.vial_kg * WATER_CP / box.effective_conductance / 3600
    assert j.vial == pytest.approx(30 - 25 * np.exp(-j.hours / tau), abs=0.05)


def test_ice_lasts_as_long_as_the_heat_leak_allows():
    """Melting is paced by the leak: 0 degC inside, so the heat in is UA (ambient - 0)."""
    box = ColdBox(litres=20, pack_kg=1.0, pack_start=0.0, vial_kg=0.05, wall_watts_per_kelvin=0.5)
    j = carry(box, STEADY, 80, ambient=flat, start=0.0)
    # At steady state the vials sit at the air temperature and pass no heat, so all the leak
    # reaches the ice through the wall and the pack coupling in series.
    want = 1.0 * ICE_LATENT / (box.pack_conductance * 30) / 3600
    assert j.ice_ran_out == pytest.approx(want, rel=0.02)
    assert j.pack[j.hours < want * 0.9] == pytest.approx(0, abs=0.01)


def test_energy_is_conserved():
    box = ColdBox(pack_kg=2.0, pack_start=-15.0)
    j = carry(box, STEADY, 40, ambient=indian_day())
    leaked = np.trapezoid(box.wall_watts_per_kelvin * (j.ambient - j.air), j.hours * 3600)
    sensible = box.vial_kg * WATER_CP * (j.vial[-1] - j.vial[0])
    into_pack = j.pack_enthalpy[-1] - j.pack_enthalpy[0]
    assert leaked == pytest.approx(sensible + into_pack, rel=2e-3)
    assert j.pack_enthalpy[0] == pytest.approx(-box.pack_kg * 2050 * 15)


def test_ice_cannot_cool_below_zero_or_warm_while_melting():
    j = carry(ColdBox(pack_start=-20), STEADY, 60)
    melting = (j.ice_fraction > 0.02) & (j.ice_fraction < 0.98)
    assert j.pack[melting] == pytest.approx(0, abs=0.01)
    assert (np.diff(j.ice_fraction) <= 1e-9).all()  # never refreezes on a warm day


def test_opening_the_lid_warms_the_box():
    box = ColdBox(pack_kg=0, vial_kg=1.0)
    shut = carry(box, STEADY, 5, ambient=flat, start=5.0)
    lid = dataclasses.replace(box, opened=tuple((h, 300) for h in (1, 2, 3, 4)))
    opened = carry(lid, STEADY, 5, ambient=flat, start=5.0)
    assert opened.vial[-1] > shut.vial[-1] + 1
    assert opened.air.max() > shut.air.max() + 5


# -- what comes out ------------------------------------------------------------------------


def test_monitor_matches_a_flat_hold():
    """Held at one temperature, the monitor must advance at exactly its rated rate."""
    for celsius in (10.0, 30.0, 37.0):
        # Ambient, air and vials all at one temperature: nothing moves but the chemistry.
        box = ColdBox(pack_kg=0, vial_kg=0.2, litres=1)
        j = carry(box, HEPATITIS_B, 48, ambient=lambda t, c=celsius: c, start=celsius)
        assert j.vial == pytest.approx(celsius)
        assert j.monitor[-1] == pytest.approx(2 / vvm("VVM30").days_to_complete(celsius), rel=1e-3)


def test_potency_loss_is_first_order():
    box = ColdBox(pack_kg=0, vial_kg=0.2, litres=1)
    j = carry(box, MEASLES, 24, ambient=lambda t: 37.0, start=37.0)
    assert j.potency_lost[-1] == pytest.approx(1 - np.exp(-1 / MEASLES.potency.days_to_complete(37)), rel=1e-3)


def test_monitor_carries_over_between_trips():
    box = ColdBox(pack_kg=0, vial_kg=0.2, litres=1)
    kw = dict(ambient=lambda t: 30.0, start=30.0)
    a = carry(box, HEPATITIS_B, 24, **kw)
    b = carry(box, HEPATITIS_B, 24, monitor_used=a.monitor[-1], **kw)
    whole = carry(box, HEPATITIS_B, 48, **kw)
    assert b.monitor[-1] == pytest.approx(whole.monitor[-1], rel=1e-6)


def test_frozen_packs_ruin_a_freeze_sensitive_vaccine_and_conditioning_saves_it():
    """The failure WHO warns about: ice straight from the freezer takes the vials below zero."""
    box = ColdBox(pack_start=-20)
    cold = carry(box, HEPATITIS_B, 30)
    assert cold.vial.min() < HEPATITIS_B.freezing_point
    assert cold.froze is not None and cold.verdict == "discard: frozen"
    warm = carry(condition_packs(box, 20), HEPATITIS_B, 30)
    assert warm.vial.min() > HEPATITIS_B.freezing_point
    assert warm.froze is None and warm.verdict == "use"
    # The same trip is harmless for a vaccine that tolerates freezing.
    assert carry(box, MEASLES, 30).verdict == "use"


def test_a_long_hot_trip_ends_the_monitor():
    box = ColdBox(pack_kg=0.2, pack_start=0, wall_watts_per_kelvin=1.5)
    j = carry(box, MEASLES, 72, ambient=indian_day(mean=36))
    assert j.monitor[-1] >= 1 and j.verdict == "discard: monitor at end point"
    assert "discard" in j.summary()


def test_conditioning_cannot_go_past_zero():
    assert condition_packs(ColdBox(pack_start=-20), 600).pack_start == 0.0


def test_the_integrator_has_converged():
    a = carry(ColdBox(), HEPATITIS_B, 30, max_step=0.05)
    b = carry(ColdBox(), HEPATITIS_B, 30, max_step=0.0125)
    assert a.vial == pytest.approx(b.vial[::4], abs=0.02)
    assert a.monitor[-1] == pytest.approx(b.monitor[-1], rel=1e-3)
    assert a.ice_fraction == pytest.approx(b.ice_fraction[::4], abs=2e-3)


def test_a_box_must_hold_vaccine():
    for bad in (dict(vial_kg=0), dict(wall_watts_per_kelvin=0), dict(pack_kg=-1)):
        with pytest.raises(ValueError):
            ColdBox(**bad)
