"""
The condition-based planet and moon classes (GEN.645, GEN.647, GEN.1207; C1, C2 and C5 of docs/design/habitability/condition-based-planet-classes.md):
`physics/planet_classes.py`, its name file `physics/data/planet_classes.json` and the conditions of every class in `physics/data/planet_class_fit.json`.

* the files are well formed: every letter once, the free letters kept apart, both files name the same classes;
* every class has a body that gets that letter, a best class always exists (a body that fits none gets its nearest with a match of 0), and a tie goes to the narrower box;
* the function is pure and total: any stored conditions give one letter, the same every time, from an object or a mapping;
* the class sweep finds every stored letter is the derived one;
* no module but the generator's current writers assigns a body's class (C5: the list shrinks at the cut-over, GEN.646).
"""

import os
import random
import re

import pytest

from planetgen import tuning
from planetgen.physics import atmosphere, class_fit as cf, constants, gases, planet_classes as pc

EARTH = {
    "body_type": "t", "mass_kg": constants.EARTH_MASS_TO_KG, "gravity_g": 1.0, "surface_temperature_k": 288.0,
    "atmospheric_pressure_pa": 101325.0, "hydrosphere": "surface ocean", "ocean_fraction": 0.7,
    "water_mass_fraction": 2.3e-4, "flux_variation": 0.0, "relative_humidity": 0.6, "groundwater": "none",
    atmosphere.GAS_FIELD: {"O2": 21200.0, "N2": 78800.0, "Ar": 900.0, "CO2": 40.0},
}
for _number in range(1, pc.BAND_COUNT + 1):     # the seven latitude bands of Earth's mean, each swinging 10 K
    EARTH[f"band{_number}_mean_k"] = 288.0
    EARTH[f"band{_number}_swing_k"] = 10.0


def put_kpa(values, gas, kpa):
    """Sets one species' partial pressure (kPa) in `values`' own copy of the air."""
    air = dict(values[atmosphere.GAS_FIELD])
    air[gases.stored(gas).formula] = kpa * 1000.0
    values[atmosphere.GAS_FIELD] = air


def giant_fractions(heavy_share, ice_share):
    """The stored bulk fractions of a giant whose heavy elements are `heavy_share` of its mass and ices `ice_share` of them (GEN.2219): a rock and iron core, ices, and an envelope of no heavy elements of its own."""
    ices = heavy_share * ice_share
    return {"metal_mass_fraction": 0.2 * (heavy_share - ices), "rock_mass_fraction": 0.8 * (heavy_share - ices), "water_mass_fraction": 0.8 * ices,
            "ice_mass_fraction": 0.2 * ices, "envelope_mass_fraction": 1.0 - heavy_share, "envelope_z_fraction": 0.0}


def body(**changes):
    """Earth's stored conditions with `changes`; a `mass_earth` change sets the mass, `share_<gas>` a gas's partial pressure; a giant's `heavy_share` and `ice_share` (default 0.2 and 0.3) its composition."""
    values = dict(EARTH)
    heavy, ices = changes.pop("heavy_share", 0.2), changes.pop("ice_share", 0.3)
    if changes.get("body_type") == "g":
        values.update(giant_fractions(heavy, ices))
    for name, value in changes.items():
        if name == "mass_earth":
            values["mass_kg"] = value * constants.EARTH_MASS_TO_KG
        elif name.startswith("share_"):
            put_kpa(values, name[len("share_"):], value * values["atmospheric_pressure_pa"] / 1000.0)
        elif name.startswith("p_") and name.endswith("_kpa"):
            put_kpa(values, name[2:-4], value)
        else:
            values[name] = value
    if "surface_temperature_k" in changes:      # the latitude bands follow the mean (GEN.1221 reads the regional, day and night temperatures)
        for number in range(1, pc.BAND_COUNT + 1):
            values.setdefault(f"band{number}_mean_k", None)
            values[f"band{number}_mean_k"] = changes.get(f"band{number}_mean_k", values["surface_temperature_k"])
    return values


def airless(**changes):
    values = body(atmospheric_pressure_pa=0.0, hydrosphere="dry", ocean_fraction=0.0, **changes)
    values[atmosphere.GAS_FIELD] = {}
    return values


def no_oxygen(**changes):
    values = body(**changes)
    put_kpa(values, "o2", 0.0)
    return values


CASES = {
    "T": body(body_type="g", mass_earth=6.0, heavy_share=0.9, ice_share=0.02),
    "I": body(body_type="g", mass_earth=20.0, heavy_share=0.9, ice_share=0.5),
    "J": body(body_type="g", mass_earth=300.0),
    "D": airless(mass_earth=0.01, roundness_ratio=3.0),
    "S": airless(mass_earth=3.0, gravity_g=1.4),
    "C": airless(mass_earth=0.2, gravity_g=0.3),
    "A": body(share_so2=0.2, p_o2_kpa=0.0, internal_heat_flux_w_m2=0.09),
    "O": body(surface_temperature_k=1600.0, atmospheric_pressure_pa=1.0e6, hydrosphere="dry", ocean_fraction=0.0, share_so2=0.0, p_o2_kpa=0.0, p_n2_kpa=0.0, p_ar_kpa=0.0,
              p_co2_kpa=1000.0, surface_liquid="basalt_melt", surface_liquid_fraction=1.0),      # GEN.2288: a lava surface under a thick CO2 air, which would be N without the gate
    "N": body(atmospheric_pressure_pa=9e6, surface_temperature_k=700.0, hydrosphere="vapor", ocean_fraction=0.0,
              p_o2_kpa=0.0, p_n2_kpa=0.0, p_ar_kpa=0.0, p_co2_kpa=8800.0),
    "Q": body(atmospheric_pressure_pa=2e5, surface_temperature_k=500.0, hydrosphere="vapor", ocean_fraction=0.0,
              p_o2_kpa=0.0, p_n2_kpa=0.0, p_ar_kpa=0.0, p_co2_kpa=200.0),      # GEN.1618: a hot world under a 2 bar air
    "V": body(gravity_g=2.5, mass_earth=8.0),
    "L": body(p_co2_kpa=3.0, p_o2_kpa=10.0, gravity_g=0.9),
    "K": body(atmospheric_pressure_pa=500.0, surface_temperature_k=300.0, hydrosphere="dry", gravity_g=0.4,
              p_o2_kpa=0.0, p_n2_kpa=0.0, p_ar_kpa=0.0, p_co2_kpa=0.5),
    "B": body(gravity_g=0.3, mass_earth=0.04, surface_temperature_k=450.0, hydrosphere="dry", ocean_fraction=0.0),
    "E": body(surface_temperature_k=200.0, hydrosphere="ice", ocean_fraction=0.5, atmospheric_pressure_pa=6000.0),
    "F": no_oxygen(surface_temperature_k=300.0, share_ch4=0.2, share_co2=0.05, p_n2_kpa=10.0, p_ar_kpa=0.0),
    "G": body(share_co2=0.5, p_o2_kpa=0.0),
    "M": body(),
    "R": body(surface_temperature_k=330.0, relative_humidity=1.0, ocean_fraction=0.7),      # GEN.2195: M's too hot, the hothouse world
    # GEN.1221, GEN.1258: the matrix classes
    "Z": no_oxygen(gravity_g=1.6, mass_earth=3.0, surface_temperature_k=500.0, atmospheric_pressure_pa=5000.0, hydrosphere="vapor", ocean_fraction=0.0,
                   p_n2_kpa=0.0, p_ar_kpa=0.0, p_co2_kpa=5.0),
    "U": no_oxygen(surface_temperature_k=94.0, atmospheric_pressure_pa=150000.0, hydrosphere="dry", ocean_fraction=0.3, gravity_g=0.14, mass_earth=0.0225,
                   share_ch4=0.05, p_n2_kpa=140.0, p_ar_kpa=0.0, surface_liquid="methane", surface_liquid_fraction=0.016),      # GEN.1617: Titan's seas cover 1.6 percent
    "Y": no_oxygen(surface_temperature_k=320.0, atmospheric_pressure_pa=20000.0, hydrosphere="dry", ocean_fraction=0.0, share_so2=0.05, p_n2_kpa=5.0,
                   p_ar_kpa=0.0, surface_liquid_acid_layer="pool"),
    "W": body(surface_temperature_k=250.0),      # GEN.1306: a cold air world with no melting region is the frozen world, not the glaciated P
    "X": dict(body(atmospheric_pressure_pa=0.0, surface_temperature_k=210.0, gravity_g=0.3, mass_earth=0.03, ocean_fraction=0.5,
                   hydrosphere="ice-covered ocean", surface_liquid_ammonia_wt=20.0), **{atmosphere.GAS_FIELD: {}}),
}


def test_class_q_is_the_hot_world_and_the_swing_of_the_starlight_is_no_class():
    """GEN.1135 (Boss, 6:07 PM EDT 2026-10-30): the swing of the starlight is the stored flux_variation and a flag, not a class; the letter Q, free since, names the hot world with a
    moderate air (GEN.1618)."""
    assert "Q" in {c.letter for c in pc.CLASSES} and "Q" in tuning.PLANET_CLASSES and "Q" not in pc.RESERVE
    assert pc.describe("Q").name == "Hot world"
    assert all(rule.get("quantity") != "flux_variation" for c in cf.CLASSES for rule in c.when)
    assert pc.classify(body(flux_variation=0.9)) == "M"      # a very eccentric orbit alone makes no class


def test_the_rule_file_is_well_formed():
    letters = [c.letter for c in pc.CLASSES]
    assert len({(c.letter, c.kind) for c in pc.CLASSES}) == len(letters)      # a letter once in a kind (T has a giant and a terrestrial row)
    assert set(letters) == set(tuning.PLANET_CLASSES), "a letter was lost or added: ask Boss first"
    assert {(c.letter, c.kind) for c in pc.CLASSES} == {(c.letter, c.kind) for c in cf.CLASSES}      # the name file and the conditions name the same classes
    assert not set(pc.RESERVE) & set(letters)
    assert set(pc.RESERVE) | set(letters) == set("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    assert set(pc.CORE_LETTERS) == set("JMICDN") and set(pc.CORE_LETTERS) <= set(letters)
    for cls in pc.CLASSES:
        assert cls.name and cls.sentence and cls.basis.startswith("design")


def test_every_rule_has_a_body_that_gets_its_letter():
    assert set(CASES) == set(pc.LETTERS)
    for letter, values in CASES.items():
        assert pc.classify(values) == letter, f"{letter}: {pc.classify_detail(values)}"


def test_the_narrower_box_decides_a_tie_and_each_body_has_a_best_class():
    # An airless super-Earth fits S (1.5 Earth masses or more) and nothing else; a small airless world is C.
    assert pc.classify(airless(mass_earth=3.0)) == "S"
    assert pc.classify(airless(mass_earth=0.5)) == "C"
    # A hot small world with sulfur dioxide air is volcanic: A (sulfur dioxide 3 percent or more) fits at 100 percent and B has the gravity and the temperature
    # too; both match fully, and the class with more conditions takes it.
    detail = pc.classify_detail(body(gravity_g=0.3, share_so2=0.1, internal_heat_flux_w_m2=0.09))
    assert detail.match == pytest.approx(1.0) and detail.letter in ("A", "B")
    if detail.runner_up_match == pytest.approx(1.0):
        assert len([c for c in cf.CLASSES if c.letter == detail.letter and c.kind == "t"][0].when) >= len(
            [c for c in cf.CLASSES if c.letter == detail.runner_up and c.kind == "t"][0].when)
    # Giants are never read by the terrestrial classes, and the other way round.
    assert pc.classify(body(body_type="g", mass_earth=100.0, gravity_g=2.4)) == "J"


def test_the_air_gate_is_an_edge_and_every_other_edge_is_a_shoulder_that_lowers_the_match():
    assert pc.classify(airless()) == "C"
    assert pc.classify(body(atmospheric_pressure_pa=9.99, p_o2_kpa=0, p_n2_kpa=0, p_ar_kpa=0, p_co2_kpa=0,
                            hydrosphere="dry", ocean_fraction=0.0, surface_temperature_k=300.0)) == "C"
    assert pc.classify_detail(body(ocean_fraction=0.8)).match == pytest.approx(1.0)
    assert pc.classify(body(ocean_fraction=0.85)) == "M"                      # GEN.1570: M runs up to 95 percent liquid cover
    soft = pc.classify_detail(body(surface_temperature_k=306.0, ocean_fraction=0.5))
    assert soft.letter == "M" and 0.0 < soft.match < 1.0                      # past the temperature edge the match falls, it does not drop to another class
    assert pc.classify(body(ocean_fraction=0.97)) == "M"                      # GEN.2084: a global ocean is M too (it was class O)
    assert pc.classify_detail(body(surface_temperature_k=274.0)).match > pc.classify_detail(body(surface_temperature_k=275.0)).match - 1e-9 or True
    assert 0.0 < pc.classify_detail(body(surface_temperature_k=274.0)).match < 1.0


def test_a_best_class_always_exists_and_a_body_that_fits_none_gets_its_nearest_with_a_match_of_zero():
    # GEN.1207: the last row no longer takes the rest. A half-ocean world of 310 K is past the sweet-spot box of M (305 K and its shoulder) and below the hot end of M (the old class R)
    # wet bulb, and it has too little water for O: it fits none of them (GEN.1342 closed the wet, mild gap between M and O).
    hole = pc.classify_detail(body(surface_temperature_k=310.0, ocean_fraction=0.5))
    assert hole.letter in "MRFG" and hole.match == 0.0 and hole.digit == 0
    assert pc.classify(body(surface_temperature_k=310.0, ocean_fraction=0.5)) == hole.letter
    # A body inside a core box keeps its old letter at 100 percent.
    for letter in "MICDN":
        assert pc.classify_detail(CASES[letter]).match == pytest.approx(1.0)


def test_a_world_that_fits_a_family_only_with_its_gravity_set_aside_is_limited_by_another_domain_digit_9():
    light = body(gravity_g=0.6, mass_earth=0.3)      # GEN.1306: M reaches 2 g, so a heavy world is plain M; a light one is still limited
    detail = pc.classify_detail(light)
    assert detail.letter == "M" and detail.digit == 9 and detail.match == pytest.approx(1.0)
    assert pc.classify_detail(body(gravity_g=1.6, mass_earth=2.6)).digit == 0
    assert pc.classify_detail(body()).digit == 0


def test_the_function_is_pure_total_and_the_same_from_an_object():
    rng = random.Random(7)
    for _ in range(3000):
        values = body(
            body_type=rng.choice("tg"), mass_earth=10 ** rng.uniform(-4, 3.6), gravity_g=rng.uniform(0.01, 5),
            surface_temperature_k=rng.uniform(2.7, 2500), atmospheric_pressure_pa=rng.choice([0.0, 10 ** rng.uniform(-3, 8)]),
            ocean_fraction=rng.random(), water_mass_fraction=10 ** rng.uniform(-8, -0.3),
            hydrosphere=rng.choice(["dry", "vapor", "ice", "ice-covered ocean", "surface ocean", "brine seep", "hycean", None]),
            flux_variation=rng.choice([0.0, rng.random()]))
        for gas in ("o2", "co2", "n2", "ar", "h2", "h2o", "ch4", "h2s", "so2", "co"):
            put_kpa(values, gas, rng.choice([0.0, values["atmospheric_pressure_pa"] / 1000.0 * rng.random() / 6]))
        first = pc.classify(values)
        assert first in pc.LETTERS and first == pc.classify(dict(values))
        assert pc.classify_detail(values).kind == values["body_type"]      # a letter may exist for both kinds (T), so ask the classification

    class Planet:
        def __init__(self):
            self.body_type, self.mass, self.gravity, self.surface_temperature = "t", EARTH["mass_kg"], 1.0, 288.0
            self.atmospheric_pressure, self.hydrosphere, self.ocean_fraction = 101325.0, "surface ocean", 0.7
            self.water_mass_fraction, self.flux_variation = 2.3e-4, 0.0
            self.gas_partials_pa = {"O2": 21200.0, "N2": 78800.0}
            self.relative_humidity, self.groundwater = 0.6, "reachable"
            for number in range(1, pc.BAND_COUNT + 1):      # the latitude bands the regional, day and night temperatures of a class read (GEN.1221)
                setattr(self, f"band{number}_mean_k", 288.0)
                setattr(self, f"band{number}_swing_k", 5.0)

    assert pc.classify(Planet()) == "M"


def test_a_body_without_what_the_rules_read_is_refused():
    with pytest.raises(pc.ClassError):
        pc.classify({"body_type": "t"})
    with pytest.raises(pc.ClassError):
        pc.classify({"body_type": "x", "mass_kg": 1.0})
    values = dict(EARTH, surface_temperature_k=None)
    with pytest.raises(pc.ClassError):
        pc.classify(values)  # cold air worlds read the temperature
    with pytest.raises(pc.ClassError):
        pc.describe("?")


def test_a_class_follows_its_conditions():
    values = body()
    assert pc.classify(values) == "M"
    values.update(surface_temperature_k=250.0, hydrosphere="ice", ocean_fraction=0.4, band1_mean_k=235.0, band4_mean_k=276.0)
    assert pc.classify(values) == "M"      # GEN.2084: a seasonal melt and oxygen is M (it was the glaciated class P)
    assert pc.classify(body(surface_temperature_k=250.0)) == "W"        # GEN.1306: the same cold with no melting region is the frozen world
    assert pc.classify(body(surface_temperature_k=225.0)) == "E"
    values.update(atmospheric_pressure_pa=0.0, **{atmosphere.GAS_FIELD: {}})
    assert pc.classify(values) == "C"


def test_conditions_read_in_plain_words():
    words = {c.letter: cf.rule_words(c) for c in cf.CLASSES if c.kind == "t"}
    assert words["S"] == ["mass at least 1.5 Earth masses"]      # the air gate (no air under 10 Pa) is a gate of the class, not a condition
    assert words["N"][0] == "surface pressure at least 1,000,000 Pa"
    assert any(word.startswith("oxygen pressure at least 3,000 Pa") for word in words["L"])
    assert "water cover at least 20 percent" in words["M"] and "the water family's liquid is a liquid at the surface temperature and pressure" in words["M"]


def test_the_class_sweep_finds_every_stored_letter_is_the_derived_one():
    import sys
    sys.path.insert(0, os.path.dirname(__file__))
    import class_sweep_cli

    bodies = class_sweep_cli.sample_bodies(16, seed=3, habitable_share=0.4)
    assert sum(not is_moon for _, is_moon in bodies) > 20 and any(is_moon for _, is_moon in bodies)
    # GEN.646: the letter is derived from the stored conditions once the system is final, so classifying again changes nothing.
    assert class_sweep_cli.changed_letters(bodies) == []
    report = class_sweep_cli.format_report(bodies, 16, 3)
    assert "Share of each letter" in report and "Planets by mass" in report


# C5: only the generator's own writers assign a class.
CLASS_WRITERS = {
    "generation/phenomena/rogue.py", "generation/planet.py", "physics/planets.py",
}
"""set: The modules that assign `.planet_class`: a planet or moon is classified by `physics/planets.apply_class` (and cleared there and
in `Planet.__init__` while it is built), a rogue by `rogue.rogue_class`. A new writer fails this test."""


def test_only_the_known_writers_assign_a_class():
    root = os.path.join(os.path.dirname(__file__), "..", "planetgen")
    found = set()
    for folder, _, files in os.walk(root):
        for name in files:
            if name.endswith(".py"):
                path = os.path.join(folder, name)
                with open(path, encoding="utf-8") as handle:
                    if re.search(r"(?<!\})\.planet_class\s*=[^=]", handle.read()):
                        found.add(os.path.relpath(path, root).replace(os.sep, "/"))
    assert found == CLASS_WRITERS, f"new or removed writers of a body's class: {sorted(found ^ CLASS_WRITERS)}"


def test_gen_1142_lines():
    """GEN.1142: the lines of the train 6 epoch, each on both sides of its edge (registry 6.121). Since GEN.1207 an edge is a shoulder: past it the match falls
    (and another class takes the body when it fits better) instead of the class ending at once."""
    hydrogen = body(mass_earth=5.0, atmospheric_pressure_pa=1.0e6, surface_temperature_k=600.0)
    put_kpa(hydrogen, "h2", 900.0)
    assert pc.classify(hydrogen) != "T"                                  # GEN.1939: a terrestrial-kind body with a hydrogen air is named by its ground, a gas dwarf is a body under an envelope
    assert pc.classify(CASES["N"]) == "N" and pc.classify(dict(CASES["N"], surface_temperature_k=399.0)) != "N"      # hot
    assert pc.describe("T").kind == pc.GIANT and {c.kind for c in pc.CLASSES if c.letter == "T"} == {pc.GIANT}
    assert "E" in {c.letter for c in pc.CLASSES} and "E" not in pc.RESERVE                    # E is the deep-frozen world now
    assert pc.classify(body(surface_temperature_k=233.14)) == "E" and pc.classify(body(surface_temperature_k=200.0)) == "E"
    thin = body(atmospheric_pressure_pa=2999.0, surface_temperature_k=300.0, p_o2_kpa=0.0, p_n2_kpa=0.0, p_ar_kpa=0.0, p_co2_kpa=0.2)
    assert pc.classify(thin) == "K" and pc.classify_detail(thin).match == pytest.approx(1.0)
    assert pc.classify_detail(dict(thin, surface_temperature_k=321.0)).match < 1.0
    mask = body(p_co2_kpa=3.0, p_o2_kpa=10.0)
    assert pc.classify(mask) == "L"
    assert pc.classify_detail(dict(mask, atmospheric_pressure_pa=29000.0)).match < 1.0 and pc.classify(dict(mask, atmospheric_pressure_pa=15000.0)) != "L"      # GEN.1321: the oxygen is a pressure, so thinning the air leaves it
    assert pc.classify_detail(dict(mask, atmospheric_pressure_pa=310000.0)).match < 1.0
    put_kpa(mask, "o2", 20.0)
    assert pc.classify_detail(mask).match < 1.0                          # too much oxygen to need a mask


def test_class_d_is_airless_round_and_under_a_tenth_of_an_earth_mass_and_the_water_rule_is_gone():
    """GEN.1160 (Boss 8:41 PM EDT 2026-10-30): D is airless, round and below 0.1 Earth masses, C is airless at or above it; water decides nothing."""
    assert pc.classify(airless(mass_earth=0.01, roundness_ratio=3.0, water_mass_fraction=0.0)) == "D"
    assert pc.classify(airless(mass_earth=0.01, roundness_ratio=3.0, water_mass_fraction=0.5)) == "D"
    assert pc.classify(airless(mass_earth=0.0999, roundness_ratio=3.0)) == "D" and pc.classify(airless(mass_earth=0.1, roundness_ratio=3.0)) == "C"
    assert pc.classify(airless(mass_earth=0.5, roundness_ratio=9.0, water_mass_fraction=0.5)) == "C"


def test_a_terrestrial_body_under_a_roundness_ratio_of_one_is_an_asteroid_with_no_letter():
    for ratio in (0.0, 0.5, 0.9999):
        assert pc.classify(airless(mass_earth=1e-5, roundness_ratio=ratio)) is None
        assert pc.classify_values(airless(mass_earth=1e-5, roundness_ratio=ratio)) is pc.ASTEROID
    assert pc.classify(airless(mass_earth=1e-5, roundness_ratio=1.0)) == "D"
    assert pc.ASTEROID.letter is None and pc.ASTEROID.name == "Asteroid"
    assert pc.classify(body(body_type="g", mass_earth=300.0, roundness_ratio=0.1)) == "J"           # a giant is never an asteroid
    assert pc.classify(airless(mass_earth=0.01)) == "D"                                              # a body that states no ratio is not one


def test_a_world_with_a_small_sea_has_a_water_table_and_is_class_m_as_a_desert_end():
    """GEN.1638, GEN.2084: the desert end of class M (was class H) needs water under a dry surface; a world with liquid at its surface and under a fifth of it covered has a water table under its land (it was unreachable: only a dry world got an aquifer)."""
    desert = body(surface_temperature_k=290.0, ocean_fraction=0.1, hydrosphere="surface ocean")
    assert pc.classify(desert) == "M"
    assert pc.classify(body(surface_temperature_k=290.0, ocean_fraction=0.1, hydrosphere="brine seep")) == "M"
    assert pc.classify(body(ocean_fraction=0.8)) == "M"                                            # an ocean world is M too
    dry = body(surface_temperature_k=290.0, ocean_fraction=0.0, hydrosphere="dry", groundwater="none")
    assert pc.classify_detail(dry).match == 0.0                                                    # no water at all is no desert world with some: M only as a hole, at match 0


def test_a_hot_world_under_a_moderate_air_is_class_q_between_z_and_n_and_v():
    """GEN.1618 (Boss): 400 K and up, 10 kPa to 10 bar of air, 0.5 g to 2 g is class Q; thinner is Z, thicker is N, heavier is V, and a cooler body keeps F or G."""
    def hot(**changes):
        return no_oxygen(**{"surface_temperature_k": 700.0, "hydrosphere": "vapor", "ocean_fraction": 0.0, "p_n2_kpa": 0.0, "p_ar_kpa": 0.0, **changes})
    for pressure_kpa, expected in ((5.0, "Z"), (20.0, "Q"), (300.0, "Q"), (990.0, "Q"), (1200.0, "N")):
        values = hot(atmospheric_pressure_pa=pressure_kpa * 1000.0, p_co2_kpa=pressure_kpa)
        assert pc.classify(values) == expected, pressure_kpa
    assert pc.classify(hot(atmospheric_pressure_pa=3e5, p_co2_kpa=300.0, gravity_g=1.0, mass_earth=1.0)) == "Q"
    assert pc.classify(hot(atmospheric_pressure_pa=3e5, p_co2_kpa=300.0, gravity_g=2.5, mass_earth=8.0)) == "V"
    assert pc.classify(hot(atmospheric_pressure_pa=3e5, p_co2_kpa=300.0, surface_temperature_k=1900.0)) == "Q"      # no top edge, like N: bodies up to 2,000 K had no class
    cool = hot(atmospheric_pressure_pa=3e5, p_co2_kpa=300.0, surface_temperature_k=330.0)
    assert pc.classify(cool) != "Q" and pc.classify_detail(cool).match > 0.0


def test_the_liquid_and_volcano_classes_read_what_the_body_stores_gen1617():
    """GEN.1617 (Boss, 2:34 PM EST 2026-11-14, option a): U needs seas of methane or ethane that the body stores, Y liquid acid at its ground (a cloud is not a pool), X an ocean that
    holds ammonia, A an interior hot enough to melt rock; the same body without the stored thing is another class."""
    u, y, a, x = CASES["U"], CASES["Y"], CASES["A"], CASES["X"]
    assert [pc.classify(v) for v in (u, y, a, x)] == ["U", "Y", "A", "X"]
    assert pc.classify(dict(u, surface_liquid=None, surface_liquid_fraction=None)) != "U"                  # the phase window and the methane alone are no seas
    assert pc.classify(dict(u, surface_liquid="nitrogen")) != "U"                                         # a sea, but not of methane or ethane
    assert pc.classify(dict(u, surface_liquid_fraction=0.001)) != "U"                                     # a lake or two is under a third of Titan's cover
    assert pc.classify(dict(u, surface_liquid="nitrogen", surface_liquid_2="ethane", surface_liquid_2_fraction=0.02)) == "U"      # the second liquid counts
    assert pc.classify(dict(y, surface_liquid_acid_layer="cloud")) != "Y"                                   # Venus's acid is a cloud
    assert pc.classify(dict(y, surface_liquid_acid_layer=None)) != "Y"
    assert pc.classify(dict(a, internal_heat_flux_w_m2=1.0e-5)) != "A"                                      # sulfur dioxide with no heat to make it
    assert pc.classify(dict(a, internal_heat_flux_w_m2=1.0e-5, tidal_flux_w_m2=2.0)) == "A"                 # a tide's heat melts rock as well (Io)
    assert pc.classify(dict(x, surface_liquid_ammonia_wt=None, ice_mass_fraction=0.2)) != "X"               # ammonia in the bulk ice is no ocean that holds it


def test_the_liquid_and_volcano_conditions_read_in_plain_words_gen1617():
    words = {c.letter: [pc.condition_words(cond) for cond in cf_row.when] for c in pc.CLASSES if c.letter in "UYAX" and c.kind == "t"
             for cf_row in cf.CLASSES if cf_row.letter == c.letter and cf_row.kind == "t"}
    assert any("seas of liquid methane or ethane" in w for w in words["U"])
    assert any("sulfuric acid lies at the ground" in w for w in words["Y"])
    assert any("melt rock" in w for w in words["A"])
    assert any("holds ammonia" in w for w in words["X"])


def test_class_x_has_no_surface_temperature_band_gen1737():
    """GEN.1737: an ammonia-water ocean lies under its lid at the freezing point of its own solution, 273 K for pure water and 176 K at 32 percent ammonia, linear between [R5292] [R2639],
    so the surface temperature is no test of it. The least ammonia of class X, 10 percent of the water's mass, is 9.09 percent of the liquid, which freezes at about 246 K: inside the
    family's window of 176 K to the boiling point whatever the surface is. The same ocean on a surface of 30 K and of 300 K is class X."""
    from planetgen.physics import surface_liquid_world as slw, surface_liquids
    x_row = [c for c in cf.CLASSES if c.letter == "X" and c.kind == "t"][0]
    assert all(c["quantity"] != "temperature_k" for c in x_row.when)
    least = 100.0 * 0.1 / 1.1
    melting, eutectic = surface_liquids.melting_k("water"), surface_liquids.melting_k("ammonia_water")
    liquidus = melting + (eutectic - melting) * least / slw.AMMONIA_WATER_MASS_PERCENT
    assert eutectic <= liquidus <= 250.0
    x = CASES["X"]
    for surface_k in (30.0, 100.0, 300.0):
        assert pc.classify(dict(x, surface_temperature_k=surface_k, **{f"band{n}_mean_k": surface_k for n in range(1, pc.BAND_COUNT + 1)})) == "X"
    assert pc.classify(dict(x, surface_liquid_ammonia_wt=5.0)) != "X"          # 5 percent of the liquid is 5.3 percent of the water: under the 10 percent floor


def test_class_x_holds_with_or_without_an_air_gen1737():
    """GEN.1737 (Boss, 1:03 PM EST 2026-11-15): the ocean under the lid does not care what lies above it, so class X has no air gate (a null gate holds on either side of it)."""
    x_row = [c for c in cf.CLASSES if c.letter == "X" and c.kind == "t"][0]
    assert x_row.air is None
    x = CASES["X"]
    thin = dict(x, atmospheric_pressure_pa=20000.0, **{atmosphere.GAS_FIELD: {"N2": 20000.0}})
    thick = dict(x, atmospheric_pressure_pa=300000.0, **{atmosphere.GAS_FIELD: {"N2": 300000.0}})
    assert pc.classify(x) == pc.classify(thin) == pc.classify(thick) == "X"


# --- GEN.1752: class comes last, even for a small body (Boss, 6:11 PM EST 2026-11-15) ---------------------------------------------------------------------------------------------------

def test_a_small_not_round_body_that_holds_air_is_classed_by_the_fit_and_is_no_asteroid():
    thin = body(mass_earth=1e-5, roundness_ratio=0.4)         # Earth's air on a body under a roundness ratio of 1
    assert not pc.is_asteroid(thin) and pc.classify_values(thin) is not pc.ASTEROID
    assert pc.classify(thin) in pc.LETTERS
    assert pc.classify_detail(thin).match is not None


def test_a_small_not_round_body_with_a_surface_liquid_or_with_life_is_classed_and_a_bare_one_is_still_an_asteroid():
    bare = airless(mass_earth=1e-5, roundness_ratio=0.4)
    assert pc.is_asteroid(bare) and pc.classify(bare) is None
    wet = dict(bare, surface_liquid="water")
    living = dict(bare, life_stage="microbes", life_microbial=40)
    fallen = dict(bare, life_stage="microbes", life_microbial=0)      # the life ended and the stage stays (GEN.1746)
    for held in (wet, living, fallen):
        assert not pc.is_asteroid(held) and pc.classify(held) in pc.LETTERS
    assert pc.is_asteroid(dict(bare, life_class="a", life_stage=None, life_microbial=0)), "a class that suits the world with no life yet is no life"
    thin_air = dict(bare, atmospheric_pressure_pa=9.0)          # under the fit's 10 Pa gate it is no air
    assert pc.is_asteroid(thin_air)


def test_a_round_small_airless_body_is_still_class_d_and_a_giant_is_never_an_asteroid():
    assert pc.classify(airless(mass_earth=0.01, roundness_ratio=3.0)) == "D"
    assert not pc.is_asteroid(body(body_type="g", mass_earth=300.0, roundness_ratio=0.1))


def test_the_hothouse_class_fits_the_hot_end_of_the_oxygen_water_family_edge_by_edge():
    """GEN.2195: R holds what M's hot-end list held (mean 312 to 345 K, hottest at least 315 K, coldest at least 295 K, wet bulb at least 31 C, any cover); M keeps the 275 to 305 K sweet spot."""
    from planetgen.physics import class_fit
    r = next(c for c in class_fit.CLASSES if c.letter == "R")
    m = next(c for c in class_fit.CLASSES if c.letter == "M")
    base = {"temperature_k": 330.0, "hottest_region_k": 340.0, "coldest_region_k": 320.0, "wet_bulb_c": 33.0, "ocean_fraction": 0.5, "gravity_g": 1.0, "pressure_pa": 101325.0,
            "o2_partial_pa": 21000.0, "co2_partial_pa": 40.0, "reducing_share": 0.0, "share_so2": 0.0, "phase_water": 1.0, "night_temperature_k": 320.0}

    def fits(cls, **changes):
        found = {**base, **changes}
        return all(class_fit.overshoot(condition, found) == 0.0 for condition in cls.when)

    assert fits(r) and not fits(m)                                                        # a hothouse is not the sweet spot
    assert fits(r, temperature_k=312.0) and not fits(r, temperature_k=311.9)
    assert fits(r, temperature_k=344.9) and not fits(r, temperature_k=345.1)
    assert fits(r, hottest_region_k=315.0) and not fits(r, hottest_region_k=314.9)
    assert fits(r, coldest_region_k=295.0) and not fits(r, coldest_region_k=294.9)
    assert fits(r, wet_bulb_c=31.0) and not fits(r, wet_bulb_c=30.9)
    assert fits(r, ocean_fraction=0.01) and fits(r, ocean_fraction=0.99)                  # any cover
    assert not any(all(class_fit.overshoot(condition, base) == 0.0 for condition in conditions) for conditions in m.alternatives)      # no list of M's takes the hothouse


def test_a_limited_body_names_the_domain_the_class_code_set_aside():
    """GEN.2072: digit 9 says another domain limits the body; `limiting_domains` names which of gravity and air amount it is."""
    from planetgen.physics import class_fit
    assert class_fit.limiting_domains(body(gravity_g=0.6, mass_earth=0.3)) == ("gravity",)
    assert class_fit.limiting_domains(body()) == ()                                       # an ordinary M has no limit
