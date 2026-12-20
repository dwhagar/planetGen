"""
Phenomenon class helpers (TODO TEST.36).

Direct tests of the module-level class and designation helpers behind
the phenomena -- nebula (`nebulaData`), supernova remnant
(`supernovaRemnantData`), black hole (`compactRemnant`), rogue planet and
interstellar comet (`roguePlanetData`), star-bound comet (`cometData`)
and asteroid field (`asteroidFieldData`).
"""
from types import SimpleNamespace

import pytest

from planetgen.generation.phenomena import asteroid_field, nebula as nebulaData
from planetgen.generation import comet as cometData
from planetgen.physics import constants
from planetgen import tuning
from planetgen.generation.phenomena import rogue as roguePlanetData, supernova_remnant
from planetgen.generation.phenomena.compact_remnant import BlackHole, infer_black_hole_mass_class
from planetgen.generation.config import SystemConfig
from planetgen.generation.phenomena.nebula import NEBULA_CLASS_LETTERS, REMNANT_CLASS_LETTERS, Nebula
from planetgen.generation.phenomena.rogue import RoguePlanet

from tests.fuzz_support import deterministic_entropy

PC = tuning
CLASSES = PC.NEBULA_CLASSES
JUPITER = constants.JUPITER_MASS_TO_KG
EARTH = constants.EARTH_MASS_TO_KG


@pytest.fixture(autouse=True)
def _seeded():
    with deterministic_entropy(3601):
        yield


def cfg(**overrides):
    config = SystemConfig()
    for key, value in overrides.items():
        setattr(config, key, value)
    return config


# --- nebula ---------------------------------------------------------------

def test_nebula_and_remnant_letters_partition_the_class_table():
    assert set(NEBULA_CLASS_LETTERS).isdisjoint(REMNANT_CLASS_LETTERS)
    assert set(NEBULA_CLASS_LETTERS) | set(REMNANT_CLASS_LETTERS) == set(CLASSES)
    assert all(CLASSES[letter]["family"] == "supernova-remnant" for letter in REMNANT_CLASS_LETTERS)


def test_draw_in_range_is_uniform_from_zero_and_log_uniform_otherwise():
    for _ in range(100):
        assert 0.0 <= nebulaData._draw_in_range(0.0, 0.1) <= 0.1
        assert 10.0 <= nebulaData._draw_in_range(10.0, 1e6) <= 1e6


def test_mid_of_range_is_arithmetic_from_zero_and_geometric_otherwise():
    assert nebulaData._mid_of_range(0.0, 0.3) == pytest.approx(0.15)
    assert nebulaData._mid_of_range(10.0, 1000.0) == pytest.approx(100.0)
    assert nebulaData._mid_of_range(5.0, 5.0) == pytest.approx(5.0)


@pytest.mark.parametrize("letter", list(CLASSES))
def test_draw_and_typical_contents_stay_in_the_class_ranges(letter):
    data = CLASSES[letter]
    for contents in (nebulaData.draw_class_contents(letter), nebulaData.typical_class_contents(letter)):
        species, density, temperature, extinction = contents
        assert species == data["species"]
        assert data["density_range_cm3"][0] <= density <= data["density_range_cm3"][1]
        assert data["temperature_range_k"][0] <= temperature <= data["temperature_range_k"][1]
        assert data["extinction_range_av"][0] <= extinction <= data["extinction_range_av"][1]


def test_typical_contents_are_fixed():
    assert nebulaData.typical_class_contents("D") == nebulaData.typical_class_contents("D")


def test_choose_weighted_class_picks_from_the_given_letters():
    assert nebulaData.choose_weighted_class(("Q",), "test") == "Q"
    for _ in range(50):
        assert nebulaData.choose_weighted_class(("A", "N"), "test") in ("A", "N")


def test_choose_weighted_class_rejects_no_letters():
    with pytest.raises(IndexError):
        nebulaData.choose_weighted_class((), "test")


@pytest.mark.parametrize("family", list(PC.NEBULA_FAMILIES))
def test_inferred_nebula_class_stays_in_its_family(family):
    for radius in (0.01, 0.2, 1.0, 15.0, 120.0, 1e6):
        letter = nebulaData.infer_nebula_class(family, radius)
        assert CLASSES[letter]["family"] == family


def test_inferred_nebula_class_prefers_the_most_common_fitting_class():
    # 0.3 ly fits H (0.1-0.5, freq 1), K (0.1-2, 1) and L (0.2-3, 1) but
    # not J (0.5-3, freq 2); 1.0 ly fits J, which is the most common.
    assert nebulaData.infer_nebula_class("planetary", 1.0) == "J"
    assert nebulaData.infer_nebula_class("planetary", 0.3) in ("H", "K", "L")


def test_inferred_nebula_class_falls_back_to_the_most_common_in_family():
    # 1e6 ly fits nothing; N (freq 3) is the dark family's most common.
    assert nebulaData.infer_nebula_class("dark", 1e6) == "N"


def test_inferred_nebula_class_for_an_unknown_family_uses_any_nebula_class():
    letter = nebulaData.infer_nebula_class("no-such-family", 1.0)
    assert letter in NEBULA_CLASS_LETTERS


def test_nebula_constructor_errors():
    with pytest.raises(ValueError, match=r"nebula_class must be one of \[.*\], got 'R'"):
        Nebula(cfg(), nebula_class="R")
    with pytest.raises(ValueError, match=r"nebula_type must be one of \[.*\], got 'supernova-remnant'"):
        Nebula(cfg(), nebula_type="supernova-remnant")


@pytest.mark.parametrize("letter", NEBULA_CLASS_LETTERS)
def test_nebula_class_name_matches_its_letter(letter):
    nebula = Nebula(cfg(), nebula_class=letter)
    assert nebula.class_name == CLASSES[letter]["name"]
    assert nebula.nebula_type == CLASSES[letter]["family"]
    low, high = CLASSES[letter]["radius_range_ly"]
    assert low <= nebula.radius_ly <= high


# --- supernova remnant ----------------------------------------------------

@pytest.mark.parametrize("kind", ["neutron_star", "black_hole", None])
def test_a_type_ia_remnant_is_always_w(kind):
    assert supernova_remnant.remnant_classes_for("Type Ia", kind) == ("W",)


def test_core_collapse_remnant_classes_follow_the_core():
    ns = supernova_remnant.remnant_classes_for("Type II", "neutron_star")
    bh = supernova_remnant.remnant_classes_for("Type II", "black_hole")
    bare = supernova_remnant.remnant_classes_for("Type II", None)
    assert {"T", "U"} <= set(ns)
    assert not {"T", "U"} & set(bh) and not {"T", "U"} & set(bare)
    for classes in (ns, bh, bare):
        assert "W" not in classes
        assert set(classes) <= set(REMNANT_CLASS_LETTERS)


def test_unknown_core_kind_has_no_remnant_class():
    assert supernova_remnant.remnant_classes_for("Type II", "quark_star") == ()


@pytest.mark.parametrize("morphology, progenitor, age, expected", [
    ("plerion", "Type Ia", 100.0, "W"),
    ("plerion", "Type II", 100.0, "T"),
    ("composite", "Type Ib", 5000.0, "U"),
    ("shell", "Type II", 1000.0, "R"),
    ("shell", "Type II", 3000.0, "R"),
    ("shell", "Type II", 50000.0, "V"),
    ("shell", "Type II", 10000.0, "S"),
    ("shell", "Type II", 10.0, "S"),
    ("shell", "Type II", 1e9, "S"),
])
def test_infer_remnant_class(morphology, progenitor, age, expected):
    assert supernova_remnant.infer_remnant_class(morphology, progenitor, age) == expected


# --- black hole -----------------------------------------------------------

def test_black_hole_mass_class_boundaries():
    smbh_low = PC.BLACK_HOLE_SUPERMASSIVE_MIN_MASS_SOLAR
    imbh_low = PC.BLACK_HOLE_INTERMEDIATE_MASS_RANGE_SOLAR[0]
    assert infer_black_hole_mass_class(smbh_low) == "supermassive"
    assert infer_black_hole_mass_class(smbh_low * 0.999) == "intermediate"
    assert infer_black_hole_mass_class(imbh_low) == "intermediate"
    assert infer_black_hole_mass_class(imbh_low * 0.999) == "stellar"
    assert infer_black_hole_mass_class(0.0) == "stellar"


@pytest.mark.parametrize("mass_class", ["giant", "Stellar", "Supermassive", ""])
def test_black_hole_rejects_an_unsupported_mass_class(mass_class):
    with pytest.raises(ValueError, match=rf"mass_class must be None, .*, got {mass_class!r}"):
        BlackHole(cfg(), mass_class=mass_class)


def test_black_hole_mass_class_label():
    labels = {"stellar": "Stellar-Mass", "intermediate": "Intermediate-Mass", "supermassive": "Supermassive"}
    hole = BlackHole(cfg())
    for mass_class, label in labels.items():
        hole.mass_class = mass_class
        assert hole.mass_class_label == label
    hole.mass_class = "bogus"
    with pytest.raises(KeyError):
        hole.mass_class_label


# --- rogue planet and interstellar comet ----------------------------------

@pytest.mark.parametrize("composition, expected", [
    ([], "unknown composition"),
    (["water ice"], "water ice"),
    (["water ice", "dust"], "water ice and dust"),
    (["a", "b", "c"], "a, b, and c"),
])
def test_comet_composition_summary(composition, expected):
    assert roguePlanetData.format_comet_composition_summary(composition) == expected


def test_interstellar_comet_designation():
    assert roguePlanetData.interstellar_comet_designation("FE81", 3) == "I/FE81-3"
    assert roguePlanetData.interstellar_comet_designation("", 3) == "I/3"
    assert roguePlanetData.interstellar_comet_designation(None, 12) == "I/12"


# --- star-bound comet -----------------------------------------------------

def comet_stub(orbit_type, period):
    return SimpleNamespace(orbit_type=orbit_type, orbital_period_years=period)


@pytest.mark.parametrize("orbit_type, period, prefix", [
    ("elliptical", 5.0, "P"),
    ("elliptical", cometData.PERIODIC_COMET_MAX_PERIOD_YEARS - 1e-9, "P"),
    ("elliptical", cometData.PERIODIC_COMET_MAX_PERIOD_YEARS, "C"),
    ("elliptical", 1e5, "C"),
    ("elliptical", None, "C"),
    ("parabolic", None, "C"),
    ("parabolic", 5.0, "C"),
])
def test_comet_designation_prefix(orbit_type, period, prefix):
    assert cometData.comet_designation("Sol", 2, comet_stub(orbit_type, period)) == f"{prefix}/Sol-2"


@pytest.mark.parametrize("name, expected", [
    ("P/Old-3", "P/New-3"),
    ("C/Old A-12", "C/New A-12"),
    ("C/Older-1", None),
    ("P/Old-x", None),
    ("X/Old-1", None),
    ("P-Old-1", None),
    ("P/Old", None),
    ("", None),
    (None, None),
])
def test_rename_comet_designation(name, expected):
    assert cometData.rename_comet_designation(name, "Old", "New") == expected


def test_activity_chance_falls_with_perihelion_and_is_bounded():
    threshold = PC.COMET_ACTIVITY_PERIHELION_THRESHOLD_AU
    chances = [cometData._activity_chance(q) for q in (0.0, threshold / 2, threshold, threshold * 10)]
    assert chances == sorted(chances, reverse=True)
    assert chances[0] == PC.COMET_ACTIVITY_MAX_CHANCE
    assert chances[2] == chances[3] == pytest.approx(PC.COMET_ACTIVITY_MIN_CHANCE)
    assert cometData._activity_chance(-1.0) == PC.COMET_ACTIVITY_MAX_CHANCE


# --- asteroid field -------------------------------------------------------

def test_asteroid_field_size_digit_clamps():
    low, high = PC.ASTEROID_FIELD_SIZE_DIGIT_RANGE
    au = asteroid_field.AU_PER_LY
    assert asteroid_field.asteroid_field_size_digit(1e-9) == low
    assert asteroid_field.asteroid_field_size_digit(1e9) == high
    assert asteroid_field.asteroid_field_size_digit(1000 / au) == 3
    digits = [asteroid_field.asteroid_field_size_digit(r) for r in (1e-5, 1e-3, 1e-2, 0.1, 1.0, 10.0)]
    assert digits == sorted(digits)


@pytest.mark.parametrize("family", list(PC.ASTEROID_FIELD_COMPOSITIONS))
def test_composition_family_round_trips_through_its_letters(family):
    for letter in PC.ASTEROID_FIELD_COMPOSITIONS[family]["letters"].values():
        assert asteroid_field.composition_family_for_letter(letter) == family


@pytest.mark.parametrize("letter", ["Z", "", "a", "C3"])
def test_composition_family_for_an_unknown_letter_raises(letter):
    with pytest.raises(ValueError, match=rf"unknown asteroid field class letter {letter!r}"):
        asteroid_field.composition_family_for_letter(letter)


def test_asteroid_field_class_rejects_unknown_family_or_density():
    with pytest.raises(KeyError):
        asteroid_field.asteroid_field_class("plasma", "dense", 1.0)
    with pytest.raises(KeyError):
        asteroid_field.asteroid_field_class("icy", "very dense", 1.0)


def test_asteroid_field_designation():
    assert asteroid_field.asteroid_field_designation("C3", "FE81000A2B", 1) == "AF C3-FE81000A2B-01"
    assert asteroid_field.asteroid_field_designation("C3", None, 7) == "AF C3-07"
    assert asteroid_field.asteroid_field_designation("C3", "", 123) == "AF C3-123"


def test_the_one_off_rogue_planet_result_is_labelled_for_what_it_makes_a_brown_dwarf():
    """GEN.2017: `RoguePlanet` always makes a free-floating brown dwarf, so the one-off page and the command's status line say so."""
    from planetgen.generation import run_phenomenon
    from planetgen.web import system_page
    assert dict(system_page.STARLESS_RESULTS)["rogue-planet"].startswith("A free-floating brown dwarf")
    assert run_phenomenon.TYPE_LABELS["rogue-planet"] == "free-floating brown dwarf"


def test_a_supernova_remnants_black_hole_core_is_stellar_mass_and_as_old_as_the_remnant(monkeypatch):
    """GEN.2018: the core of a core-collapse remnant was built with no age and no mass class, so it could roll the intermediate-mass
    chance (100 to 100,000 solar masses) and take a lone hole's age of billions of years; now it is stellar-mass and its age is the remnant's."""
    from planetgen import tuning
    from planetgen.generation.config import SystemConfig
    from planetgen.generation.phenomena.supernova_remnant import SupernovaRemnant
    monkeypatch.setattr(tuning, "SUPERNOVA_CORE_COLLAPSE_REMNANT_VISIBLE_CHANCE", 1.0)
    monkeypatch.setattr(tuning, "SUPERNOVA_CORE_COLLAPSE_BLACK_HOLE_CHANCE", 1.0)
    monkeypatch.setattr(tuning, "BLACK_HOLE_INTERMEDIATE_MASS_CHANCE", 1.0)      # the old build rolled this on every core
    config = SystemConfig()
    config.TYPE_IA_SHARE = 0.0
    for name in ("Core A", "Core B", "Core C"):
        remnant = SupernovaRemnant(config, name=name)
        core = remnant.compact_remnant
        assert core.mass_class == "stellar"
        assert core.age == pytest.approx(remnant.age_years / 1e9)
        assert core.age < 1e-3
