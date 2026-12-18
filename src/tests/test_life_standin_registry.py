"""
The stand-in registry of the life constants (GEN.870, docs/design/research/gap-filling-plan.md section 6.18): every row names a
constant that exists, and every constant of the life code either has a row or is on the list of those that need none.
"""

import importlib
import pathlib
import re

import pytest

from planetgen import tuning
from planetgen.physics import adaptation_draw, adaptation_traits, habitability, habitability_world, life_classes

PLAN = pathlib.Path(__file__).resolve().parents[2] / "docs" / "design" / "research" / "gap-filling-plan.md"
MODULES = {"tuning": tuning, "habitability": habitability, "habitability_world": habitability_world, "adaptation_traits": adaptation_traits,
           "adaptation_draw": adaptation_draw, "life_classes": life_classes}
NAME = re.compile(r"\b(tuning|habitability_world|habitability|adaptation_traits|adaptation_draw|life_classes)\.([A-Z][A-Z0-9_]*)\b")

TUNING_PREFIXES = ("LIFE_", "STAR_EVOLUTION", "EVOLUTIONARY_", "HABITABILITY_LIFE_")

NEEDS_NO_ROW = {
    "tuning.EVOLUTIONARY_PACE_LABELS": "how each pace is worded: text",
    "tuning.LIFE_MILESTONES": "the names of the milestones in order: structure",
    "tuning.LIFE_ENERGY_FACTOR_BASE": "the Life Abundance factor: its row is LE1 of section 6.303, beside the other settings' stand-ins",
    "tuning.LIFE_ENERGY_DEFAULT": "the Life Abundance default: its row is LE2 of section 6.303, beside the other settings' stand-ins",
    "tuning.LIFE_SCHEDULE_FIELDS": "the column names of the milestone ages: structure",
    "tuning.LIFE_WORLD_STAGES": "which milestones make a world's life stage: structure",
    "habitability.TIERS": "the four colour names: structure",
    "habitability.COVERAGE_EDGE_SCORES": "the (share, score) pairs built from the three livable edges (LF63) and the four score levels: structure",
    "habitability.POTENTIALLY_HABITABLE_TIERS": "which colours count as habitable: structure",
    "habitability.GAS_ORDER": "the names of the four gases (CO2, CO, H2S, SO2) in the order the check reads them: structure",
    "habitability.LIFE_STAGES": "the names of the four life stages: structure",
    "habitability.CORE_DOMAINS": "the names of the five core domains: structure",
    "habitability.DOMAINS": "the names of the six domains: structure",
    "habitability.HUMAN": "the human visitor's bands, each edge read from the human limits file with its own source",
    "habitability.ARMSTRONG_KPA": "read from the human limits file (the Armstrong line)",
    "habitability.INSPIRED_O2_MIN_KPA": "read from the human limits file",
    "habitability.INSPIRED_O2_CHRONIC_KPA": "read from the human limits file",
    "habitability.INSPIRED_O2_ACUTE_KPA": "read from the human limits file",
    "habitability.MASK_MIN_KPA": "the sum of two limits read from the human limits file",
    "habitability.WET_BULB_CRIT_C": "read from the human limits file",
    "habitability.PRESSURE_BAND": "read from the human limits file",
    "habitability.TEMPERATURE_BAND": "read from the human limits file",
    "habitability.DOSE_BAND": "read from the human limits file",
    "habitability.SINGLE_YEAR_DOSE_SV": "read from the human limits file",
    "habitability.O2_HIGH_BAND": "built from the human limits read from the limits file",
    "adaptation_traits.STRESSES": "the names of the five stresses in draw order: structure",
    "adaptation_draw.SHORTFALL_STRESSES": "the names of the stresses scored as a shortfall in K: structure (their numbers are row AD7 of section 6.294)",
    "adaptation_traits.GRADES": "the three grades: structure",
    "adaptation_traits.GRADE_WORDS": "how each grade is worded: text",
    "adaptation_traits.STRESS_WORDS": "how each stress is worded: text",
    "habitability_world.TIER_INDEX": "the colour names numbered: structure",
    "habitability_world.TIER_NAMES": "the colour names: structure",
    "habitability_world.DOMAINS": "the domain names: structure",
    "habitability_world.CORE_DOMAINS": "the domain names: structure",
    "habitability_world.BODY_FIELDS": "the stored column names: structure",
    "habitability_world.SCORE_FIELDS": "the stored column names: structure",
    "habitability_world.LIKELIHOOD_FIELDS": "the names of the two likelihoods: structure",
    "habitability_world.COMPACT_HOSTS": "what a compact host is called: text",
    "habitability_world.MOLAR_KG": "standard molar masses of the stored gases",
    "habitability_world.BALANCE_MOLAR_KG": "the molar mass of the balance gas: a standard molar mass",
    "habitability_world.CARBON_KG_MOL": "the molar mass of carbon",
    "habitability_world.NITROGEN_KG_MOL": "the molar mass of nitrogen",
    "habitability_world.LIQUID_WATER_STATES": "the hydrosphere states that hold liquid water at the surface, a list of names with no number",
}
"""dict: The names of the life code that carry no stand-in value, and why."""


def _rows():
    text = PLAN.read_text()
    block = text.split("<!-- life-standins:begin -->")[1].split("<!-- life-standins:end -->")[0]
    rows = [[cell.strip() for cell in line.strip().strip("|").split("|")] for line in block.strip().splitlines()]
    return [row for row in rows[2:] if len(row) == 10]


def _named():
    return {f"{module}.{name}" for row in _rows() for module, name in NAME.findall(row[4])}


def _life_names():
    names = {f"tuning.{name}" for name in vars(tuning) if name.startswith(TUNING_PREFIXES)}
    for label, module in (("habitability", habitability), ("habitability_world", habitability_world), ("adaptation_traits", adaptation_traits),
                          ("adaptation_draw", adaptation_draw)):
        names |= {f"{label}.{name}" for name in vars(module) if re.fullmatch(r"[A-Z][A-Z0-9_]*", name)}
    return names


def test_the_registry_has_rows():
    assert len(_rows()) >= 30


@pytest.mark.parametrize("row", _rows(), ids=lambda row: row[0])
def test_a_row_names_a_constant_that_exists(row):
    found = NAME.findall(row[4])
    assert found, f"{row[0]} names no module.CONSTANT"
    for module, name in found:
        assert hasattr(MODULES[module], name), f"{row[0]}: {module}.{name} does not exist"


def test_every_life_constant_has_a_row_or_a_reason_to_have_none():
    missing = sorted(_life_names() - _named() - set(NEEDS_NO_ROW))
    assert not missing, f"a life constant with no stand-in row (GEN.725): add it to section 6.18 of gap-filling-plan.md: {missing}"


def test_no_constant_is_both_in_the_registry_and_on_the_list_of_those_that_need_none():
    assert not sorted(_named() & set(NEEDS_NO_ROW))


def test_every_name_on_the_list_of_those_that_need_none_exists():
    for dotted in NEEDS_NO_ROW:
        module, name = dotted.split(".")
        assert hasattr(MODULES[module], name), dotted
