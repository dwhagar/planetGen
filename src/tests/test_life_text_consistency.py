"""
GEN.666: the sentences about a world's life state one pace, one chemistry, one set of milestones and ages.

A planet page once said "life based on melanin would evolve at a normal pace" and, a paragraph later, "on a speculative
timeline, life here would evolve at a hyper-accelerated pace ... technological civilization, reached at 80 Myr": the pace
was drawn twice and written by two writers. The generator now draws it once (`life.apply_life_data`), and
`describe.life_facts.resolve` reads every fact into one `LifeFacts` from which every sentence is written. These tests
fail if two sentences of a generated page disagree, and show that the checker itself catches a disagreement.
"""

import itertools
import re

import pytest

from planetgen import tuning
from planetgen.describe import build as describe_build, life_facts, model
from planetgen.describe.quantity import inline_text
from planetgen.generation import evolution
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import life_classes

from tests.fuzz_support import deterministic_entropy

_PACE_LABELS = {life_facts.pace_label(scale): scale for scale in tuning.EVOLUTIONARY_TIMELINES}
_PACE_WORDS = re.compile(r"\b(" + "|".join(re.escape(label) for label in _PACE_LABELS) + r") pace\b")
_STAGE_NAMES = {evolution.stage_name(stage, class_id, grade).lower()
                for stage in evolution.MILESTONE_KEYS for class_id in life_classes.BY_ID for grade in range(4)}


def _bodies(system):
    for planet in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []):
        if planet.body_type == "a":
            continue
        yield planet
        yield from getattr(planet, "moons", ())


_LIFE_ROLES = {"life-class": "life", "life": "life", "timeline": "timeline", "milestone": "timeline"}
"""dict: The blocks of a planet section that carry the life facts (UX.251 split the paragraphs: the class and pace sentence, the colors, the system's age and the
latest milestone), and the paragraph of this test's checks each belongs to."""


def _life_text(body):
    """The life and timeline paragraphs of a body's section, as the page shows them: the life paragraph is the class and pace sentence with the colors, the
    timeline paragraph the system's age with the latest milestone."""
    section = describe_build._planet_section(body)
    blocks = [block for block in section["blocks"] if block["type"] == "prose" and block["role"] in _LIFE_ROLES]
    paragraphs = {}
    for block in blocks:
        paragraph = " ".join(inline_text(sentence) for sentence in block["text"])
        paragraphs[_LIFE_ROLES[block["role"]]] = (paragraphs[_LIFE_ROLES[block["role"]]] + " " + paragraph) if _LIFE_ROLES[block["role"]] in paragraphs else paragraph
    return paragraphs, blocks


def _life_paragraph(facts):
    """The life paragraph the page writes from `facts`: the class and pace sentence, then the colors."""
    return " ".join(inline_text(sentence) for sentence in describe_build._life_class_sentences(facts) + describe_build._life_sentences(facts))


def _timeline_paragraph(facts):
    """The timeline paragraph the page writes from `facts`: the system's age, then the latest milestone."""
    return " ".join(inline_text(sentence) for sentence in describe_build._timeline_sentences(facts) + describe_build._milestone_sentences(facts))


def conflicts(body, paragraphs):
    """What the paragraphs `_life_text` returned for `body` say that its stored life facts do not."""
    found = []
    text = " ".join(paragraphs.values())
    if not body.life_class:
        return [f"life is described on a body with no life class: {text!r}"] if text else []
    said = set(_PACE_WORDS.findall(text))
    expected = set() if body.evolutionary_pace is None else {life_facts.pace_label(body.evolutionary_pace)}
    if said != expected:
        found.append(f"pace: the text says {sorted(said)}, the body has {sorted(expected)}")
    if f"class {body.life_class_id} life" not in text.lower():
        found.append(f"class: {body.life_class_id!r} is not named")
    for other in life_classes.BY_ID:
        if other != body.life_class_id and f"class {other} life" in text.lower():
            found.append(f"class: {other!r} is named on a {body.life_class_id!r} world")
    timeline = paragraphs.get("timeline")
    if timeline is None:
        if body.has_timeline:
            found.append("timeline: the body has one and the page shows none")
        return found
    if not body.has_timeline:
        return found + ["timeline: the page shows one for a body that has none"]
    stage_names = {name for name in _STAGE_NAMES if f"milestone is {name}," in timeline}
    if body.life_stage is None:
        if stage_names or "No milestone has been reached" not in timeline:
            found.append(f"milestone: none was reached and the text says {sorted(stage_names)}")
    else:
        expected_name = evolution.stage_name(body.life_stage, body.life_class_id, body.life_animal_grade or 0).lower()
        if stage_names != {expected_name}:
            found.append(f"milestone: the text says {sorted(stage_names)}, the body reached {expected_name!r}")
        if body.life_milestone_age_gyr > body.life_system_age_gyr + 1e-9:
            found.append("milestone: reached after the system's own age")
        if evolution.stage_text(body.life_stage, body.life_class_id, body.life_animal_grade or 0) not in timeline:
            found.append("milestone: the biosphere text is another stage's")
    return found


def _generated_bodies(count, **overrides):
    for seed in range(count):
        config = SystemConfig()
        for key, value in overrides.items():
            setattr(config, key, value)
        with deterministic_entropy(7000 + seed):
            system = StarSystem(system_config=config)
        yield from (body for body in _bodies(system) if body.life_class)


def test_no_generated_page_contradicts_itself_about_its_life():
    seen = with_timeline = 0
    for overrides in ({"HABITABLE_WORLD": True, "BINARY_SYSTEM": False}, {"HABITABLE_WORLD": True, "INTELLIGENT_LIFE": True},
                      {"INTELLIGENT_LIFE": False}, {"MOONS": True}):
        for body in _generated_bodies(30, **overrides):
            paragraphs, _blocks = _life_text(body)
            assert conflicts(body, paragraphs) == [], (body.name, paragraphs)
            seen += 1
            with_timeline += body.has_timeline
    assert seen > 10 and with_timeline > 5


def test_the_pace_is_a_word_for_how_warm_the_world_is():
    """GEN.750: the pace is the rate factor of the world's temperature (`life_timeline.pace_of`), not a table the star supports."""
    seen = 0
    for body in _generated_bodies(40, HABITABLE_WORLD=True):
        if not body.life_class:
            continue
        assert body.evolutionary_pace in tuning.EVOLUTIONARY_TIMELINES, (body.name, body.evolutionary_pace)
        seen += 1
    assert seen > 5


def test_the_timeline_ages_in_the_page_are_the_stored_ones():
    seen = 0
    for body in _generated_bodies(40, HABITABLE_WORLD=True, INTELLIGENT_LIFE=True):
        if not body.has_timeline:
            continue
        _text, blocks = _life_text(body)
        timeline = [block for block in blocks if block["role"] in ("timeline", "milestone")]
        if not timeline:
            continue
        quantities = [item for block in timeline for sentence in block["text"] for item in sentence if isinstance(item, dict) and "qty" in item]
        expected = [describe_build._gy(body.life_system_age_gyr)]
        if body.life_stage is not None:
            expected.append(describe_build._gy(body.life_milestone_age_gyr))
        assert quantities == expected
        seen += 1
    assert seen > 3


# --- every combination of the facts is worded from them alone ----------------------------------------------------

def _facts(scale, class_id, stage, system_age=13.8, milestone_age=0.08, with_timeline=True):
    timeline = None
    if with_timeline:
        timeline = life_facts.Timeline(
            system_age, stage, None if stage is None else evolution.stage_name(stage, class_id).lower(),
            None if stage is None else milestone_age, None if stage is None else evolution.stage_text(stage, class_id))
    row = life_classes.describe(class_id)
    return life_facts.LifeFacts("planet", class_id, row.name.split(":")[0], None if scale is None else life_facts.pace_label(scale),
                                tuple(row.life["reflection_spectrum_visible"]),
                                tuple(row.life["reflection_spectrum_non_visible"]), timeline)


@pytest.mark.parametrize("scale, class_id", list(itertools.product(tuning.EVOLUTIONARY_TIMELINES, sorted(life_classes.BY_ID))))
def test_the_pace_is_worded_once_and_the_timeline_follows_it(scale, class_id):
    for stage in (None, *evolution.MILESTONE_KEYS):
        facts = _facts(scale, class_id, stage)
        life = _life_paragraph(facts)
        timeline = _timeline_paragraph(facts)
        assert _PACE_WORDS.findall(life) == [life_facts.pace_label(scale)]
        assert _PACE_WORDS.findall(timeline) == [], "the timeline says no pace of its own"
        assert timeline.startswith("The system is about 13.8 Gyr old.")


def test_a_world_with_no_pace_says_none_and_the_timeline_does_not_refer_to_one():
    facts = _facts(None, "3b", "first_producers")
    life = _life_paragraph(facts)
    timeline = _timeline_paragraph(facts)
    assert "pace" not in life and "at that pace" not in timeline


def test_no_life_is_no_sentence():
    assert describe_build._life_sentences(None) == [] and describe_build._life_class_sentences(None) == []


def test_an_anoxygenic_world_is_not_told_it_puts_oxygen_in_its_water():
    facts = _facts("normal", "2", "first_producers")
    timeline = _timeline_paragraph(facts)
    assert "make no oxygen" in timeline and "putting oxygen" not in timeline and "releasing oxygen" not in timeline


# --- the checker itself ----------------------------------------------------------------------------------------

def _a_world_with_a_timeline():
    for body in _generated_bodies(60, HABITABLE_WORLD=True, INTELLIGENT_LIFE=True):
        paragraphs, _blocks = _life_text(body)
        if body.has_timeline and body.life_stage is not None and "timeline" in paragraphs:
            return body, paragraphs
    pytest.fail("no generated world with a timeline")


def test_the_checker_catches_a_changed_pace_milestone_class_or_missing_timeline():
    body, paragraphs = _a_world_with_a_timeline()
    assert conflicts(body, paragraphs) == []
    label = life_facts.pace_label(body.evolutionary_pace)
    other = next(name for name in _PACE_LABELS if name != label)
    assert conflicts(body, {**paragraphs, "life": paragraphs["life"].replace(f"{label} pace", f"{other} pace")})
    assert conflicts(body, {**paragraphs, "timeline": paragraphs["timeline"] + f" It runs at a {other} pace."})
    name = evolution.stage_name(body.life_stage, body.life_class_id, body.life_animal_grade or 0).lower()
    wrong = next(n for n in _STAGE_NAMES if n != name)
    assert conflicts(body, {**paragraphs, "timeline": paragraphs["timeline"].replace(f"is {name},", f"is {wrong},")})
    swapped = next(c for c in life_classes.BY_ID if c != body.life_class_id)
    assert conflicts(body, {**paragraphs, "life": paragraphs["life"].replace(
        f"Class {body.life_class_id} life", f"Class {swapped} life")})
    assert conflicts(body, {"life": paragraphs["life"]})


def test_a_describe_document_of_a_generated_system_is_still_a_checked_document():
    with deterministic_entropy(7001):
        system = StarSystem(system_config=SystemConfig())
    from planetgen.describe import describe
    model.check(describe(system))
