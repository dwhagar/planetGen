# tests/test_describe.py

"""
`planetgen.describe` (UX.104): the Document of a star system.

The Document must hold everything the old per-class text carried (every fact
key, the same overview sentences), be the same whether it is built from a
fresh system or one rebuilt from the database, be plain JSON, and carry no
Markdown or HTML.
"""

import concurrent.futures
import json
import multiprocessing
import os
import zlib

import pytest

from planetgen import tuning
from planetgen.db import store
from planetgen.describe import describe, model
from planetgen.describe import build
from planetgen.describe.quantity import display_value, inline_text
from planetgen.generation.config import SystemConfig
from planetgen.generation.phenomena.compact_remnant import BlackHole, NeutronStar
from planetgen.generation import stellar_object
from planetgen.generation.system import StarSystem
from planetgen.physics import habitability, protection, regional_temperature
from planetgen.util import draw, ladders
from planetgen.util.format import format_quantity

_VARIANTS = [
    dict(BINARY_SYSTEM=False, MOONS=True, COMETS=True, ASTEROID_BELT=True),
    dict(BINARY_SYSTEM=True, WIDE_BINARY=False, MOONS=True, COMETS=True),
    dict(BINARY_SYSTEM=True, WIDE_BINARY=True, COMETS=True, MOONS=True),
    dict(BINARY_SYSTEM=False, HABITABLE_WORLD=True, INTELLIGENT_LIFE=True),
    dict(BINARY_SYSTEM=False, STAR_TYPE="M2VII"),
    dict(BINARY_SYSTEM=False, STAR_TYPE="K1III", AGE="old"),
    dict(BINARY_SYSTEM=False, PLANETS=False),
]

_LADDER_BY_KIND = {ladder.quantity: ladder for ladder in ladders.LADDERS}
_MARKUP = ("**", "<sup>", "</", "{{", "}}", "'''", "[[", "]]", "|---", "&amp;")


def _config(**overrides):
    config = SystemConfig()
    for key, value in overrides.items():
        setattr(config, key, value)
    return config


POOL_SIZE = 8
"""int: The most systems of one variant a test reads (`_systems(8)`)."""

_pool = {}


def _build_variant(overrides):
    """The first `POOL_SIZE` systems of a variant, drawn one after the other from the variant's seed."""
    draw.set_run_seed(zlib.crc32(repr(sorted(overrides.items())).encode()) & 0xFFFF)
    return [StarSystem(system_config=_config(**overrides)) for _ in range(POOL_SIZE)]


def _variant_systems(overrides):
    """
    The first `POOL_SIZE` systems of a variant, kept for the process (TEST.788). Every test of the file reads the same systems of each variant again
    (`_systems(n)` is the first n of that run, and `describe` draws nothing and changes nothing: the document of a system is the same when it is asked for again,
    and of a system that was made before or after others were described, and of one that went through `pickle`), so they are made once instead of by each test
    that reads them. No test of the file changes a system it is given.
    """
    key = repr(sorted(overrides.items()))
    if key not in _pool:
        _pool[key] = _build_variant(overrides)
    return _pool[key]


def _systems(count=3):
    """The first `count` systems of each variant; the variants not made yet are made by forked workers at the same time (each draws from its own seed)."""
    missing = [overrides for overrides in _VARIANTS if repr(sorted(overrides.items())) not in _pool]
    if len(missing) > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(WORKERS, len(missing)), mp_context=multiprocessing.get_context("fork")) as workers:
            for overrides, systems in zip(missing, workers.map(_build_variant, missing)):
                _pool[repr(sorted(overrides.items()))] = systems
    for overrides in _VARIANTS:
        for system in _variant_systems(overrides)[:count]:
            yield overrides, system


def _plain(inline):
    """An inline list as the ladders would write it (only for the kinds that have a ladder)."""
    out = []
    for item in inline:
        if isinstance(item, str):
            out.append(item)
        elif "qty" in item:
            out.append(format_quantity(_LADDER_BY_KIND[item["qty"]["kind"]], display_value(item["qty"])))
        elif "strong" in item:
            out.append(item["strong"])
        elif "swatch" in item:
            out.append(item["swatch"]["word"])
        else:
            out.append(item["name"])
    return "".join(out)


def _fact_keys(section):
    return {row["key"] for block in section["blocks"] if block["type"] == "facts" for row in block["rows"]}


def _all_sections(document):
    return list(model.sections(document))


@pytest.mark.parametrize("overrides", _VARIANTS)
def test_every_variant_gives_a_checked_json_document(overrides):
    for system in _variant_systems(overrides)[:4]:
        document = describe(system)
        model.check(document)
        assert json.loads(json.dumps(document, allow_nan=False)) == document


WORKERS = min(4, os.cpu_count() or 1)
"""int: TEST.788: how many systems of a seeded sweep are made at the same time."""


def _each_seed(function, seeds, *extra):
    """`[function(seed, *extra) for seed in seeds]`, the seeds made by forked workers (each system draws from the seed it sets itself, so they are the same systems
    as one after another, and an assertion inside a worker reaches the test)."""
    with concurrent.futures.ProcessPoolExecutor(max_workers=WORKERS, mp_context=multiprocessing.get_context("fork")) as pool:
        return list(pool.map(function, seeds, *([extra_value] * len(seeds) for extra_value in extra)))


def _remnant_described(seed, remnant_class, kind):
    draw.set_run_seed(seed)
    config = SystemConfig()
    remnant = remnant_class(config)
    document = describe(StarSystem(system_config=config, compact_remnant=remnant))
    model.check(document)
    section = next(s for s in model.sections(document) if s["kind"] == kind)
    assert _TABLE_KEYS[kind] <= _fact_keys(section)
    text = " ".join(inline_text(sentence) for block in section["blocks"] if block["type"] == "prose"
                    for sentence in block["text"])
    assert "white dwarf" not in text and "main sequence" not in text
    overview = " ".join(inline_text(sentence) for sentence in document["sections"][0]["blocks"][0]["text"])
    assert "heliosphere" not in overview and "0 km" not in overview


@pytest.mark.parametrize("remnant_class, kind", [(BlackHole, "black-hole"), (NeutronStar, "neutron-star")])
def test_a_system_anchored_by_a_compact_remnant_is_described_as_one(remnant_class, kind):
    _each_seed(_remnant_described, range(6), remnant_class, kind)


def _black_hole_told(seed):
    draw.set_run_seed(seed)
    config = SystemConfig()
    hole = BlackHole(config)
    section = next(s for s in model.sections(describe(StarSystem(system_config=config, compact_remnant=hole)))
                   if s["kind"] == "black-hole")
    text = " ".join(inline_text(sentence) for block in section["blocks"] if block["type"] == "prose"
                    for sentence in block["text"])
    if hole.mass_class == "supermassive":
        assert "center of the galaxy" in text
    else:
        assert ("collapsed core" in text) or ("intermediate-mass" in text)
        assert ("accretion disk of infalling matter" in text) == bool(hole.has_accretion_disk)


def test_a_black_hole_says_how_it_formed_and_whether_it_feeds():
    _each_seed(_black_hole_told, range(12))


def _pulsar_named(seed):
    draw.set_run_seed(seed)
    config = SystemConfig()
    config.POPULATION = "young"    # a young population's neutron stars still pulse (GEN.553); an old one's do not
    star = NeutronStar(config)
    section = next(s for s in model.sections(describe(StarSystem(system_config=config, compact_remnant=star)))
                   if s["kind"] == "neutron-star")
    text = " ".join(inline_text(sentence) for block in section["blocks"] if block["type"] == "prose"
                    for sentence in block["text"])
    expected = {"magnetar": "It is a magnetar", "non-pulsing": "no longer sweeps"}.get(
        star.pulsar_type, f"It is a {star.pulsar_type} pulsar")
    assert expected in text
    return star.pulsar_type


def test_a_neutron_star_names_its_pulsar_type():
    assert len(set(_each_seed(_pulsar_named, range(60)))) >= 2


def test_no_markup_reaches_the_document():
    for _overrides, system in _systems(2):
        for item in model.walk_inline(describe(system)):
            strings = [item] if isinstance(item, str) else [value for value in item.values() if isinstance(value, str)]
            for text in strings:
                assert not any(mark in text for mark in _MARKUP), text


_TABLE_KEYS = {
    "star": {"type", "radius", "mass", "temp", "lum", "hab", "orbit", "loc"},
    "planet": {"class", "distance", "period", "speed", "radius", "gravity"},
    "close-pair": {"type", "mass", "lum", "hab", "separation", "mutual_orbit", "orbit", "loc"},
    "wide-pair": {"separation", "eccentricity", "mutual_orbit", "wobble", "primary_limit", "secondary_limit"},
    "black-hole": {"type", "mass", "event_horizon", "spin", "disk", "orbit", "loc"},
    "neutron-star": {"type", "mass", "radius", "spin_period", "magnetic_field", "surface_temp", "orbit", "loc"},
}
"""dict: The fact keys each kind of section carries (the rows of the data tables the pages have always shown)."""


def test_every_table_row_has_a_fact():
    """The facts of each section cover the rows the pages' data tables carry."""
    for _overrides, system in _systems():
        document = describe(system)
        by_title = {}
        for section in model.sections(document):
            by_title.setdefault((section["kind"], section["title"]), section)
        for star in system.stars:
            keys = _fact_keys(by_title[("star", star.name)])
            assert _TABLE_KEYS["star"] <= keys, star.name
        if system.binary_type == "close":
            pair = next(s for s in _all_sections(document) if s["kind"] == "pair")
            assert _TABLE_KEYS["close-pair"] <= _fact_keys(pair)
        if system.binary_type == "wide":
            pair = next(s for s in _all_sections(document) if s["kind"] == "pair")
            assert _TABLE_KEYS["wide-pair"] <= _fact_keys(pair)
        bodies = list(system.primary.orbiters) + list((system.secondary.orbiters if system.secondary else []))
        for body in bodies:
            if body.body_type == "a":
                continue
            assert _TABLE_KEYS["planet"] <= _fact_keys(by_title[("planet", body.name)]), body.name
            for moon in body.moons:
                assert _TABLE_KEYS["planet"] <= _fact_keys(by_title[("moon", moon.name)]), moon.name


def test_every_body_has_a_section_in_page_order():
    for _overrides, system in _systems():
        document = describe(system)
        titles = [(s["kind"], s["title"]) for s in model.sections(document)]
        expected = [body.name for body in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []) if body.body_type != "a"]
        planets = [title for kind, title in titles if kind == "planet"]
        assert sorted(planets) == sorted(expected)
        moons = sorted(moon.name for body in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []) if body.body_type != "a"
                       for moon in body.moons)
        assert sorted(title for kind, title in titles if kind == "moon") == moons
        belts = [body for body in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []) if body.body_type == "a"]
        assert sum(kind == "belt" for kind, _ in titles) == len(belts)
        assert sum(kind == "comet" for kind, _ in titles) == len(system.comets) + len(system.secondary_comets)


def test_the_overview_keeps_the_old_summary_but_counts_worlds_by_their_rating():
    """GEN.220: the heliosphere and edge sentences close the overview (UX.253 put them in plain words); the habitable line counts overall Green or Blue."""
    for _overrides, system in _systems():
        overview = describe(system)["sections"][0]["blocks"][0]
        assert overview["role"] == "overview"
        text = [_plain(sentence) for sentence in overview["text"]]
        assert any("holds on out to" in sentence for sentence in text[-2:])
        count = build._habitable_count(system)
        line = {0: "There are no habitable worlds in this system.",
                1: "There is 1 habitable world in the system."}.get(
            count, f"There are {count} habitable worlds in the system.")
        assert text.count(line) == 1 and not any("class M" in sentence for sentence in text)


def test_a_world_counts_as_habitable_by_its_overall_tier(monkeypatch):
    for _overrides, system in _systems():
        bodies = [body for planet in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []) if planet.body_type != "a"
                  for body in (planet, *planet.moons)]
        expected = sum(1 for body in bodies if body.habitability_world() is not None
                       and habitability.tier(protection.rating(*body.habitability_world())["overall"])
                       in ("Blue", "Green"))
        assert build._habitable_count(system) == expected
    monkeypatch.setattr(habitability, "POTENTIALLY_HABITABLE_TIERS", ())
    assert all(build._habitable_count(system) == 0 for _overrides, system in _systems())


def test_the_life_sentences_are_short_and_plain():
    """GEN.221: one sentence for the life class (and the pace), one each for what the life looks like."""
    seen = 0
    for _overrides, system in _systems(4):
        document = describe(system)
        for body in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []):
            if body.body_type == "a" or not body.life_class:
                continue
            section = next(s for s in model.sections(document) if s["title"] == body.name)
            life = [_plain(sentence) for block in section["blocks"] if block["type"] == "prose" and block["role"] in ("life-class", "life")
                    for sentence in block["text"]]
            assert life and f"class {body.life_class}{body.life_class_variant or ''} life" in life[0].lower() and "could arise" not in life[0]
            assert all(len(sentence) < 160 and "suitable for the development" not in sentence for sentence in life)
            seen += 1
    assert seen > 0


def test_an_airless_body_has_a_zero_pressure_fact_and_no_atmosphere_block():
    found = False
    for _overrides, system in _systems(6):
        for section in model.sections(describe(system)):
            if section["kind"] not in ("planet", "moon"):
                continue
            rows = {row["key"]: row for block in section["blocks"] if block["type"] == "facts" for row in block["rows"]}
            if "pressure" not in rows:
                continue
            pressure = display_value(rows["pressure"]["value"][0]["qty"])
            has_air = any(block["type"] == "composition" and block["label"] == "Atmosphere" for block in section["blocks"])
            assert (pressure > 0) == has_air
            found |= pressure == 0
    assert found


def test_a_gas_giant_carries_its_depth_sentences_with_quantities():
    """A giant with a liquid-metal level names a length, a temperature and a pressure; an ice giant has no such level (GEN.1935, `test_gas_giant_depth`) and its depth sentences carry the length and the pressure only (the first giants of the sample are ice giants; the metallic case is built in `test_gas_giant_depth.test_the_sentences_of_a_gas_giant_state_its_own_level`)."""
    seen = []
    for _overrides, system in _systems(4):
        for section in model.sections(describe(system)):
            blocks = [b for b in section["blocks"] if b["type"] == "prose" and b["role"] == "depth"]
            if blocks:
                seen.append({item["qty"]["kind"] for item in model.walk_inline(blocks) if isinstance(item, dict) and "qty" in item})
    assert seen, "no gas giant generated"
    assert all(kinds in ({"length", "pressure"}, {"length", "temperature", "pressure"}) for kinds in seen), seen


@pytest.mark.parametrize("overrides", _VARIANTS[:4])
def test_a_stored_system_is_described_like_the_generated_one(mysql_config, overrides):
    """What the page shows comes from rows; it must say what the fresh object says (ids aside)."""
    def normal(node):
        """Without object references (not yet known to a fresh system) and with floats rounded to the
        precision the database column keeps."""
        if isinstance(node, dict):
            return {key: normal(value) for key, value in node.items() if key != "ref"}
        if isinstance(node, list):
            return [normal(item) for item in node]
        if isinstance(node, float):
            return float(f"{node:.9g}")
        return node

    draw.set_run_seed(zlib.crc32(repr(sorted(overrides.items())).encode()) & 0xFFFF)
    conn = store.get_connection(mysql_config)
    try:
        for _ in range(3):
            config = _config(**overrides)
            system = StarSystem(system_config=config)
            with conn:
                system_id = store.insert_star_system(conn, system, config)
            loaded = store.load_star_system(conn, system_id)
            assert normal(describe(loaded)) == normal(describe(system))
    finally:
        conn.close()


def test_a_scored_rocky_body_carries_its_six_ratings_as_the_paragraph_says_them():
    seen = 0
    for _overrides, system in _systems(4):
        document = describe(system)
        for body in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []):
            if body.body_type == "a":
                continue
            for part in [body, *body.moons]:
                section = next(s for s in model.sections(document) if s["title"] == part.name)
                blocks = [b for b in section["blocks"] if b["type"] == "ratings"]
                scored = part.habitability_world()
                assert bool(blocks) == (scored is not None)
                if not blocks:
                    continue
                block = blocks[0]
                assert [row["domain"] for row in block["rows"]] == list(habitability.DOMAINS)
                regions = {field: getattr(part, field, None) for field in regional_temperature.FIELDS}
                result = protection.rating(*scored, regions=regions)
                assert [(row["domain"], row["tier"], row["score"]) for row in block["rows"]] == [
                    (row["domain"], row["tier"], row["score"]) for row in result["rows"]]
                assert [_plain(row["text"]) for row in block["rows"]] == [row["text"] for row in result["rows"]]
                assert block["overall"]["score"] == result["overall"]
                seen += 1
    assert seen


def test_the_star_sentence_is_two_short_sentences_and_makes_no_claim_about_the_universe():
    """GEN.221: the age and lifespan, then what the class means for life (one sentence each)."""
    seen = 0
    for _overrides, system in _systems(6):
        document = describe(system)
        for section in model.sections(document):
            if section["kind"] != "star":
                continue
            star = next(s for s in system.stars if s.name == section["title"])
            summary = [block for block in section["blocks"] if block["type"] == "prose" and block["role"] == "summary"]
            text = " ".join(_plain(sentence) for block in summary for sentence in block["text"])
            assert text.startswith("The star is about ") and "in the universe" not in text and "approximately" not in text
            if star.yerkes_class == "V" and stellar_object.supported_evolutionary_scales(star):
                assert build.LIFESPAN_SENTENCES[stellar_object.supported_evolutionary_scales(star)[-1]] in text
                assert text.count(". ") >= 1
            seen += 1
    assert seen > 0


def test_the_timeline_is_written_from_the_stored_state_with_the_ladders():
    seen = 0
    for _overrides, system in _systems(8):
        document = describe(system)
        for body in system.primary.orbiters + (system.secondary.orbiters if system.secondary else []):
            if body.body_type == "a" or not body.has_timeline:
                continue
            section = next(s for s in model.sections(document) if s["title"] == body.name)
            block = next((b for b in section["blocks"] if b["type"] == "prose" and b["role"] == "timeline"), None)
            if block is None:
                continue
            text = " ".join(_plain(sentence) for sentence in block["text"])
            assert "Billion Years" not in text and "Million Years" not in text and "speculative" not in text and "would" not in text
            seen += 1
    assert seen > 0


def test_a_young_star_read_back_from_the_database_is_still_named_a_young_star():
    """TEST.728: `stars.state` and `stars.decay_age_yr` are columns, not serialized fields; a star rebuilt from its row lost them, so a sky text named it by its spectral letter
    ("an M-type star") where the generated star said "a young star". The variants' seeds came from `hash()`, which differs from one process to the next, so only some runs met it."""
    from planetgen.generation.star import Star
    from planetgen.physics import sky_view
    star = Star(system_config=SystemConfig())
    star.state, star.decay_age_yr = "pre-main-seq", None
    rebuilt = Star.from_dict(star.to_dict(), SystemConfig())
    assert rebuilt.state is None            # to_dict carries no state: the stored column does
    data = star.to_dict()
    data.update(state="pre-main-seq", decay_age_yr=None)
    assert Star.from_dict(data, SystemConfig()).state == "pre-main-seq"
    assert sky_view.kind_of(Star.from_dict(data, SystemConfig())) == "young star"
    data.update(state="white-dwarf", decay_age_yr=3.0e9)
    assert Star.from_dict(data, SystemConfig()).decay_age_yr == 3.0e9
