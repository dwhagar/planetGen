"""
GEN.428: the draw of a planet's or moon's bulk composition and the mass solved from it (`planetgen.physics.bulk_draw`).
"""

import math
from types import SimpleNamespace

from planetgen.generation.build_record import BuildRecord

import pytest

from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen import tuning
from planetgen.physics import bulk_composition as bc, bulk_draw, comet_ice_budget, bulk_structure, constants, envelope_share
from planetgen.util import draw

from tests.fuzz_support import deterministic_entropy

EARTH_RATIOS = bulk_draw.HostRatios(fe=0.81, si=0.91, al=0.07, ca=0.06, ni=0.045, na=0.0468, k=0.0033, ti=0.0026, cr=0.0117, mn=0.0074, p=0.0072, c_over_o=0.55, y_envelope=0.27, z=0.014)


def _star(**extra):
    fields = dict(metallicity_fe_h=0.0, age=4.5, mass=2e30, galactic_center_dist_ly=26000.0, luminosity=3.8e26, snow_line_au=2.7)
    fields.update(extra)
    return SimpleNamespace(**fields)


def _body(radius_km, icy=False, **extra):
    """A body of the given radius that formed inside the snow line, or (`icy`) well beyond it."""
    fields = dict(radius=radius_km, mass=None, star=_star(), is_moon=False, distance=20.0 if icy else 1.0)
    fields["build"] = BuildRecord(late_core=extra.pop("late_core", False))
    fields.update(extra)
    return SimpleNamespace(**fields)


def test_an_earth_like_star_makes_an_earth_like_core():
    part = bulk_draw.dry_partition(EARTH_RATIOS, 0.081, 0.07, carbon_rock=False)
    assert part.metal + part.rock == pytest.approx(1.0)
    assert 0.27 < part.metal < 0.36
    assert part.rock_feo == pytest.approx(0.081)
    assert part.rock_mg_si == pytest.approx(1.0 / 0.91)


def test_an_iron_rich_star_makes_a_bigger_core():
    rich = bulk_draw.HostRatios(**{**EARTH_RATIOS.__dict__, "fe": 1.2})
    poor = bulk_draw.HostRatios(**{**EARTH_RATIOS.__dict__, "fe": 0.5})
    low = bulk_draw.dry_partition(poor, 0.08, 0.07, False).metal
    high = bulk_draw.dry_partition(rich, 0.08, 0.07, False).metal
    assert low < bulk_draw.dry_partition(EARTH_RATIOS, 0.08, 0.07, False).metal < high


def test_a_mantle_cannot_hold_more_iron_than_the_star_has():
    starved = bulk_draw.HostRatios(**{**EARTH_RATIOS.__dict__, "fe": 0.05})
    part = bulk_draw.dry_partition(starved, 0.18, 0.07, False)
    assert part.rock_feo < 0.18
    assert part.metal == pytest.approx(bulk_draw.dry_partition(starved, 0.18, 0.07, False).metal)
    assert 0.0 <= part.metal < 0.05


def test_carbon_rock_takes_silicon_carbide_and_graphite():
    silicate = bulk_draw.dry_partition(EARTH_RATIOS, 0.08, 0.07, False)
    carbon = bulk_draw.dry_partition(EARTH_RATIOS, 0.08, 0.07, True, graphite_over_rock=0.2)
    assert carbon.rock > silicate.rock - 0.2 and carbon.metal + carbon.rock == pytest.approx(1.0)


def test_a_carbon_rock_holds_no_feo_whatever_feo_is_drawn():
    """GEN.2011: silicon carbide and graphite hold no FeO (as `dry_oxidation.oxidation` says of a carbon star's belt), so the drawn FeO is not used and the iron is all metal; a silicate rock keeps what is drawn."""
    for drawn in (0.02, 0.10, 0.18):
        carbon = bulk_draw.dry_partition(EARTH_RATIOS, drawn, 0.07, True, graphite_over_rock=0.2)
        assert carbon.rock_feo == 0.0
        assert carbon == bulk_draw.dry_partition(EARTH_RATIOS, 0.0, 0.07, True, graphite_over_rock=0.2)
    assert bulk_draw.dry_partition(EARTH_RATIOS, 0.10, 0.07, False).rock_feo == pytest.approx(0.10)
    assert bulk_draw.dry_partition(EARTH_RATIOS, 0.10, 0.07, False).metal < bulk_draw.dry_partition(EARTH_RATIOS, 0.02, 0.07, False).metal


@pytest.mark.parametrize("c_over_o, expected", [(0.5, "silicate"), (0.79, "silicate"), (0.8, "carbide-graphite"), (1.1, "carbide-graphite")])
def test_the_rock_kind_follows_the_stars_c_over_o(c_over_o, expected):
    for origin in (bulk_draw.ROCKY, bulk_draw.ICY):
        for _ in range(3):
            assert bulk_draw.ROCK_KIND_TABLE.draw(origin, {"c_over_o": c_over_o}).name == expected


def test_every_origin_has_exactly_one_rock_kind():
    for origin in (bulk_draw.ROCKY, bulk_draw.ICY):
        for c_over_o in (0.1, 0.79, 0.8, 1.5):
            subject = bulk_draw.pt.Subject(origin, {"c_over_o": c_over_o})
            assert len(bulk_draw.ROCK_KIND_TABLE.passing(subject)) == 1


def test_a_body_is_icy_by_where_it_formed():
    assert bulk_draw.origin_of(_body(6371.0)) == bulk_draw.ROCKY
    assert bulk_draw.origin_of(_body(6371.0, icy=True)) == bulk_draw.ICY
    assert bulk_draw.origin_of(_body(6371.0, formation_distance_au=5.0)) == bulk_draw.ICY
    assert bulk_draw.origin_of(_body(6371.0, icy=True, formation_distance_au=1.0)) == bulk_draw.ROCKY


def test_a_radius_gets_the_mass_its_composition_needs():
    draw.set_run_seed(428)
    for radius in (6371.0, 4000.0, 8000.0, 2000.0):
        body = _body(radius)
        bulk_draw.draw_terrestrial(body, True, False)
        bulk = bc.bulk_fractions(body)
        assert bulk.origin == "drawn" and sum(bulk.shares().values()) == pytest.approx(1.0)
        solved = bulk_structure.structure(bulk, body.mass, x_fe=bulk_draw._x_fe(bulk.rock_feo))
        assert solved.radius_km == pytest.approx(radius, rel=0.02)
        assert body.density == pytest.approx(body.mass / (4 / 3 * math.pi * (radius * 1000) ** 3) / 1000)


def test_an_earth_sized_body_around_a_sun_like_star_weighs_about_an_earth():
    draw.set_run_seed(1)
    masses = []
    for _ in range(40):
        body = _body(6371.0)
        bulk_draw.draw_terrestrial(body, True, False)
        masses.append(body.mass / constants.EARTH_MASS_TO_KG)
    assert 0.7 < sum(masses) / len(masses) < 1.5


def test_a_given_mass_sets_the_radius():
    draw.set_run_seed(2)
    body = _body(6000.0, mass=constants.EARTH_MASS_TO_KG)
    bulk_draw.draw_terrestrial(body, False, True)
    assert body.mass == constants.EARTH_MASS_TO_KG
    assert 5500.0 < body.radius < 7000.0


def test_a_body_given_both_is_worked_back_and_a_radius_alone_is_drawn():
    draw.set_run_seed(3)
    alone = _body(9000.0)
    bulk_draw.draw_terrestrial(alone, True, False)
    assert alone.composition_origin == "drawn"

    both = _body(6371.0, mass=constants.EARTH_MASS_TO_KG)
    bulk_draw.draw_terrestrial(both, True, True)
    assert both.composition_origin == "inverse" and both.mass == constants.EARTH_MASS_TO_KG and both.radius == 6371.0
    assert 0.15 < bc.bulk_fractions(both).dry_core_fraction < 0.6


def test_an_icy_small_body_is_a_porous_heap_of_ice_and_rock():
    draw.set_run_seed(4)
    body = _body(150.0, icy=True)
    bulk_draw.draw_terrestrial(body, True, False)
    bulk = bc.bulk_fractions(body)
    assert bulk.ice > 0.0 and bulk.water >= tuning.ICY_WATER_MASS_FRACTION_FLOOR * 0.01 and 0.0 <= bulk.porosity <= 0.3
    assert body.mass < bulk_structure.SMALL_BODY_MASS_KG
    assert 0.5 < body.density < 3.0


def test_a_compact_remnant_makes_carbon_rock():
    assert bulk_draw.host_ratios(_star(metallicity_fe_h=None)) is bulk_draw.REMNANT_DISK_RATIOS
    body = _body(6371.0, star=_star(metallicity_fe_h=None))
    draw.set_run_seed(6)
    bulk_draw.draw_terrestrial(body, True, False)
    assert body.carbon_rock
    assert body.rock_p2o5_fraction is not None and body.rock_p2o5_fraction > 0.0 and body.rock_na2o_fraction is None     # GEN.1749: the carbon rock holds its phosphorus, none of the other six
    assert body.rock_feo_fraction == 0.0      # GEN.2011: silicon carbide and graphite hold no FeO
    assert body.core_o_fraction == pytest.approx(0.0, abs=1e-3) and body.core_si_fraction > body.core_s_fraction     # the core split at the no-FeO floor (a carbide regime), not at IW-3.5 to IW-1.6 where oxygen and sulfur lead


def test_the_draw_of_the_rocks_feo_is_still_made_for_a_carbon_rock_so_the_stream_does_not_move(monkeypatch):
    """GEN.2011: a carbon body draws its FeO and leaves it unused, so the draws after it are those of a silicate body of the same seed."""
    seen = []
    real = draw.uniform
    monkeypatch.setattr(draw, "uniform", lambda low, high, *args, **kwargs: seen.append((low, high)) or real(low, high, *args, **kwargs))
    draw.set_run_seed(6)
    body = _body(6371.0, star=_star(metallicity_fe_h=None))
    bulk_draw.draw_terrestrial(body, True, False)
    assert body.carbon_rock and tuple(bulk_draw.RANGES["rock_feo"]) in seen


def test_the_same_seed_makes_the_same_body():
    results = []
    for _ in range(2):
        draw.set_run_seed(77)
        body = _body(6371.0)
        bulk_draw.draw_terrestrial(body, True, False)
        results.append((body.mass, body.metal_mass_fraction, body.water_mass_fraction))
    assert results[0] == results[1]


def test_generated_bodies_store_a_composition_that_gives_their_density():
    seen_classes = set()
    for seed in range(8):
        with deterministic_entropy(seed):
            system = StarSystem(system_config=SystemConfig())
        for planet in system.primary.orbiters:
            if not hasattr(planet, "moons"):
                continue
            for body in [planet, *planet.moons]:
                bulk = bc.bulk_fractions(body)
                assert bulk is not None and bulk.origin in bc.ORIGINS
                assert sum(bulk.shares().values()) == pytest.approx(1.0, abs=1e-9)
                assert body.density == pytest.approx(body.mass / (4 / 3 * math.pi * (body.radius * 1000) ** 3) / 1000, rel=1e-9)
                if body.body_type == "g":
                    assert bulk.envelope > 0.0
                else:
                    # GEN.1226: the share of a hydrogen-rich air, else 0; GEN.1323: a planet that captured an envelope stores that one (its air is the envelope)
                    captured = body.build.captured_envelope
                    assert bulk.envelope == pytest.approx(captured or envelope_share.air_share(body)) and body.water_mass_fraction == bulk.water
                    if captured:
                        assert bulk.envelope_helium is not None and bulk.envelope_z is not None
                seen_classes.add(body.planet_class)
    assert len(seen_classes) >= 3


def test_a_rocky_body_adds_the_water_its_nebular_envelope_made():
    """GEN.1748, GEN.1754: the water of the hydrogen envelope a body of 0.2 to 20 Earth masses captured (Young et al. [R5293]) is added to its delivered water, kept or lost; a late core, a moon, a body of under
    0.2 Earth masses and one of over 20 get none, and the run's stream does not move."""
    from planetgen.physics import envelope_capture
    mass = lambda earth: earth * constants.EARTH_MASS_TO_KG
    for earth, extra in ((0.5, {}), (0.5, {"late_core": True}), (0.5, {"is_moon": True}), (1.5, {}), (4.0, {}), (25.0, {}), (0.1, {})):
        body = _body(5000.0, mass=mass(earth), **extra)
        draw.set_run_seed(11)
        base = bulk_draw._rocky_water(_body(5000.0, mass=mass(earth), late_core=True))     # the delivered water alone
        draw.set_run_seed(11)
        water = bulk_draw._rocky_water(body)
        if earth in (0.5, 1.5, 4.0) and not extra:
            start = envelope_capture.start_of(body.mass, 1.0, body.star.mass)
            assert start > 0.0 and water == pytest.approx(base + envelope_capture.nebular_water_fraction(start, bulk_draw.host_ratios(body.star).y_envelope))
        else:
            assert water == pytest.approx(base)


def test_an_icy_bodys_water_tops_out_at_the_condensed_share_of_its_formation_temperature():
    """GEN.950, GEN.1363 part B: the water of an icy body is at most the water share of the solids that its disk temperature condenses (the disk budget, carbon taken out of the water)."""
    from planetgen.physics import disk_condensation
    near = _body(1000.0, icy=True, distance=2.7)    # just beyond the snow line of 2.7 AU: 182 K, water alone
    _, top = bulk_draw._icy_water_range(near)
    carbon, oxygen = bulk_draw.ice_forming_ratios(near.star)       # the test star is [Fe/H] 0 at 4.5 Gyr: more oxygen over its magnesium than the Sun
    assert top == pytest.approx(disk_condensation.water_share_of_solids(181.9, carbon, oxygen), abs=1e-3) and top == pytest.approx(0.431, abs=0.002)
    far = _body(1000.0, icy=True, distance=2.7 * (182.0 / 100.0) ** (1.0 / comet_ice_budget.OUTER_INDEX))   # 100 K: ammonia is in as well
    _, top = bulk_draw._icy_water_range(far)
    assert top == pytest.approx(0.416, abs=0.002)
    farthest = _body(1000.0, icy=True, distance=2.7 * (182.0 / 30.0) ** (1.0 / comet_ice_budget.OUTER_INDEX))   # 30 K: CO2 and methane too
    low, top = bulk_draw._icy_water_range(farthest)
    assert top == pytest.approx(0.378, abs=0.002) and low == tuning.ICY_WATER_MASS_FRACTION_FLOOR


def test_an_icy_body_of_an_oxygen_poor_disk_holds_no_water_and_no_other_ice(monkeypatch):
    """GEN.1363 part B: a disk whose carbon takes all the spare oxygen (C/O above about 1) freezes no water, so an icy body there draws none and the draw does not fail."""
    body = _body(1000.0, icy=True, distance=2.7 * (182.0 / 30.0) ** 2)
    monkeypatch.setattr(bulk_draw, "ice_forming_ratios", lambda star: (3.0, 0.3))
    assert bulk_draw._icy_water_range(body)[1] == 0.0
    assert bulk_draw._water_and_ice(body) == (0.0, 0.0, None)


def test_the_disk_volatile_ratios_of_a_star_are_its_nitrogen_sulfur_and_argon_over_magnesium_over_the_suns():
    """GEN.1372: the ratios `disk_condensation.envelope_enrichments` splits between gas and ice."""
    star = _body(1000.0, icy=True, distance=2.7).star
    nitrogen, sulfur, noble = bulk_draw.disk_volatile_ratios(star)
    assert 0.2 < nitrogen < 5.0 and 0.2 < sulfur < 5.0 and 0.2 < noble < 5.0          # a [Fe/H] 0 star: within a few times the Sun's per magnesium


def test_the_core_light_elements_reach_the_mars_total_and_stay_in_the_clip():
    """GEN.993, stand-in BC18: Earth's cores hold 0.05 to 0.10 of their metal as light elements and Mars's 0.07 to 0.20 [R4833]; the draw covers both and never leaves its clip."""
    with draw.bound(draw.Stream(993)):
        shares = sorted(bulk_draw.core_light_elements() for _ in range(4000))
    low, high = bulk_draw.RANGES["core_light_elements"]
    assert low <= shares[0] and shares[-1] <= high
    assert shares[len(shares) // 2] == pytest.approx(bulk_draw.CORE_LIGHT_MEDIAN, abs=0.005)
    assert sum(0.05 <= s <= 0.10 for s in shares) / len(shares) > 0.4      # the Earth's range
    assert sum(0.15 <= s <= 0.20 for s in shares) / len(shares) > 0.08     # the high half of Mars's range, which the old uniform 0.03 to 0.12 never drew
    assert max(shares) > 0.2

def test_gen1603_a_moon_with_ice_draws_the_other_ices_and_does_not_leave_the_median_to_every_moon(monkeypatch):
    """GEN.1603: a moon that holds its origin had `ice_shares=None`, so every such moon stored the median species; it draws the volatiles as an icy planet does."""
    from planetgen.physics import compaction, moon_composition
    makeup = SimpleNamespace(metal=0.1, rock=0.5, water=0.3, ice=0.1, porosity=0.0, grain_density_kg_m3=2500.0)
    monkeypatch.setattr(moon_composition, "draw_moon", lambda origin, distance_km, system, ice_ratios: makeup)
    monkeypatch.setattr(moon_composition, "mass_from_radius_kg", lambda made, radius: 1.0e20)
    seen = []
    monkeypatch.setattr(bulk_draw, "_store", lambda body, bulk: seen.append(bulk))
    part = bulk_draw.dry_partition(EARTH_RATIOS, 0.08, 0.07, False)
    shares = []
    for seed in range(1, 7):
        body = _body(300.0, icy=True, is_moon=True, primary_mass_kg=1.9e27, moon_disk_system=object())
        with draw.bound(seed):
            bulk_draw._draw_moon(body, "disk", part, False)
        shares.append(seen[-1].ice_shares)
    assert all(share and abs(sum(share.values()) - 1.0) < 1e-9 for share in shares)
    assert len({tuple(sorted(share.items())) for share in shares}) > 1
    makeup.ice, makeup.water = 0.0, 0.4
    with draw.bound(1):
        bulk_draw._draw_moon(_body(300.0, icy=True, is_moon=True, primary_mass_kg=1.9e27, moon_disk_system=object()), "disk", part, False)
    assert seen[-1].ice_shares is None
