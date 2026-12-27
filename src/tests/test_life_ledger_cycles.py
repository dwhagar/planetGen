# tests/test_life_ledger_cycles.py

"""GEN.2127, GEN.2128: the species graph of the life ledger has no orphan, and every loop that stays open is named open on purpose."""

import copy
import json

import pytest

from planetgen.physics import life_air


def test_no_product_is_left_uneaten_and_no_input_is_left_unmade():
    products, inputs = life_air.orphans()
    assert products == [] and inputs == []


def test_the_orphans_of_a_ledger_without_its_closing_tables_are_the_ones_the_audit_found():
    """The C0 orphan report: the products no class reaction eats and the inputs none makes (GEN.2127), before the aliases, supplies and abiotic reactions of GEN.2128."""
    made, eaten = {}, {}
    original = {name: reaction for name, reaction in life_air.REACTIONS.items()
                if name not in ("fermentation_to_acetate", "fermentation_to_hydrogen", "acetate_sulfate_reduction", "aerobic_acetate_oxidation",
                                "ammonium_oxidation_to_nitrite", "aerobic_sulfur_oxidation", "perchlorate_reduction_to_chlorite")}
    for reaction in original.values():
        for species in reaction["gives"]:
            made[species] = True
        for species in reaction["takes"]:
            eaten[species] = True
    assert sorted(set(made) - set(eaten)) == ["Cl^-", "Fe(OH)3", "HCO3^-", "HS^-", "N2O", "NH3", "S", "SO2"]
    assert sorted(set(eaten) - set(made)) == ["C2H2", "CO", "ClO2^-", "ClO4^-", "Fe^2+", "H2", "H2SO4", "NH4^+", "NO2^-"]


def test_an_acid_base_pair_is_one_species_for_the_graph():
    graph = life_air.species_graph()
    assert graph["NH3"] == graph["NH4^+"] and graph["H2S"] == graph["HS^-"] and graph["CO2"] == graph["HCO3^-"]
    assert graph["NH4^+"]["made_by"] and graph["NH4^+"]["eaten_by"]


def test_the_fermenters_of_the_food_web_have_eaters_for_the_acetate_and_the_hydrogen_they_give_off():
    graph = life_air.species_graph()
    assert {"acetoclastic_methanogenesis", "acetate_sulfate_reduction", "aerobic_acetate_oxidation"} <= set(graph["CH3COOH"]["eaten_by"])
    assert {"hydrogenotrophic_methanogenesis", "hydrogen_acetogenesis", "hydrogenotrophic_sulfate_reduction"} <= set(graph["H2"]["eaten_by"])
    assert {"fermentation_to_acetate", "hydrogen_acetogenesis"} <= set(graph["CH3COOH"]["made_by"])
    assert "fermentation_to_hydrogen" in graph["H2"]["made_by"]


def test_chlorite_is_made_by_the_perchlorate_reducers_and_the_acid_world_closes_its_sulfur():
    graph = life_air.species_graph()
    assert "perchlorate_reduction_to_chlorite" in graph["ClO2^-"]["made_by"]
    assert "abiotic:sulfur_dioxide_disproportionation" in graph["SO2"]["eaten_by"] and "abiotic:sulfur_dioxide_disproportionation" in graph["H2SO4"]["made_by"]
    assert "abiotic:nitrous_oxide_photolysis" in graph["N2O"]["eaten_by"]


def test_every_input_no_class_reaction_makes_has_a_registered_abiotic_source():
    """The inputs the class reactions do not make (hydrogen from the rock, ferrous iron, carbon monoxide, acetylene, perchlorate, the acid) each name an abiotic supply or an abiotic reaction."""
    made = {species for reaction in life_air.REACTIONS.values() for species in reaction["gives"]}
    pool = {alias["with"]: species for species, alias in life_air.ALIASES.items()} | {species: alias["with"] for species, alias in life_air.ALIASES.items()}
    abiotic_made = {species for reaction in life_air.ABIOTIC_REACTIONS.values() for species in reaction["gives"]}
    for reaction in life_air.REACTIONS.values():
        for species in reaction["takes"]:
            if species in made or pool.get(species) in made:
                continue
            assert species in life_air.ABIOTIC_SUPPLIES or species in abiotic_made, species


def test_every_open_loop_is_a_real_dead_end_and_is_named_by_design():
    eaten = {species for reaction in list(life_air.REACTIONS.values()) + list(life_air.ABIOTIC_REACTIONS.values()) for species in reaction["takes"]}
    for species, entry in life_air.OPEN_BY_DESIGN.items():
        assert species not in eaten, f"{species} is eaten now, so it is not open by design"
        assert "open" in entry["basis"] and entry["tier"] and entry["tweak"]
    assert "Fe(OH)3" in life_air.OPEN_BY_DESIGN


def _refused(tmp_path, monkeypatch, edit, match):
    with open(life_air.DATA_FILE, encoding="utf-8") as handle:
        document = json.load(handle)
    edit(document)
    path = tmp_path / "life_ledger.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    monkeypatch.setattr(life_air, "DATA_FILE", str(path))
    with pytest.raises(life_air.LifeLedgerError, match=match):
        life_air._load()


def test_an_abiotic_reaction_that_does_not_balance_is_refused(tmp_path, monkeypatch):
    _refused(tmp_path, monkeypatch, lambda d: d["abiotic_reactions"]["nitrous_oxide_photolysis"]["gives"].update({"O2": 2}), "does not balance")


def test_an_alias_of_two_unrelated_species_is_refused(tmp_path, monkeypatch):
    _refused(tmp_path, monkeypatch, lambda d: d["aliases"].update({"CH4": copy.deepcopy(d["aliases"]["NH3"]) | {"with": "O2"}}), "proton or a hydroxide")


def test_an_abiotic_supply_of_an_unknown_supply_is_refused(tmp_path, monkeypatch):
    _refused(tmp_path, monkeypatch, lambda d: d["abiotic_supplies"]["H2"].update({"supply": "no_such_supply"}), "neither a supply")
