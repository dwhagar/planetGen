"""Loops of the life ledger (GEN.2132, C5): feeding links, loops with their gain, competition and connectivity."""

import pytest

from planetgen.physics import life_air, life_loops


def _reaction(takes, gives):
    return {"takes": takes, "gives": gives}


def test_two_reactions_that_feed_each_other_make_one_loop_of_gain_one():
    reactions = {"make": _reaction({"CO2": 1}, {"CH2O": 1}), "eat": _reaction({"CH2O": 1}, {"CO2": 1})}
    found = life_loops.loops(reactions)
    assert found == [{"reactions": ("eat", "make"), "gain": 1.0, "sign": 1}]


def test_a_loop_that_leaks_has_gain_under_one_and_takes_the_climates_sign():
    reactions = {"make": _reaction({"CO2": 1}, {"CH2O": 1}), "eat": _reaction({"CH2O": 2}, {"CO2": 1})}
    found = life_loops.loops(reactions, climate_sign=-1)
    assert found[0]["gain"] == pytest.approx(0.5)
    assert found[0]["sign"] == -1


def test_a_chain_with_no_return_has_no_loop_and_no_share_in_one():
    reactions = {"a": _reaction({"X": 1}, {"Y": 1}), "b": _reaction({"Y": 1}, {"Z": 1})}
    assert life_loops.loops(reactions) == []
    assert life_loops.connectivity(reactions)["share_in_loop"] == 0.0
    assert life_loops.feeding_links(reactions) == {("a", "b"): 1.0}


def test_each_cycle_is_listed_once_not_once_per_starting_point():
    reactions = {"a": _reaction({"C": 1}, {"A": 1}), "b": _reaction({"A": 1}, {"B": 1}), "c": _reaction({"B": 1}, {"C": 1})}
    found = life_loops.loops(reactions)
    assert len(found) == 1 and found[0]["reactions"] == ("a", "b", "c")


def test_an_acid_base_pair_is_one_food():
    reactions = {"make": _reaction({"CO2": 1}, {"CH2O": 1}), "eat": _reaction({"CH2O": 1}, {"HCO3^-": 1}), "again": _reaction({"CO2": 1}, {"CH2O": 1})}
    assert ("eat", "again") in life_loops.feeding_links(reactions)       # HCO3^- is the same food as CO2


def test_two_that_take_the_same_species_compete():
    reactions = {"a": _reaction({"H2": 1}, {"X": 1}), "b": _reaction({"H2": 2}, {"Y": 1}), "c": _reaction({"O2": 1}, {"Z": 1})}
    assert life_loops.competitors(reactions) == [("a", "b", "H2")]


def test_connectivity_counts_the_reactions_in_the_biggest_loop():
    reactions = {"make": _reaction({"CO2": 1}, {"CH2O": 1}), "eat": _reaction({"CH2O": 1}, {"CO2": 1}), "side": _reaction({"CH2O": 1}, {"CH4": 1})}
    summary = life_loops.connectivity(reactions)
    assert summary["reactions"] == 3 and summary["largest_group"] == ["eat", "make"]
    assert summary["share_in_loop"] == pytest.approx(2 / 3)
    assert life_loops.connectivity({})["share_in_loop"] == 0.0


def test_the_ledgers_own_photosynthesis_and_respiration_close_a_loop_of_gain_one():
    reactions = {name: life_air.REACTIONS[name] for name in ("oxygenic_photosynthesis", "aerobic_respiration")}
    found = life_loops.loops(reactions)
    assert [row["reactions"] for row in found] == [("aerobic_respiration", "oxygenic_photosynthesis")]
    assert found[0]["gain"] == pytest.approx(1.0)


def test_the_whole_ledger_is_one_big_loop_of_most_of_its_reactions():
    summary = life_loops.connectivity(life_air.REACTIONS)
    assert summary["reactions"] == len(life_air.REACTIONS)
    assert summary["share_in_loop"] > 0.5
