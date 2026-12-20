"""GEN.96: generation directives -- parsing, the redraw loop, the Generate page."""
import pytest

from planetgen.generation import directives
from planetgen.util import draw
from planetgen.web import generate_page


class _Star:
    def __init__(self, type_, yerkes="V"):
        self.type, self.yerkes_class = type_, yerkes


class _System:
    def __init__(self, type_, hab=0, yerkes="V"):
        self.star, self.habitable_class_count = _Star(type_, yerkes), hab


class _Entry:
    def __init__(self, *args, **kwargs):
        self.star_system = _System(*args, **kwargs)


class _Sector:
    def __init__(self, entries):
        self.entries = entries


def test_parse_reads_each_kind_and_keeps_the_larger_repeat():
    d = directives.parse(["systems>=5", "habitable >= 2", "type:g>=3", "type:WD>=1", "systems>=7"])
    assert d.minimums == {"systems": 7, "habitable": 2, "type:G": 3, "type:wd": 1}


@pytest.mark.parametrize("text", ["systems=5", "type:Z>=1", "planets>=2", "systems>=-1", "",
                                  "type:>=1", "TYPE:>=3", "type: >= 2"])       # GEN.2059: no star type was taken, and no sector could meet it
def test_parse_refuses_what_it_cannot_read(text):
    with pytest.raises(directives.DirectiveError):
        directives.parse([text])


def test_digest_ignores_order():
    assert directives.parse(["systems>=5", "habitable>=1"]).digest() == directives.parse(
        ["habitable>=1", "systems>=5"]).digest()


def test_measure_counts_systems_habitable_and_types():
    sector = _Sector([_Entry("G2", hab=1), _Entry("K5", hab=2), _Entry("G0"), _Entry("D", yerkes="D")])
    got = directives.measure(sector)
    assert got["systems"] == 4 and got["habitable"] == 3
    assert got["type:G"] == 2 and got["type:K"] == 1 and got["type:wd"] == 1


def test_no_directive_is_one_draw():
    calls = []
    sector, outcome = directives.generate(directives.Directive(), lambda: calls.append(1) or _Sector([]))
    assert len(calls) == 1 and outcome.status == directives.MET_NATURALLY


def test_redraws_until_met_and_is_repeatable():
    seed = bytes(range(16))

    def build():
        return _Sector([_Entry("G2") for _ in range(draw.randint(0, 6))])

    d = directives.parse(["systems>=5"])
    results = []
    for _ in range(2):
        with draw.bound(1234):
            results.append(directives.generate(d, build, galaxy_seed=seed, address=(3, 0, 1)))
    for sector, outcome in results:
        assert len(sector.entries) >= 5 and outcome.status in (directives.MET_NATURALLY, directives.MET_AFTER_ATTEMPTS)
    assert len(results[0][0].entries) == len(results[1][0].entries)
    assert results[0][1].attempts == results[1][1].attempts


def test_unmet_keeps_the_closest_draw():
    sizes = iter([1, 3, 2, 3])
    sector, outcome = directives.generate(
        directives.parse(["systems>=9"]), lambda: _Sector([_Entry("G2")] * next(sizes)), max_attempts=4)
    assert outcome.status == directives.UNMET and outcome.attempts == 4
    assert len(sector.entries) == 3 and outcome.missed == {"systems": (9, 3)}
    assert "systems 3/9" in outcome.describe()


def test_generate_page_builds_directive_argv():
    assert generate_page.directive_argv({"directive_systems": "5", "directive_type_g": "2", "directive_habitable": ""}) == [
        "--directive", "systems>=5", "--directive", "type:G>=2"]
    with pytest.raises(generate_page.FormError):
        generate_page.directive_argv({"directive_systems": "-3"})


def test_a_habitable_minimum_missed_for_k_draws_takes_the_forced_fill_and_says_so():
    """GEN.180: a directive that drawing cannot meet is met by the forced fill, marked met_forced."""
    counts = []

    def build_forced(count):
        counts.append(count)
        return _Sector([_Entry("G2", hab=1) for _ in range(count)])

    sector, outcome = directives.generate(
        directives.parse(["habitable>=4"]), lambda: _Sector([_Entry("G2", hab=0)] * 2), max_attempts=5,
        build_forced=build_forced)
    assert outcome.status == directives.MET_FORCED and counts == [4] and outcome.missed == {}
    assert len(sector.entries) == 4 and "a fill asked for a habitable world" in outcome.describe() and "met_forced" in outcome.describe()
    assert outcome.attempts == 6, "the K draws, then the forced one"


def test_the_forced_fill_is_not_tried_when_the_draws_met_it_or_for_other_minimums():
    forced = []
    build = lambda: _Sector([_Entry("G2", hab=1)] * 3)       # noqa: E731
    sector, outcome = directives.generate(directives.parse(["habitable>=2"]), build, build_forced=forced.append)
    assert outcome.status == directives.MET_NATURALLY and not forced
    sector, outcome = directives.generate(directives.parse(["systems>=9"]), build, max_attempts=3, build_forced=forced.append)
    assert outcome.status == directives.UNMET and not forced, "only habitable worlds can be forced"


def test_a_forced_fill_that_still_misses_another_minimum_is_unmet_with_the_nearest_draw():
    sector, outcome = directives.generate(
        directives.parse(["habitable>=2", "systems>=9"]), lambda: _Sector([_Entry("G2")] * 3), max_attempts=2,
        build_forced=lambda count: _Sector([_Entry("G2", hab=1)] * count))
    assert outcome.status == directives.UNMET and "habitable" not in outcome.missed
    assert outcome.missed == {"systems": (9, 2)} and len(sector.entries) == 2, "the forced sector is nearer"


def test_the_forced_fill_is_repeatable_for_a_seed():
    seed = bytes(range(16))

    def build_forced(count):
        return _Sector([_Entry("G2", hab=1) for _ in range(count + draw.randint(0, 3))])

    sizes = []
    for _ in range(2):
        with draw.bound(99):
            sector, outcome = directives.generate(
                directives.parse(["habitable>=3"]), lambda: _Sector([_Entry("G2")]), galaxy_seed=seed,
                address=(1, 2, 3), max_attempts=3, build_forced=build_forced)
        sizes.append(len(sector.entries))
        assert outcome.status == directives.MET_FORCED
    assert sizes[0] == sizes[1]


def test_the_compound_poisson_tail_matches_the_tables_of_the_design_note():
    """sampling-backfill-and-resume.md 8.1: P(at least N habitable worlds) at 6.3 and 2.0 expected systems."""
    note = (0.7551, 0.1896, 0.0380, 0.0120, 0.0040, 0.0010)    # the note's 6,000 systems, before epoch 121 (GEN.1245)
    assert directives._compound_poisson_tail(6.3, 3, note) == pytest.approx(0.327, abs=0.003)
    assert directives._compound_poisson_tail(6.3, 5, note) == pytest.approx(0.104, abs=0.003)
    assert directives._compound_poisson_tail(2.0, 2, note) == pytest.approx(0.155, abs=0.003)
    assert directives._compound_poisson_tail(0.35, 1, note) == pytest.approx(0.082, abs=0.003)
    assert directives._poisson_tail(6.3, 0) == 1.0 and directives._poisson_tail(0.0, 1) == 0.0
    assert directives._poisson_tail(6.3, 500) == 0.0, "an underflowing tail ends, it does not loop"


@pytest.mark.parametrize("minimums, systems, mean, quoted", [
    (["systems>=5"], 3, None, "systems >= 5 cannot be met in a sector of 3 systems"),
    (["habitable>=60"], 1, None, "habitable >= 60 cannot be met"),
    (["type:G>=40"], 10, None, "type:G >= 40 cannot be met"),
    (["systems>=500"], None, 6.3, "about 6.3 systems"),
])
def test_an_impossible_request_is_refused_with_the_reason(minimums, systems, mean, quoted):
    reason = directives.impossible(directives.parse(minimums), systems=systems, mean=mean)
    assert reason and quoted in reason and "raise the number of systems" in reason


@pytest.mark.parametrize("minimums, systems, mean", [
    (["systems>=5"], 5, None), (["habitable>=2"], 1, None), (["habitable>=10"], None, 6.3),
    (["systems>=5"], None, 0.35), (["type:wd>=3", "habitable>=3"], 4, None), ([], 1, None)])
def test_a_request_a_sector_can_reach_is_not_refused(minimums, systems, mean):
    assert directives.impossible(directives.parse(minimums), systems=systems, mean=mean) is None
    assert directives.impossible(directives.parse(["systems>=5000"])) is None, "no count known: nothing is judged"


def test_the_command_line_refuses_an_impossible_directive_before_drawing(capsys, monkeypatch):
    from planetgen.cli import generate as generate_cli
    for argv, quoted in ((["sector", "--num-systems", "3", "--directive", "systems>=9", "--estimate-only"],
                          "systems >= 9 cannot be met in a sector of 3 systems"),
                         (["sectors", "--shell", "1", "--directive", "systems>=99999", "--estimate-only"],
                          "cannot be met")):
        monkeypatch.setattr("sys.argv", ["planetgen", *argv])
        with pytest.raises(SystemExit) as stopped:
            generate_cli.main()
        assert stopped.value.code == 2
        assert quoted in capsys.readouterr().err


def _densest_mean():
    """The mean a galaxy or sectors run is judged at (`cli.generate._impossible_directive`): the densest sector of the model."""
    from planetgen import tuning
    from planetgen.galaxy.sector import SpaceSector
    return SpaceSector("directive check").expected_system_count() * tuning.PEAK_RELATIVE_DENSITY


@pytest.mark.timeout(60)
def test_both_tails_answer_at_the_galaxys_densest_mean():
    """GEN.2056: at the densest mean (about 1,000) the first term of a small minimum underflows; the plain tail looped on a total of
    0.0 for ever. Each answers 1 under the mean and 0 far over it, and the loop's own answer near the mean is untouched."""
    mean = _densest_mean()
    assert mean > 745.0, "the case this test is for: exp(-mean) underflows"
    assert directives._poisson_tail(mean, 5) == 1.0 and directives._poisson_tail(mean, 70) == 1.0
    assert directives._poisson_tail(mean, round(mean)) == pytest.approx(0.5, abs=0.02)
    assert directives._poisson_tail(mean, 3 * round(mean)) == 0.0
    assert directives._poisson_tail(mean, 10 ** 400) == 0.0, "a count past the largest float is out of reach"
    tails = [directives._poisson_tail(mean, need) for need in range(3 * round(mean))]
    assert all(0.0 <= tail <= 1.0 for tail in tails)
    assert all(later <= earlier + 1e-9 for earlier, later in zip(tails, tails[1:])), "the tail never rises with the minimum"
    assert directives._compound_poisson_tail(mean, 2) == 1.0 and directives._compound_poisson_tail(mean, 200) == 1.0
    assert directives._compound_poisson_tail(mean, 100_000) == 0.0


@pytest.mark.timeout(60)
@pytest.mark.parametrize("argv", [
    ["sectors", "--shell", "1", "--directive", "systems>=5", "--estimate-only"],
    ["galaxy", "--directive", "habitable>=2", "--directive", "type:G>=3", "--estimate-only"],
    ["sector", "--density", "200", "--directive", "habitable>=2"],
], ids=["sectors", "galaxy", "dense sector"])
def test_a_small_minimum_on_a_dense_run_passes_the_command_line_checks(argv):
    """GEN.2056: these never got past `validate_shared_generation_args` (the Generate page's sectors job with an Override minimum the same)."""
    from planetgen.cli import generate as generate_cli
    assert generate_cli.process_args(argv).directive == [text for text in argv if ">=" in text]


@pytest.mark.timeout(60)
def test_a_huge_habitable_minimum_is_refused_at_once(capsys, monkeypatch):
    """GEN.2056: the compound tail took one step for each world asked for (`habitable>=100000000` held the checks at 1.2 GB)."""
    from planetgen.cli import generate as generate_cli
    assert directives._compound_poisson_tail(6.3, 10 ** 8) == 0.0
    monkeypatch.setattr("sys.argv", ["planetgen", "sector", "--density", "1", "--directive", "habitable>=100000000"])
    with pytest.raises(SystemExit) as stopped:
        generate_cli.main()
    assert stopped.value.code == 2
    assert "habitable >= 100000000 cannot be met" in capsys.readouterr().err



def test_every_star_type_a_minimum_can_name_is_read_in_either_case():
    """GEN.2059: the refusal of a `type:` with no star type leaves every letter and short name readable, in either case."""
    for letter in directives.STAR_LETTERS:
        assert directives.parse([f"type:{letter.lower()}>=1"]).minimums == {f"type:{letter}": 1}
        assert directives.parse([f"Type:{letter}>=2"]).minimums == {f"type:{letter}": 2}
    for short in directives.SPECIAL_TYPES:
        assert directives.parse([f"type:{short.upper()}>=1"]).minimums == {f"type:{short}": 1}
    assert not directives.parse(["type:G>=0"])      # a minimum of 0 asks for nothing


def test_a_minimum_with_no_star_type_is_refused_before_any_sector_is_drawn(capsys):
    """GEN.2059: `--directive type:>=1` passed the checks, and the sector was drawn `tuning.DIRECTIVE_ATTEMPTS` (200) times for a key
    no star counts under (`_star_key` always names a letter or a short name) before it was kept as unmet."""
    from planetgen.cli import generate as generate_cli
    with pytest.raises(SystemExit) as stopped:
        generate_cli.process_args(["sector", "--directive", "type:>=1"])
    assert stopped.value.code == 2
    assert "'type:>=1': star type must be one of O, B, A, F, G, K, M, wd, bh, ns" in capsys.readouterr().err


def test_a_minimum_of_zero_asks_for_nothing_and_leaves_the_digest_alone():
    """GEN.2060: a minimum of 0 stayed in the directive, so its digest (the attempt seeds) differed from the same run without it, and
    the record kept only the minimums over 0: a repair could not make the digest again and refused to draw the sector."""
    assert directives.parse(["systems>=5", "habitable>=0"]).minimums == {"systems": 5}
    assert directives.parse(["systems>=5", "type:G>=0", "habitable>=0"]).digest() == directives.parse(["systems>=5"]).digest()
    assert directives.parse(["systems>=0", "systems>=5"]).minimums == directives.parse(["systems>=5", "systems>=0"]).minimums == {"systems": 5}
    nothing = directives.parse(["habitable>=0", "type:wd>=0"])
    assert not nothing and nothing.minimums == {}
    for text in ("planets>=0", "type:Z>=0", "type:>=0"):       # a 0 does not excuse a key that is not one
        with pytest.raises(directives.DirectiveError):
            directives.parse([text])


@pytest.mark.parametrize("texts", [["systems>=5", "habitable>=0"], ["habitable>=2", "type:G>=0", "type:K>=1"], ["systems>=3"]])
def test_the_record_of_a_directed_sector_makes_its_directive_again(texts):
    """GEN.2060: the minimums a sector's record keeps give back the texts of a directive with the record's digest, so `repair-db
    --regenerate` can draw the sector again under it (`db/repair.py`)."""
    directive = directives.parse(texts)
    sector = _Sector([_Entry("G2", hab=1), _Entry("K5")])
    record = directives.record_of(directive, directives.Outcome(directives.MET_NATURALLY, 1, {}), sector)
    again = directives.directive_texts_of(record.digest, [(key, wanted) for key, wanted, _got in record.minimums])
    assert again is not None and directives.parse(again).digest() == directive.digest()


def test_a_sector_stored_under_a_minimum_of_zero_before_the_fix_is_still_refused_by_a_repair():
    """GEN.2060: a sector drawn before the fix under `systems>=5 habitable>=0` holds the digest made with the 0, which its record
    does not keep. Its redraws were seeded from that digest, so drawing it under the digest without the 0 would make another sector:
    the texts its record gives back still do not make its digest, and a repair still refuses it (`db/repair.py`)."""
    stored = directives.Directive({"systems": 5, "habitable": 0}).digest()      # what such a sector holds: 853dc74364ae846e
    assert stored != directives.parse(["systems>=5"]).digest()
    assert directives.directive_texts_of(stored, [("systems", 5)]) is None


@pytest.mark.parametrize("argv, refusal", [
    (["sector", "--directive", "systems>=50"], "systems >= 50 cannot be met in a sector of 10 systems"),
    (["sector", "--num-sectors", "3", "--directive", "systems>=11"], "systems >= 11 cannot be met in a sector of 10 systems"),
    (["sector", "--directive", "habitable>=100000000"], "habitable >= 100000000 cannot be met in a sector of 10 systems"),
    (["sector", "--density", "-1", "--directive", "systems>=5"], "--density must be a positive number."),
    (["galaxy", "--density", "-2", "--directive", "habitable>=2"], "--density must be a positive number."),
    (["sectors", "--density", "0", "--directive", "type:G>=1"], "--density must be a positive number."),
])
def test_a_sector_run_judges_its_minimums_from_the_count_it_will_have(argv, refusal, capsys):
    """GEN.2061: a `sector` run given neither --num-systems nor --density gets 10 systems, but its minimums were judged before
    that count was set, that is not at all: `systems>=50` was drawn 200 times and kept unmet, and `habitable>=100000000` was
    drawn 200 times and then filled with a sector of 100,000,000 systems (`run_sector.iter_sector_configs` ran out of memory
    choosing them). A --density of 0 or less was judged as a count of no systems or fewer (and on a galaxy run its chance
    overflowed) before it was refused."""
    from planetgen.cli import generate as generate_cli
    with pytest.raises(SystemExit) as stopped:
        generate_cli.process_args(argv)
    assert stopped.value.code == 2
    err = capsys.readouterr().err
    assert refusal in err and ("--density" not in refusal or "cannot be met" not in err)


@pytest.mark.parametrize("argv", [["sector", "--directive", "systems>=10"], ["sector", "--directive", "habitable>=2", "--directive", "type:G>=1"],
                                  ["sector", "--num-sectors", "2", "--directive", "systems>=3"]])
def test_a_sector_run_takes_minimums_its_ten_systems_can_hold(argv):
    """GEN.2061: the minimums a sector of 10 systems can hold are taken as before, with the count the run will draw."""
    from planetgen.cli import generate as generate_cli
    args = generate_cli.process_args(argv)
    assert args.num_systems == 10 and args.density is None and directives.parse(args.directive)
