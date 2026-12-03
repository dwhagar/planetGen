# planetgen.cli.warm_progress

"""
What `planetgen warm --progress` shows while the warm-up runs (update.sh stage 1 and 2, OPS.88).

A stage that is cut into several units (chunks: the Galaxy Map's nodes `NODE_CHUNK` at a time, the object pages
`OBJECT_CHUNK` at a time) reports its own position, `galaxy-deep-nodes chunk 12 of 180`, the total known as soon as the
stage is queued, and the overall bar advances with the chunks, not only when a stage ends.

The overall bar weighs a step by what it is expected to cost (PERF.234): a step already queued by the cost its units
declare (`warmup.ITEM_SECONDS` an item), a step not yet queued by `expected` (`warmup.EXPECTED_SECONDS`, measured on a
test galaxy), so the long object steps move it as far as they take, not one step in eleven. Its time left is a rough guess
while a later step has not been queued yet, and says so. No time left is shown for the stage or the whole warm-up from
fewer than `MIN_CHUNKS` chunks (PERF.237): the first results are the first of the workers that run side by side.

A unit that reports how far it has got (`unit_progress`: the node chunks and the object slices say so as they work) moves the
bars between the chunk ends too: its fraction counts as that share of a chunk done, for the stage's position, the cost done
and the time left, so a stage of a few big chunks (a big galaxy) is not still at zero until the first one ends.

The seconds a chunk reports are its own worker's. Several chunks run at once, so the line also says how many (the
chunks' own seconds added up over the elapsed time) and how long a chunk takes overall (the elapsed time over the chunks
done); the time left comes from that overall rate only.

* With a terminal attached the `rich` bars are drawn (as the maintenance commands and the wipe step do): one for the
  whole warm-up and one for the stage in progress, each with elapsed time, time left and, for the stage, the seconds a
  chunk takes overall and how many run at once. Lines the warm-up logs are printed above the bars.
* Without one (a log file, cron, a pipe) a stage of several chunks leaves a progress line when the log cadence (30 s) and ten
  percentage points have both passed since the last one (OPS.99), `galaxy-nodes 16% (28 of 180 chunks), 1m 56s elapsed, about
  10m 12s left`, with the whole warm-up's time left after it once that is known, then one closing line for the stage that
  also says how many chunks ran at once and how long a chunk took on its worker. A stage of one unit prints its own line.
"""

import sys
import time

from planetgen import tuning
from planetgen.util import logrecord
from planetgen.util.format import format_rate

PROGRESS_SECONDS = tuning.PROGRESS_LOG_SECONDS
"""float: Seconds that must pass since a stage's last progress line in a log before the next one (OPS.99): the one progress cadence (OPS.169,
`tuning.PROGRESS_LOG_SECONDS`)."""

PROGRESS_PERCENT = 10
"""int: Percentage points a stage must advance since its last progress line in a log before the next one; with `PROGRESS_SECONDS` the rarer of
the two rules decides, so a stage of hours leaves a line at each tenth and a stage of minutes one every cadence."""

MIN_CHUNKS = 5
"""int: Chunks that must be done before a time left is shown (PERF.237): fewer say nothing of how long the rest takes."""

MIN_SECONDS = 0.5
"""float: Elapsed time below which no rate is worked out."""

FALLBACK_SECONDS = 1.0
"""float: What a step with no expected cost and no queued cost weighs in the overall bar."""


class WarmProgress:
    """
    Follows the stages of one warm-up: tell it `plan` when a stage is queued and `result` as each of its units
    finishes; it prints (`say`) the lines for a log, or draws the bars when `rich_bars` is set. Use it as a context
    manager so the bars are cleared at the end.

    Args:
        keys (list[str]): The stages' keys, in order.
        say (callable): Prints one line (the caller's log; replaced by the bars' console while they are drawn).
        show (bool): Show progress at all (`--progress`).
        rich_bars (bool): Draw the `rich` bars (a terminal is attached) instead of the log lines.
        clock (callable): Seconds, monotonic; replaced in tests.
        expected (dict): `{stage key: cost}` the steps are expected to cost, in one worker's seconds, before each is queued
            (`warmup.EXPECTED_SECONDS`); a step queued weighs the cost its plan declares instead.
        mirror (callable): Also given each line the drawn bars print (they bypass the logging layer), for the warm-up log (OPS.96).
    """

    def __init__(self, keys, say, show=True, rich_bars=False, clock=time.monotonic, expected=None, mirror=None):
        """Starts before any stage is queued: every step weighs its expected cost, and at least `FALLBACK_SECONDS` (all a step without one weighs), until `plan` gives it the cost it was queued with."""
        self.keys = list(keys)
        self.say = say
        self.mirror = mirror
        self.show = show
        self.rich_bars = show and rich_bars
        self.clock = clock
        self.expected = dict(expected or {})
        self.weights = [max(float(self.expected.get(key) or 0.0), FALLBACK_SECONDS) for key in self.keys]
        """list[float]: Each step's cost: its `expected` until the step is queued, then its queued cost."""
        self.queued = 0
        """int: Steps queued so far."""
        self.progress = None        # the drawn bars: the rich progress, its bar of the whole warm-up (`overall`) and of the stage in progress (`task`); None when lines are printed
        self.overall = None
        self.task = None
        self.index = -1             # the stage in progress, as its place in `keys`
        self.units = 0              # the units (chunks) that stage was queued as, and how many of them have ended
        self.done = 0
        self.sums = {}              # what the stage's units reported, added up: warmed, built, cached, left_out and their own seconds
        self.inflight = {}
        """dict[int, float]: Unit number to the fraction (0 to 1) of it done, for the units of the current stage that have reported."""
        self.noun = "items"         # what the stage warms (the units name it), for its lines
        self.biggest = 0            # the largest chunk of the stage, for its closing line
        self.started = 0.0          # when the stage was queued, and when the first stage was (the whole warm-up's start)
        self.run_started = None
        self.last_line_at = 0.0     # when the stage's last progress line was printed, and the percent it said (`_due`)
        self.last_line_percent = 0

    def __enter__(self):
        """With `rich_bars`: starts the drawing with the bar of the whole warm-up, and sends `say` to the bars' console, so that a line is printed above them."""
        if self.rich_bars:
            from rich.progress import BarColumn, Progress, ProgressColumn, TextColumn, TimeElapsedColumn
            from rich.text import Text

            class Field(ProgressColumn):
                """Shows a text the progress keeps in the task's fields."""

                def __init__(self, name):
                    """`name` is the field of the task this column shows (`left`, `rate`)."""
                    super().__init__()
                    self.name = name

                def render(self, task):
                    """The field's text; nothing for a task that has none."""
                    return Text(str(task.fields.get(self.name) or ""))

            self.progress = Progress(TextColumn("{task.description}", markup=False), BarColumn(),
                                     TimeElapsedColumn(), Field("left"), Field("rate"), transient=True)
            self.overall = self.progress.add_task("warm-up", total=sum(self.weights), single=True, left="", rate="")
            self.progress.start()
            self.say = self._console_say
        return self

    def __exit__(self, exc_type, exc, tb):
        """Stops the drawing, which takes the bars away. The exception goes on."""
        if self.progress is not None:
            self.progress.stop()
        return False

    def _console_say(self, line):
        """Prints `line` above the bars and hands it to `mirror`."""
        self.progress.console.print(line, markup=False, highlight=False)
        if self.mirror is not None:      # the bars' console is not the logging layer: the warm-up log gets the line here (OPS.96)
            self.mirror(line)

    def plan(self, index, plan):
        """Stage `index` has been queued as `plan["units"]` units."""
        self.index = index
        self.queued = max(self.queued, index + 1)
        self.units = int(plan.get("units") or 0)
        self.done = 0
        self.inflight = {}
        self.sums = {"warmed": 0, "built": 0, "cached": 0, "left_out": 0, "seconds": 0.0}
        self.noun = "items"
        self.biggest = 0
        self.started = self.clock()
        self.last_line_at = self.started
        self.last_line_percent = 0
        if self.run_started is None:
            self.run_started = self.started
        cost = float(plan.get("cost") or 0.0)
        if cost > 0:
            self.weights[index] = cost
        if self.progress is not None:
            if self.task is not None:
                self.progress.remove_task(self.task)
            self.task = self.progress.add_task(self._description(), total=max(self.units, 1),
                                               single=self.units <= 1, left="", rate="")
            self.progress.update(self.overall, total=sum(self.weights), completed=self._weight_done(),
                                 description=self._overall_text(), left=self._overall_left_text())

    def _description(self):
        """What the stage's bar says: the stage's key, with `chunk N of M` after it for a stage of several units."""
        key = self.keys[self.index]
        return f"{key} chunk {self.done} of {self.units}" if self.units > 1 else key

    def _overall_text(self):
        """What the bar of the whole warm-up says: which family of how many is in progress."""
        return f"warm-up, family {self.index + 1} of {len(self.keys)}"

    def _weight_done(self):
        """The cost of the steps before this one and the share of this one's that its chunks have done."""
        share = min(1.0, self._position() / self.units) if self.units > 0 else 0.0
        return sum(self.weights[:self.index]) + self.weights[self.index] * share

    def _position(self):
        """Chunks done, with the share of each chunk that reported a part of itself (`unit_progress`) added."""
        return self.done + sum(self.inflight.values())

    def _enough(self):
        """Whether enough of the stage's chunks are done (`MIN_CHUNKS`, the parts of the chunks in flight counted) for a time left to mean anything."""
        return self._position() >= MIN_CHUNKS

    def unit_progress(self, index, unit, done, estimate):
        """Unit `unit` of stage `index` has done `done` of `estimate` of its work (`wrapper.run`'s `on_progress`); moves the bars."""
        if index != self.index or estimate is None or estimate <= 0:
            return
        fraction = max(0.0, min(1.0, float(done) / float(estimate)))
        if fraction <= self.inflight.get(unit, 0.0):
            return
        self.inflight[unit] = fraction
        if self.progress is not None:
            elapsed = self.clock() - self.started
            stage_left = self._stage_left(elapsed)
            self.progress.update(self.task, completed=min(self._position(), self.units),
                                 left="" if stage_left is None else f"about {logrecord.duration_text(stage_left)} left")
            self.progress.update(self.overall, completed=self._weight_done(), left=self._overall_left_text())

    def _stage_left(self, elapsed):
        """Seconds the stage still takes at the rate it has run at (`None` while too few chunks are done to say)."""
        if not self._enough() or elapsed < MIN_SECONDS:
            return None
        return elapsed / self._position() * (self.units - self._position())

    def _at_once(self, elapsed):
        """How many chunks run side by side: the chunks' own seconds added up over the elapsed time (`None` if unknown)."""
        if not self._enough() or elapsed < MIN_SECONDS or self.sums["seconds"] <= 0:
            return None
        return max(1, round(self.sums["seconds"] / elapsed))

    def overall_left(self):
        """Seconds the whole warm-up still takes at the rate it has run at, by cost (`None` while too few chunks are done)."""
        if self.run_started is None or not self._enough():
            return None
        elapsed = self.clock() - self.run_started
        done = self._weight_done()
        if elapsed < MIN_SECONDS or done <= 0:
            return None
        return elapsed * (sum(self.weights) - done) / done

    def rough(self):
        """Whether a step after this one has not been queued yet, so its cost is a guess."""
        return self.queued < len(self.keys)

    def _overall_left_text(self):
        """The whole warm-up's time left in words, marked as a rough guess while a later step is not queued yet; empty while it is not known."""
        left = self.overall_left()
        if left is None:
            return ""
        return f"about {logrecord.duration_text(left)} left" + (" (rough guess)" if self.rough() else "")

    def result(self, result, unit=None):
        """One unit (number `unit`) of the current stage finished with `result`; prints what that calls for."""
        key = self.keys[self.index]
        self.done += 1
        self.inflight.pop(unit, None)
        for name in ("warmed", "built", "cached", "left_out"):
            self.sums[name] += int(result.get(name) or 0)
        self.sums["seconds"] += float(result.get("seconds") or 0.0)
        self.noun = result.get("noun") or self.noun
        # an object slice names its own size: its `left_out` is the stage's, whole listing past the cap, not part of the chunk
        self.biggest = max(self.biggest, int(result["chunk"]) if result.get("chunk") is not None
                           else int(result.get("warmed") or 0) + int(result.get("left_out") or 0))
        elapsed = self.clock() - self.started
        if self.progress is not None:
            stage_left = self._stage_left(elapsed)
            at_once = self._at_once(elapsed)
            self.progress.update(
                self.task, completed=self.done, description=self._description(),
                left="" if stage_left is None else f"about {logrecord.duration_text(stage_left)} left",
                rate="" if at_once is None else f"{format_rate(self.done, elapsed, 'chunk')} overall, {at_once} at once")
            self.progress.update(self.overall, completed=self._weight_done(),
                                 left=self._overall_left_text())
        if self.units <= 1:
            self.say(result["line"])
            return
        if self.done == self.units:
            self.say(self.summary(key, elapsed))
        elif self.show and not self.rich_bars and self._due():
            self.say(self.progress_line(key, elapsed))

    def _percent(self):
        """How far the stage is, in whole percent of its chunks (the parts of the chunks in flight counted)."""
        return int(100 * min(1.0, self._position() / self.units)) if self.units > 0 else 0

    def _due(self):
        """Whether a progress line is owed: `PROGRESS_SECONDS` and ten percentage points since the last (`PROGRESS_SECONDS`, `PROGRESS_PERCENT`)."""
        return (self.clock() - self.last_line_at >= PROGRESS_SECONDS
                and self._percent() - self.last_line_percent >= PROGRESS_PERCENT)

    def progress_line(self, key, elapsed):
        """
        `galaxy-nodes 16% (28 of 180 chunks), 1m 56s elapsed, about 10m 10s left; warm-up about 11m 7s left (rough guess)`. The time left, from
        the overall rate, is left out until `MIN_CHUNKS` chunks are done.
        """
        self.last_line_at = self.clock()
        self.last_line_percent = self._percent()
        left = self._stage_left(elapsed)
        overall = self._overall_left_text()
        return (f"{key} {self._percent()}% ({self.done} of {self.units} chunks), {logrecord.duration_text(elapsed)} elapsed"
                + ("" if left is None else f", about {logrecord.duration_text(left)} left")
                + (f"; warm-up {overall}" if overall else ""))

    def summary(self, key, elapsed):
        """
        The one line a stage of several chunks ends with: what it warmed and how long it took, how many chunks ran at once and how long one
        took on its worker (the figures a progress line leaves out), and where the whole warm-up stands.
        """
        out = f", {self.sums['left_out']:,} left out" if self.sums["left_out"] else ""
        at_once = self._at_once(elapsed)
        together = ("" if at_once is None else
                    f"; {at_once} chunk{'' if at_once == 1 else 's'} at once, {logrecord.duration_text(self.sums['seconds'] / self.done)} a chunk on its worker")
        overall = self._overall_left_text()
        return (f"{key}: {self.sums['warmed']:,} {self.noun} warmed ({self.sums['built']:,} built, "
                f"{self.sums['cached']:,} already stored{out}) in {logrecord.duration_text(elapsed)} over {self.units} chunks of up "
                f"to {self.biggest:,} {self.noun}{together}; family {self.index + 1} of {len(self.keys)}"
                + (f", warm-up {overall}" if overall and self.index + 1 < len(self.keys) else ""))


def stdout_is_terminal():
    """Whether lines go to a terminal (the rich bars can be drawn)."""
    return bool(getattr(sys.stdout, "isatty", lambda: False)())
