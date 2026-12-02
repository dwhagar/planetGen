// html/static/levelprogress.js
//
// MAP.364: the progress bars the Galaxy Map shows while the nodes of a map level load. A request names the nodes it asks for
// (`m.shell.band.wedge` keys); a node's level is its `m` (3 shells deep, a sector at 1). Each level with nodes still to come gets
// one bar: nodes received over nodes requested for that level. A bar shows only if the load is still going 400 ms after it began, so a
// level served from this browser's store or the server's cache never flashes one. A load that fails, or a node that arrives marked
// incomplete, turns its level's bar into a line in plain words that says it will try again. Every bar is a `role="progressbar"` named
// for its level; the colors are the map viewport's own tokens, so both themes read.

// How long a load must have been going before its bars show, in milliseconds.
export const SHOW_DELAY_MS = 400;
// How long the bars stay, full, after a load ended well, in milliseconds.
export const LINGER_MS = 250;

// The level of a node key: its first number.
export function levelOf(key) {
  const m = Number(String(key).split(".")[0]);
  return Number.isFinite(m) && m > 0 ? m : null;
}

// What the map calls a level, in plain words.
export function levelName(m) {
  return m === 1 ? "sectors" : "blocks " + m + " shells deep";
}

// Makes the progress bars of one map. They are drawn in a box added to `host` while there is something to show.
// `options.timers` (`{set, clear}`) stands in for the browser's timers in tests. Returns the object the map's loader drives:
// `start`, `arrived`, `stalled`, `incomplete`, `finish` and `abandon`, with `state` for a look at what is shown.
export function createLevelProgress(host, options) {
  const doc = host.ownerDocument || document;
  const timers = options && options.timers ? options.timers : { set: (fn, ms) => setTimeout(fn, ms), clear: (handle) => clearTimeout(handle) };
  let box = null;
  let levels = new Map();       // m -> { total, done: Set, stalled: text or null, row }
  let showTimer = null;
  let removeTimer = null;
  let active = false;

  // Adds the box to the host, unless it is there already.
  function ensureBox() {
    if (box) return;
    box = doc.createElement("div");
    box.className = "map-level-progress";
    host.appendChild(box);
  }

  // Draws each level's row in the box: a line of plain words for a level that is stalled, else a bar with its label
  // ("Sectors: 3 of 8") and the values a screen reader hears. A level that a stalled load found complete (`hidden`) has no row.
  function paint() {
    if (!box) return;
    levels.forEach((level, m) => {
      if (level.hidden) return;
      if (!level.row) {
        level.row = doc.createElement("div");
        level.row.className = "map-level-row";
        box.appendChild(level.row);
      }
      const row = level.row;
      if (level.stalled) {
        row.className = "map-level-row map-level-stalled";
        row.setAttribute("role", "status");
        row.removeAttribute("aria-valuenow");
        row.removeAttribute("aria-valuemax");
        row.removeAttribute("aria-valuemin");
        row.removeAttribute("aria-label");
        row.textContent = level.stalled;
        return;
      }
      if (row.getAttribute("role") !== "progressbar") {
        row.textContent = "";
        row.className = "map-level-row";
        row.setAttribute("role", "progressbar");
        row.setAttribute("aria-label", "Loading " + levelName(m));
        row.setAttribute("aria-valuemin", "0");
        const label = doc.createElement("span");
        label.className = "map-level-label";
        const track = doc.createElement("span");
        track.className = "map-level-track";
        const fill = doc.createElement("span");
        fill.className = "map-level-fill";
        track.appendChild(fill);
        row.appendChild(label);
        row.appendChild(track);
      }
      const have = level.done.size;
      row.setAttribute("aria-valuemax", String(level.total));
      row.setAttribute("aria-valuenow", String(have));
      row.setAttribute("aria-valuetext", have + " of " + level.total + " " + levelName(m));
      row.children[0].textContent = levelName(m).charAt(0).toUpperCase() + levelName(m).slice(1) + ": " + have + " of " + level.total;
      row.children[1].children[0].style.width = (level.total ? Math.round((100 * have) / level.total) : 0) + "%";
    });
  }

  // Takes the box and every row off the page. The counts are kept.
  function clearBars() {
    if (box) {
      box.remove();
      box = null;
    }
    levels.forEach((level) => { level.row = null; });
  }

  // The show delay ran out: draw the bars, if the load is still going.
  function show() {
    showTimer = null;
    if (!active) return;
    ensureBox();
    paint();
  }

  // Calls off the removal of the bars that `finish` armed.
  function cancelRemoval() {
    if (removeTimer !== null) {
      timers.clear(removeTimer);
      removeTimer = null;
    }
  }

  return {
    // A request for these node keys begins. A request that follows one still showing keeps its bars, so a map that goes again does not blink.
    start(keys) {
      cancelRemoval();
      const wasShowing = !!box;
      levels = new Map();
      keys.forEach((key) => {
        const m = levelOf(key);
        if (m === null) return;
        if (!levels.has(m)) levels.set(m, { total: 0, done: new Set(), stalled: null, row: null, keys: new Set() });
        const level = levels.get(m);
        if (!level.keys.has(key)) {
          level.keys.add(key);
          level.total += 1;
        }
      });
      if (box) {
        clearBars();
      }
      active = levels.size > 0;
      if (showTimer !== null) {
        timers.clear(showTimer);
        showTimer = null;
      }
      if (active) {
        if (wasShowing) show();
        else showTimer = timers.set(show, SHOW_DELAY_MS);
      }
    },
    // These keys arrived whole.
    arrived(keys) {
      keys.forEach((key) => {
        const level = levels.get(levelOf(key));
        if (level && level.keys.has(key)) level.done.add(key);
      });
      if (box) paint();
    },
    // The load did not finish: every level with nodes still to come says so. `retrySeconds` is the pause before the next try.
    stalled(retrySeconds) {
      if (showTimer !== null) {
        timers.clear(showTimer);
        showTimer = null;
      }
      let any = false;
      levels.forEach((level, m) => {
        if (level.done.size >= level.total) {
          if (level.row) level.row.remove();      // a complete level has nothing to say
          level.row = null;
          level.hidden = true;
          return;
        }
        any = true;
        level.stalled = "Could not load all of the " + levelName(m) + (retrySeconds ? ". Trying again in " + retrySeconds + (retrySeconds === 1 ? " second." : " seconds.") : ". Trying again.");
      });
      if (any) {
        active = true;
        ensureBox();
        paint();
      } else {
        this.finish();
      }
    },
    // Nodes that came back marked incomplete: their levels say the rest is still being worked out.
    incomplete(keys) {
      keys.forEach((key) => {
        const level = levels.get(levelOf(key));
        if (level) level.stalled = "Some of the " + levelName(levelOf(key)) + " are still being worked out. Trying again soon.";
      });
      if (keys.length) {
        ensureBox();
        paint();
      }
    },
    // The request is over and every level is complete: the bars go after a moment.
    finish() {
      if (showTimer !== null) {
        timers.clear(showTimer);
        showTimer = null;
      }
      active = false;
      cancelRemoval();
      if (!box) {
        levels = new Map();
        return;
      }
      // A level that still says it is stalled (an incomplete node) keeps its line until the next request begins.
      if (Array.from(levels.values()).some((level) => level.stalled)) {
        return;
      }
      levels.forEach((level) => { level.done = new Set(level.keys); });
      paint();
      removeTimer = timers.set(() => {
        removeTimer = null;
        clearBars();
        levels = new Map();
      }, LINGER_MS);
    },
    // A request left behind (aborted for a newer one): nothing to show for it.
    abandon() {
      if (showTimer !== null) {
        timers.clear(showTimer);
        showTimer = null;
      }
      active = false;
    },
    // For tests and the page's own hooks.
    state() {
      return {
        shown: !!box,
        levels: Array.from(levels.entries()).map(([m, level]) => ({ m, total: level.total, done: level.done.size, stalled: level.stalled })),
      };
    },
  };
}
