// html/static/systempage3d.js
//
// The system page's switch between the Diagram (systemmap.js, the flat SVG)
// and the 3D view (systemview3d.js) (MAP.74). The page always loads the
// diagram; the 3D view's script and the system's scene are fetched the first
// time 3D is chosen, so a visitor who never switches pays nothing for it. The
// last view used is remembered in the browser (3D when none is: it opens by default); `?view=3d` and
// `?object=<ref>` (a star, planet, moon or comet, e.g. `planet:12`) open the
// 3D view and select a body, and the address follows the view (MAP.67) so
// Back, reload and bookmarks return to it. Without WebGL the switch says so
// and the diagram stays. A list of the bodies stands in for the canvas for
// screen readers.

// This module's own `?v=` query, so that what it imports is loaded at the same version.
const VERSION_QUERY = new URL(import.meta.url).search;
// The browser storage key of the view last used: "diagram" or "3d".
const STORAGE_KEY = "planetgen.systemView";

// The 3D view's wrapper, the diagram's, and the two buttons of the switch. Without all four the module does nothing.
const root = document.getElementById("sysview3d");
const diagram = document.getElementById("sysmap-diagram");
const diagramButton = document.getElementById("sysmap-view-diagram");
const button3d = document.getElementById("sysmap-view-3d");

// The view last used, or null (none yet, or the browser refuses storage).
function remembered() {
  try {
    return window.localStorage.getItem(STORAGE_KEY);
  } catch (err) {
    return null;
  }
}

// Keeps the view last used.
function remember(view) {
  try {
    window.localStorage.setItem(STORAGE_KEY, view);
  } catch (err) {
    // A private window: the choice just isn't kept.
  }
}

// Whether this browser can make a WebGL canvas.
function hasWebGl() {
  try {
    const canvas = document.createElement("canvas");
    return !!(window.WebGLRenderingContext && (canvas.getContext("webgl2") || canvas.getContext("webgl")));
  } catch (err) {
    return false;
  }
}

// NAV.22: the NAV course the page was asked to show (`?course=<from>,<to>`): the legs of it that lie in this system, in kilometers, as the
// server sent them (`data-course`, nav_page.system_course); null when there is none or it cannot be read.
function courseOf(element) {
  try {
    return element.dataset.course ? JSON.parse(element.dataset.course) : null;
  } catch (err) {
    return null;
  }
}

// Makes the address say the view: `?view=3d`, and `?object=<ref>` while 3D shows a selected body; neither for the diagram. The
// history entry is replaced, so Back does not step through every selection.
function setUrl(view, ref) {
  const url = new URL(window.location.href);
  if (view === "3d") url.searchParams.set("view", "3d");
  else url.searchParams.delete("view");
  if (view === "3d" && ref) url.searchParams.set("object", ref);
  else url.searchParams.delete("object");
  window.history.replaceState(window.history.state, "", url.pathname + url.search + url.hash);
}

if (root && diagram && diagramButton && button3d) {
  // Filled by `start`: the view's and the clock's modules, the view and its clock. `loading` is the promise of a start under way,
  // so two clicks start once; `current` is the view that shows.
  let viewModule = null;
  let clockModule = null;
  let view = null;
  let clock = null;
  let loading = null;
  let current = "diagram";
  // The page's elements the 3D view uses.
  const els = {
    canvas: document.getElementById("sysview3d-canvas"),
    labels: document.getElementById("sysview3d-labels"),
    tip: document.getElementById("sysview3d-tip"),
    info: document.getElementById("sysmap-info"),
    play: document.getElementById("sysview3d-play"),
    slower: document.getElementById("sysview3d-slower"),
    faster: document.getElementById("sysview3d-faster"),
    now: document.getElementById("sysview3d-now"),
    rate: document.getElementById("sysview3d-rate"),
    scale: document.getElementById("sysview3d-scale"),
    scaleNote: document.getElementById("sysview3d-scale-note"),
    reset: document.getElementById("sysview3d-reset"),
    recenter: document.getElementById("sysview3d-recenter"),
    list: document.getElementById("sysview3d-list"),
    sky: document.getElementById("sysview3d-sky"),
    skyNote: document.getElementById("sysview3d-sky-note"),
  };
  // The sky's module and its layer, once `startSky` has loaded them.
  let skyModule = null;
  let sky = null;

  // VIEW.35: the sky this system sees is the 3D view's background; the switch under the view turns it off, and the note says what is drawn.
  async function startSky(scene) {
    if (!root.dataset.skyUrl) return;
    skyModule = await import(`./systemsky.js${VERSION_QUERY}`);
    const THREE = await import(`./vendor/three.module.min.js${VERSION_QUERY}`);
    sky = skyModule.createSystemSky(THREE, {
      skyUrl: root.dataset.skyUrl, starUrl: root.dataset.skyStarUrl || "", view: view, sceneEpochUnix: scene.epoch_unix, phone: skyModule.isPhone(window),
      pixelRatio: Math.min(window.devicePixelRatio || 1, 2),
      storage: (() => { try { return window.localStorage; } catch (err) { return null; } })(),
      // The sky's state changed: the note under the view, the root's `data-sky-state` and the switch follow.
      onState: (state, note) => {
        els.skyNote.textContent = note;
        root.dataset.skyState = state.kind;
        els.sky.checked = state.kind !== "off";
      },
    });
    els.sky.disabled = false;
    if (sky.enabled()) await sky.reload();
    else {
      els.skyNote.textContent = skyModule.noteFor({ kind: "off" });
      root.dataset.skyState = "off";
    }
    els.sky.checked = sky.enabled();
  }

  // Makes the Play button and the rate line say what the clock is doing.
  function showRate() {
    els.play.textContent = clock.playing() ? "Pause" : "Play";
    els.play.setAttribute("aria-pressed", clock.playing() ? "true" : "false");
    els.rate.textContent = clock.playing() ? "Time: " + clock.rate().label : "Paused";
  }

  // The list of the bodies that stands in for the canvas for screen readers: a button for each, which selects the body.
  function fillList(list) {
    els.list.textContent = "";
    list.forEach((item) => {
      const li = document.createElement("li");
      const open = document.createElement("button");
      open.type = "button";
      open.className = "btn btn-small btn-secondary";
      open.textContent = item.name + " (" + item.kind + ")";
      open.addEventListener("click", () => view.select(item.ref));
      li.appendChild(open);
      els.list.appendChild(li);
    });
  }

  // Loads and starts the 3D view, once: fetches the scene, imports the view and the clock, creates both, and then starts the sky
  // (when that fails, the note says the plain background is shown). Resolves to the view; rejects when the scene or a module
  // cannot be loaded.
  async function start() {
    if (view) return view;
    if (loading) return loading;
    loading = (async () => {
      const response = await fetch(root.dataset.sceneUrl, { headers: { Accept: "application/json" } });
      if (!response.ok) throw new Error("scene " + response.status);
      const scene = await response.json();
      viewModule = await import(`./systemview3d.js${VERSION_QUERY}`);
      clockModule = await import(`./orbitclock.js${VERSION_QUERY}`);
      clock = clockModule.createOrbitClock({ epochUnix: scene.epoch_unix, nowMs: Date.now() });
      view = viewModule.createSystemView({
        canvasEl: els.canvas, labelsEl: els.labels, tooltipEl: els.tip, infoEl: els.info, scene: scene, clock: clock,
        course: courseOf(root),
        onSelect: (entry) => { if (current === "3d") setUrl("3d", entry ? entry.ref : null); },
      });
      els.canvas.systemBodies = view.bodies;
      els.canvas.systemFlyTo = view.flyTo;
      els.canvas.systemView = view; // for the browser tests (MAP.319: the camera distance and the spheres it fits)
      els.scaleNote.textContent = view.note();
      fillList(view.list());
      showRate();
      root.dataset.ready = "true";
      startSky(scene).catch(() => { els.skyNote.textContent = "The sky could not be loaded; the plain background is shown."; });
      return view;
    })();
    return loading;
  }

  // Shows the diagram or the 3D view, sets the two buttons, remembers the choice (not when `keep` is set, as for a choice the
  // visitor did not make) and updates the address.
  function show(which, keep) {
    current = which;
    const is3d = which === "3d";
    diagram.hidden = is3d;
    root.hidden = !is3d;
    diagramButton.setAttribute("aria-pressed", is3d ? "false" : "true");
    button3d.setAttribute("aria-pressed", is3d ? "true" : "false");
    if (!keep) remember(which);
    setUrl(which, is3d && view && view.selected() ? view.selected().ref : null);
  }

  // Without WebGL the switch says so and the diagram stays.
  function noWebGl() {
    show("diagram", true);
    button3d.disabled = true;
    button3d.title = "3D needs WebGL, which this browser does not have.";
    if (!document.getElementById("sysview3d-nogl")) {
      const note = document.createElement("p");
      note.id = "sysview3d-nogl";
      note.className = "hint";
      note.textContent = "3D needs WebGL, which this browser does not have. The diagram shows the same system.";
      button3d.parentElement.after(note);
    }
  }

  // Switches to 3D and, with `ref`, selects that body and flies to it. Without WebGL, or when the view cannot be loaded, the
  // diagram stays and the 3D button is turned off with the reason.
  async function choose3d(ref) {
    if (!hasWebGl()) {
      noWebGl();
      return;
    }
    show("3d");
    try {
      await start();
    } catch (err) {
      show("diagram", true);
      button3d.disabled = true;
      button3d.title = "The 3D view could not be loaded.";
      return;
    }
    if (ref) {
      view.select(ref);
      view.flyTo(ref);
    }
  }

  // The switch and the controls under the view. A control does nothing until the view (or its clock, or the sky) exists.
  diagramButton.addEventListener("click", () => show("diagram"));
  button3d.addEventListener("click", () => choose3d(null));
  els.play.addEventListener("click", () => { if (clock) { clock.toggle(); showRate(); } });
  els.slower.addEventListener("click", () => { if (clock) { clock.slower(); showRate(); } });
  els.faster.addEventListener("click", () => { if (clock) { clock.faster(); showRate(); } });
  els.now.addEventListener("click", () => { if (clock) { clock.now(Date.now()); showRate(); } });
  if (els.sky) els.sky.addEventListener("change", () => { if (sky) { if (els.sky.checked) sky.enable(); else sky.disable(); } });
  els.reset.addEventListener("click", () => { if (view) view.reset(); });
  els.recenter.addEventListener("click", () => { if (view) view.recenter(); });
  els.scale.addEventListener("change", () => {
    if (!view) return;
    view.setMode(els.scale.value);
    els.scaleNote.textContent = view.note();
  });

  const params = new URLSearchParams(window.location.search);
  // 3D is the default; a visitor who last chose the diagram gets the diagram.
  // MAP.308: a link to a moon system map (`?scene=planet-<id>`) opens the diagram that holds it.
  if (!params.get("scene") && (params.get("view") === "3d" || params.get("object") || remembered() !== "diagram")) {
    choose3d(params.get("object"));
  }
}
