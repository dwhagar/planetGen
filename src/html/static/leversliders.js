// static/leversliders.js
//
// The Generate page's galaxy measures as sliders (templates/partials/generate_fields.html `lever_input`; Boss, 2026-11-12).
// Each number or length row of the lever table (planetgen/galaxy/dials.py) has its title, an unlabeled Default tick box beside
// the typed box, and a slider bar under them; the help text is behind a ? button beside the title. Ticked (the starting state)
// is Default, which is Auto: the box is blank and disabled (so the plan gets no flag) and the bar is disabled at the
// middle of what Auto draws (data-default). Unticked, the box takes that value and the bar and the box move it. The bar
// is sticky: dragged near that Auto mark it snaps onto it. The typed box is the form field (name = the lever), so
// the server still reads blank as Auto and the page works without this script, typed into.
//
// generatelevers.js turns a box off for a galaxy too light to have a halo (data-locked on the box and a "lever-lock"
// event); a locked measure unticks, grays and ignores the bar.

// This module's own `?v=` query, so that what it imports is loaded at the same version.
const VERSION_QUERY = new URL(import.meta.url).search;
const { fieldsReady } = await import(`./fieldsready.js${VERSION_QUERY}`);
await fieldsReady();

// How many positions a bar has: its range input runs from 0 to this, whatever the measure's own range.
const POSITIONS = 1000;
const STICK = 14; // positions either side of the Auto mark the bar snaps from (1.4 percent of its length)

// Four significant figures for a bar value: the bar is coarse and float noise should never reach a box.
const clean = (value) => (value === 0 ? 0 : Number(Number(value).toPrecision(4)));

// One measure's row: the Default tick box (`data-lever-set`), the typed box (`data-lever`, the form field) and the bar
// (`data-lever-range`). The root's data attributes describe the measure: its kind (`int`, `length`, or a plain number), its least
// and greatest value, whether the bar is logarithmic (`data-log`), how close to zero a value may come (`data-min-abs`), the Auto
// mark (`data-default`), and for a length its unit and the factor of each unit that may be typed (`data-factors`).
class LeverSlider {
  constructor(root) {
    this.root = root;
    this.tick = root.querySelector("[data-lever-set]");
    this.box = root.querySelector("[data-lever]");
    this.range = root.querySelector("[data-lever-range]");
    this.kind = root.dataset.kind;
    this.min = Number(root.dataset.min);
    this.max = Number(root.dataset.max);
    this.log = "log" in root.dataset;
    this.minAbs = "minAbs" in root.dataset ? Number(root.dataset.minAbs) : null;
    this.auto = Number(root.dataset.default);
    this.unit = root.dataset.unit || "";
    this.factors = root.dataset.factors ? JSON.parse(root.dataset.factors) : {};
    this.locked = !!this.box.dataset.locked;
    this.range.hidden = false;
    this.tick.addEventListener("sl-change", () => this.toggle());
    this.tick.addEventListener("change", () => this.toggle());
    this.range.addEventListener("input", () => this.drag());
    this.box.addEventListener("sl-input", () => this.typed());
    this.box.addEventListener("input", () => this.typed());
    root.addEventListener("lever-lock", (event) => this.lock(event.detail.off));
    this.help = root.querySelector("[data-lever-help]");
    this.helpText = root.querySelector("[data-lever-help-text]");
    if (this.help && this.helpText) {
      this.help.hidden = false;
      this.helpText.hidden = true;
      this.help.addEventListener("click", () => {
        this.helpText.hidden = !this.helpText.hidden;
        this.help.setAttribute("aria-expanded", String(!this.helpText.hidden));
      });
    }
    this.sync(this.box.value.trim() !== "");
  }

  // Whether the measure is set by hand: its Default tick box is off, and it is not locked.
  get set() { return !this.tick.checked && !this.locked; }

  // The bar position (0 to `POSITIONS`) of a value, which is first held inside the measure's range; along the logarithm of the
  // value on a logarithmic bar.
  toPosition(value) {
    const clamped = Math.min(Math.max(value, this.min), this.max);
    const share = this.log
      ? (Math.log(clamped) - Math.log(this.min)) / (Math.log(this.max) - Math.log(this.min))
      : (clamped - this.min) / (this.max - this.min);
    return Math.round(share * POSITIONS);
  }

  // The value at a bar position: a whole number for an `int` measure, cut to four significant figures, held inside the range, and
  // moved out to `minAbs` on its side of zero when the measure may not come closer to zero than that.
  fromPosition(position) {
    const share = position / POSITIONS;
    let value = this.log
      ? Math.exp(Math.log(this.min) + share * (Math.log(this.max) - Math.log(this.min)))
      : this.min + share * (this.max - this.min);
    if (this.kind === "int") value = Math.round(value);
    value = Math.min(Math.max(clean(value), this.min), this.max);
    if (this.minAbs !== null && Math.abs(value) < this.minAbs) value = value < 0 ? -this.minAbs : this.minAbs;
    return value;
  }

  // The box text for a value: a length with its unit (kiloparsecs from a thousand).
  text(value) {
    if (this.kind !== "length") return String(value);
    return value >= 1000 && this.factors.kpc ? `${clean(value / this.factors.kpc)}kpc` : `${value}${this.unit}`;
  }

  // The number a box holds in the row's unit, or null when it cannot be placed on the bar (empty, a scale length, junk).
  read() {
    const raw = this.box.value.trim();
    if (raw === "") return null;
    if (this.kind !== "length") {
      const value = Number(raw);
      return Number.isFinite(value) ? value : null;
    }
    const match = /^([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*([A-Za-z]+)$/.exec(raw);
    if (!match || !(match[2] in this.factors)) return null;
    return Number(match[1]) * this.factors[match[2]];
  }

  // Shows the state the tick says: Auto (blank box, bar grayed at the Auto mark) or a value.
  sync(on) {
    this.tick.checked = !(on && !this.locked);
    this.paint();
    const value = this.read();
    this.range.value = this.toPosition(on && value !== null ? value : this.auto);
  }

  // Grays or frees the controls for the present state: the box and the bar work only while the measure is set by hand, the tick
  // box is disabled while the measure is locked, and the row carries the class `lever-slider-auto` while it is on Default.
  paint() {
    const on = this.set;
    this.box.disabled = !on;
    this.range.disabled = !on;
    this.tick.disabled = this.locked;
    this.root.classList.toggle("lever-slider-auto", !on);
  }

  // Fires the `input` event a typed change gives, from the box, so the scripts that follow the form's typing (the shape report,
  // the size line) take in a change this script made.
  announce() {
    this.box.dispatchEvent(new Event("input", { bubbles: true }));
  }

  // The tick box was clicked. Unticked: the box takes the Auto value unless it already holds one the bar can place, and the bar
  // moves there. Ticked: the box is emptied and the bar goes back to the Auto mark. A locked measure ignores the click.
  toggle() {
    if (this.locked) return;
    if (!this.tick.checked) {
      if (this.read() === null) this.box.value = this.text(this.auto);
      this.paint();
      this.range.value = this.toPosition(this.read() ?? this.auto);
    } else {
      this.box.value = "";
      this.paint();
      this.range.value = this.toPosition(this.auto);
    }
    this.announce();
  }

  // The bar was moved. Within `STICK` positions of the Auto mark it snaps onto the mark and the box shows the Auto value itself;
  // anywhere else the box shows the value at the position.
  drag() {
    let position = Number(this.range.value);
    const mark = this.toPosition(this.auto);
    const sticky = Math.abs(position - mark) <= STICK;
    if (sticky) position = mark;
    this.range.value = position;
    this.box.value = this.text(sticky ? this.auto : this.fromPosition(position));
    this.announce();
  }

  // The box was typed into: the bar follows a value it can place, unless the bar is being dragged (the box then changes because
  // of the bar).
  typed() {
    const value = this.read();
    if (value !== null && !this.range.matches(":active")) this.range.value = this.toPosition(value);
  }

  // generatelevers.js turned the measure off (`off` true) or back on. Off ticks Default and returns the bar to the Auto mark;
  // either way the controls are repainted.
  lock(off) {
    this.locked = !!off;
    if (off) {
      this.tick.checked = true;
      this.range.value = this.toPosition(this.auto);
    }
    this.paint();
  }
}

// Every measure row that has all three controls gets its slider, kept on the row as `leverSlider`.
for (const root of document.querySelectorAll("[data-lever-slider]")) {
  if (root.querySelector("[data-lever-set]") && root.querySelector("[data-lever]") && root.querySelector("[data-lever-range]")) {
    root.leverSlider = new LeverSlider(root);
  }
}
