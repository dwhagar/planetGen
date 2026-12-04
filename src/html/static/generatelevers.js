// static/generatelevers.js
//
// The Generate page's shape dials (web/templates/generate.html, GEN.606): a galaxy lighter than the halo thresholds has
// no dark halo or no stellar halo, so when the stellar mass is typed the Halo options that cannot apply are turned off
// and the reason is shown. The server refuses them as well (galaxy.shape_draw.plan_shape), so without JavaScript a
// plan with such a value stops with the same reason.
//
// GEN.617: under the dials a line says how dense the galaxy is and how much of it the outline holds, the numbers
// `planetgen plan` prints (the server works them out with the same code, `generation.plan_outline`), with a warning
// when the disk is thin and a refusal when the outline would be empty.

// Imported with this module's own `?v=` query, as systemmap.js explains.
const VERSION_QUERY = new URL(import.meta.url).search;
const { fieldsReady } = await import(`./fieldsready.js${VERSION_QUERY}`);
await fieldsReady();

// Turns the Halo dials that cannot apply at the typed stellar mass off, and back on: under the mass box's
// `data-no-dark-halo-below` the dial `halo_ratio`, under its `data-simple-below` the dial `stellar_halo_share`. A dial turned off
// is disabled, emptied and marked `data-locked`. The reason (`data-halo-reason`) shows while either is off. A blank or unreadable
// mass turns nothing off.
function update(mass) {
  const form = mass.closest("form");
  const value = mass.value.trim() === "" ? null : Number(mass.value);
  const noDarkHalo = value !== null && Number.isFinite(value) && value < Number(mass.dataset.noDarkHaloBelow);
  const simple = value !== null && Number.isFinite(value) && value < Number(mass.dataset.simpleBelow);
  const switches = { halo_ratio: noDarkHalo, stellar_halo_share: simple };
  for (const [name, off] of Object.entries(switches)) {
    for (const input of form.querySelectorAll(`[data-lever="${name}"]`)) {
      input.dataset.locked = off ? "1" : "";
      input.disabled = off;
      if (off) input.value = "";
      // The measure's slider (leversliders.js) unticks and grays with its box.
      input.dispatchEvent(new CustomEvent("lever-lock", { bubbles: true, detail: { off } }));
    }
  }
  for (const note of form.querySelectorAll("[data-halo-reason]")) {
    note.hidden = !(noDarkHalo || simple);
  }
}

// Every stellar mass box: follow the typing, and set the dials once for the value the page came with.
for (const mass of document.querySelectorAll('[data-lever="mass"]')) {
  mass.addEventListener("input", () => update(mass));
  update(mass);
}

// Writes the server's answer in the report line, one line of text each: the error alone when there is one; otherwise the line of
// numbers (with a note when the dials left on Auto were drawn from a sample seed), each warning, and the refusal as an error.
function showReport(note, answer) {
  note.replaceChildren();
  // Adds one line of text, with a class when one is given.
  const add = (text, className) => {
    const line = document.createElement("span");
    line.textContent = text;
    if (className) line.className = className;
    note.append(line, document.createElement("br"));
  };
  if (answer.error) return add(answer.error, "error");
  add(answer.line + (answer.sample ? " (the dials left on Auto are drawn from a sample seed here)" : ""));
  for (const warning of answer.warnings) add(`Warning: ${warning}`);
  if (answer.refusal) add(`Refused: ${answer.refusal}`, "error");
}

// Each report line (`data-shape-report`) asks the address in its `data-url` about the dials of the form it sits in: when the page
// opens, and 400 milliseconds after each change.
for (const note of document.querySelectorAll("[data-shape-report]")) {
  const form = note.closest("form");
  let timer = null;
  let sent = 0;
  // Sends the dials that are on and filled in, and shows the answer unless a newer ask went out meanwhile. A failed ask empties
  // the line.
  const ask = async () => {
    const query = new URLSearchParams();
    for (const input of form.querySelectorAll("[data-lever]")) {
      if (!input.disabled && input.name && input.value.trim() !== "") query.set(input.name, input.value.trim());
    }
    const mine = ++sent;
    try {
      const response = await fetch(`${note.dataset.url}?${query}`, { headers: { Accept: "application/json" } });
      const answer = await response.json();
      if (mine === sent) showReport(note, answer);
    } catch (error) {
      if (mine === sent) note.textContent = "";
    }
  };
  form.addEventListener("input", () => { clearTimeout(timer); timer = setTimeout(ask, 400); });
  form.addEventListener("change", () => { clearTimeout(timer); timer = setTimeout(ask, 400); });
  form.addEventListener("sl-change", () => { clearTimeout(timer); timer = setTimeout(ask, 400); });
  ask();
}
