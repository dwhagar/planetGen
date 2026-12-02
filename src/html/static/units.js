// html/static/units.js
//
// Shows every server-rendered measurement in the reader's unit system
// (UX.78). The server writes each one as <span class="qty" data-q="length"
// data-si="384400000">384,400 km</span> with the Automatic text
// (planetgen/web/lib/fmt.py `quantity_html`); this re-renders it from the SI
// value with the shared unit ladders, and runs the "Units" button in the
// settings menu that cycles Automatic, Metric only and Customary. Without
// script the page reads correctly in Automatic. Panels built by other
// scripts read the saved preference through unitladder.js when they render.

// This module's own `?v=` query, so that what it imports is loaded at the same version.
const VERSION_QUERY = new URL(import.meta.url).search;
const { LADDERS, formatQuantity } = await import(`./unitladder.js${VERSION_QUERY}`);
const { LABELS, SYSTEMS, setUnitSystem, unitSystem } = await import(`./unitpreference.js${VERSION_QUERY}`);

// Rewrites every measurement under `root` (the whole page when none is given) from its SI value, in the unit system `system`.
// One marked `data-nc` is written without the companion units beside it. One whose kind has no ladder, or whose value is not a
// number, stays as the server wrote it.
function render(root, system) {
  for (const node of (root || document).querySelectorAll(".qty[data-q][data-si]")) {
    const ladder = LADDERS[node.dataset.q];
    const value = Number(node.dataset.si);
    if (ladder && Number.isFinite(value)) {
      node.textContent = formatQuantity(ladder, value, { companions: !node.hasAttribute("data-nc"), system });
    }
  }
}

// A color chip of a description (GEN.420) is <span class="swatch" data-colour="#99bfff">; the page's policy forbids a style
// attribute, so the color is set here through the style object, which it allows. Without script the word beside it still reads.
function paintSwatches(root) {
  for (const node of (root || document).querySelectorAll(".swatch[data-colour]")) {
    node.style.backgroundColor = node.dataset.colour;
  }
}

// Writes a unit system on a Units button.
function label(button, system) {
  button.textContent = `Units: ${LABELS[system]}`;
}

// Sets the page up for the saved unit system: marks it on `<html data-units>`, rewrites the measurements unless it is Automatic
// (which the server already wrote), paints the swatches, and shows and wires every Units button. A click steps to the next
// system, saves it, rewrites the page, relabels the buttons and tells the other scripts with a `planetgen:units` event.
function wire() {
  const system = unitSystem();
  document.documentElement.dataset.units = system;
  if (system !== "auto") {
    render(document, system);
  }
  paintSwatches(document);
  for (const button of document.querySelectorAll("[data-units-toggle]")) {
    label(button, system);
    button.hidden = false;
    button.addEventListener("click", () => {
      const next = setUnitSystem(SYSTEMS[(SYSTEMS.indexOf(unitSystem()) + 1) % SYSTEMS.length]);
      document.documentElement.dataset.units = next;
      render(document, next);
      for (const other of document.querySelectorAll("[data-units-toggle]")) {
        label(other, next);
      }
      document.dispatchEvent(new CustomEvent("planetgen:units", { detail: { system: next } }));
    });
  }
}

wire();
// Quantities added after load (a panel a script builds) call this.
window.planetgenRenderQuantities = (root) => {
  render(root, unitSystem());
  paintSwatches(root);
};
