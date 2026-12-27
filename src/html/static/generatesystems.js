// static/generatesystems.js
//
// The live count of star systems under the radius and density boxes of the Add sectors form's random start (web/templates/generate_task.html).
// It is the sphere's volume times the star systems per cubic parsec at the density: the Sun's neighborhood is density 1.0 and holds `data-rate`
// systems per cubic parsec (the number the generator's own checks use, web/generate_page.py). A rough guide, not a count: the real run fills
// the sectors whose centers are in the sphere, the density changes with the place, and a sphere past the galaxy's edge holds fewer.

// This module's own `?v=` query, so that what it imports is loaded at the same version.
const VERSION_QUERY = new URL(import.meta.url).search;
const { formatNumber } = await import(`./numberformat.js${VERSION_QUERY}`);

// How many systems a sphere of `radiusPc` holds at `density` times the Sun's neighborhood's `rate` per cubic parsec.
export function estimateSystems(radiusPc, density, rate) {
  return (4 / 3) * Math.PI * Math.pow(radiusPc, 3) * density * rate;
}

// A whole number with thousands separators, rounded to two significant figures over 100.
export function roundedCount(count) {
  if (count >= 100) {
    const scale = Math.pow(10, Math.floor(Math.log10(count)) - 1);
    count = Math.round(count / scale) * scale;
  } else {
    count = Math.round(count);
  }
  return formatNumber(count);
}

// The line for the boxes' values (blank text is a blank box).
export function line(radiusText, densityText, rate, defaultRadius) {
  const radius = radiusText === "" ? defaultRadius : Number(radiusText);
  if (!(radius > 0)) {
    return "";
  }
  const density = densityText === "" ? 1 : Number(densityText);
  if (!(density > 0)) {
    return "";
  }
  const count = roundedCount(estimateSystems(radius, density, rate));
  const where = densityText === ""
    ? "in space as dense as the Sun's neighborhood (density 1.0); sparser space holds fewer, the denser core more"
    : `if the area is as dense as the minimum, ${density} times the Sun's neighborhood; a denser spot holds more`;
  return `About ${count} star systems within ${radius} pc, ${where}. A rough guide: a sphere that reaches the galaxy's edge holds fewer.`;
}

for (const note of document.querySelectorAll("[data-system-estimate]")) {
  const form = note.closest("form");
  const rate = Number(note.dataset.rate);
  const defaultRadius = Number(note.dataset.defaultRadius);
  const update = () => {
    const text = (name) => {
      const box = form.querySelector(`[name="${name}"]`);
      return box ? String(box.value || "").trim() : "";
    };
    const words = line(text("radius_pc"), text("min_start_density"), rate, defaultRadius);
    note.textContent = words;
    note.hidden = !words;
  };
  form.addEventListener("input", update);
  form.addEventListener("change", update);
  form.addEventListener("sl-input", update);
  update();
}
