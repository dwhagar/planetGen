// static/generatestarmix.js
//
// The Generate page's star mix (TODO ADM.45): single stars, close binaries and
// wide pairs are shares of systems that must total exactly 100%. This keeps a
// running total next to them and says in words which way to move; the server
// refuses a set that is off (planetgen.generation.prevalence.star_mix_prevalences).

// How far from 100 the total may be and still count as right, in percentage points: the server's own allowance
// (`prevalence.STAR_MIX_TOTAL_TOLERANCE`).
export const TOLERANCE = 0.01;

// The sentence for shares totalling `total`.
export function totalText(total) {
  if (!Number.isFinite(total)) return "Every share needs a number.";
  const rounded = Math.round(total * 1e4) / 1e4;
  if (Math.abs(total - 100) <= TOLERANCE) return "Total " + rounded + "%. That is right.";
  const verb = total > 100 ? "Lower" : "Raise";
  return "Total " + rounded + "%, not 100%. " + verb + " one of them by " + Math.round(Math.abs(total - 100) * 1e4) / 1e4 + " points.";
}

// Wires every star mix block of the page (`data-star-mix`): the line under the shares (`data-star-mix-total`) follows the typing
// and carries the class `error` while the total is off. Returns each block's update function.
export function init() {
  return Array.from(document.querySelectorAll("[data-star-mix]")).map((box) => {
    const inputs = Array.from(box.querySelectorAll("sl-input, input"));
    const out = box.querySelector("[data-star-mix-total]");
    // A blank share makes the total NaN, which reads "Every share needs a number."
    const update = () => {
      const total = inputs.reduce((sum, input) => sum + (input.value === "" ? NaN : Number(input.value)), 0);
      out.textContent = totalText(total);
      out.classList.toggle("error", !(Math.abs(total - 100) <= TOLERANCE));
    };
    inputs.forEach((input) => input.addEventListener("input", update));
    update();
    return update;
  });
}

// Imported with this module's own `?v=` query, as systemmap.js explains.
const VERSION_QUERY = new URL(import.meta.url).search;
const { fieldsReady } = await import(`./fieldsready.js${VERSION_QUERY}`);
await fieldsReady();
init();
