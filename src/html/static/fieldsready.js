// html/static/fieldsready.js
//
// The form fields are Shoelace elements (UX.125, templates/partials/ui_fields.html), defined by components.js a moment
// after the page's own scripts first run. Until then an `sl-input` has no `value`, no `checked` and no events, so a
// script that reads or listens to the fields waits for `fieldsReady()` first. It resolves when the three field elements
// are defined, or after WAIT_MS if they never are (the page then shows the plain twins in its <noscript> and the
// script finds no field to drive), or at once where there is no custom element registry.

// How long `fieldsReady` waits for the field elements before it resolves without them, in milliseconds.
export const WAIT_MS = 3000;
// The Shoelace elements the form fields are made of; `fieldsReady` waits until all three are defined.
export const FIELD_ELEMENTS = ["sl-input", "sl-select", "sl-checkbox"];

// A promise that resolves when a script may read and listen to the form fields (the three ways are at the top of the file).
// It never rejects, and what it resolves with means nothing.
export function fieldsReady() {
  if (typeof customElements === "undefined") return Promise.resolve();
  const defined = Promise.all(FIELD_ELEMENTS.map((name) => customElements.whenDefined(name)));
  const gaveUp = new Promise((resolve) => setTimeout(resolve, WAIT_MS));
  return Promise.race([defined, gaveUp]);
}
