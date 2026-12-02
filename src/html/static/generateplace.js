// static/generateplace.js
//
// The Add sectors form (web/templates/generate_task.html, ADM.108): shows the one choice that is made, the way to name
// a place or the grid range, and hides the rest. Without script every choice is shown and the radios still decide
// what is posted (`web/generate_page.where`).

// Shows the elements of `root` whose `attribute` is `value` and hides every other element that carries the attribute.
function show(root, attribute, value) {
  for (const panel of root.querySelectorAll(`[${attribute}]`)) {
    panel.hidden = panel.getAttribute(attribute) !== value;
  }
}

// The value of the ticked radio button named `name`, or null when none is ticked.
function checked(root, name) {
  const radio = root.querySelector(`input[name="${name}"]:checked`);
  return radio ? radio.value : null;
}

// Wires one Add sectors form: after every change only the panels of the ticked choices show. The class `tabs-on` tells the style
// sheet that the script runs, and it then draws the radio buttons of the places as tabs.
export function init(root) {
  // The panel of the ticked "what", of the ticked "place" and of the ticked grid "mode", and each part several places share
  // (`data-place-shared` lists those places, separated by spaces).
  const update = () => {
    show(root, "data-what-panel", checked(root, "what"));
    show(root, "data-place-panel", checked(root, "place"));
    show(root, "data-grid-panel", checked(root, "mode"));
    for (const shared of root.querySelectorAll("[data-place-shared]")) {
      shared.hidden = !shared.getAttribute("data-place-shared").split(" ").includes(checked(root, "place"));
    }
  };
  root.addEventListener("change", update);
  root.classList.add("tabs-on");
  update();
}

// Every Add sectors form of the page.
document.querySelectorAll("[data-add-sectors]").forEach(init);
