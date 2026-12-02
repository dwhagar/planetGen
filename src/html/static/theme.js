// html/static/theme.js
//
// Light / dark / system theme switch. Loaded as a plain blocking script in
// the <head>, before style.css (planetgen/web/templates/base.html), so the
// saved choice is applied to <html data-theme="..."> before the first
// paint and the page never flashes the OS theme first. A separate file
// because the site's Content-Security-Policy allows no inline script.
//
// "system" means no data-theme attribute at all: style.css then follows
// prefers-color-scheme. localStorage can be missing or throw (private
// windows, blocked site data), so every access is guarded; without it the
// switch still works for the current page.
//
// The map canvases read their colors from the CSS tokens when they start,
// so they pick up a change on the next page view.

(function () {
  "use strict";

  // The localStorage key the choice is kept under; no key means "system".
  var KEY = "planetgen-theme";
  // The choices, in the order a click on the switch steps through them.
  var ORDER = ["system", "light", "dark"];
  // What the switch calls each choice.
  var LABELS = { system: "System", light: "Light", dark: "Dark" };
  var root = document.documentElement;

  // The saved choice; "system" when none is saved, the saved value is not a choice, or the storage cannot be read.
  function saved() {
    try {
      var value = window.localStorage.getItem(KEY);
      return ORDER.indexOf(value) >= 0 ? value : "system";
    } catch (e) {
      return "system";
    }
  }

  // Saves a choice; "system" is saved by taking the key away.
  function store(value) {
    try {
      if (value === "system") {
        window.localStorage.removeItem(KEY);
      } else {
        window.localStorage.setItem(KEY, value);
      }
    } catch (e) {
      // Not remembered; still applied to this page.
    }
  }

  // Browser UI color: the page ships one theme-color per OS scheme
  // (media="(prefers-color-scheme: ...)"). An explicit choice points both
  // at that theme's color; "system" restores each one's own.
  function applyThemeColor(theme) {
    var metas = document.querySelectorAll('meta[name="theme-color"]');
    var chosen = null;
    for (var i = 0; i < metas.length; i++) {
      var meta = metas[i];
      if (!meta.hasAttribute("data-own-content")) {
        meta.setAttribute("data-own-content", meta.getAttribute("content"));
      }
      if (theme !== "system" && (meta.getAttribute("media") || "").indexOf(theme) >= 0) {
        chosen = meta.getAttribute("data-own-content");
      }
    }
    for (var j = 0; j < metas.length; j++) {
      metas[j].setAttribute("content", chosen || metas[j].getAttribute("data-own-content"));
    }
  }

  // Puts the choice on `<html>`: `data-theme` for light or dark, no attribute for system.
  function apply(theme) {
    if (theme === "system") {
      root.removeAttribute("data-theme");
    } else {
      root.setAttribute("data-theme", theme);
    }
  }

  // Applied at once, while the head is still being read, so the first paint already has it.
  var current = saved();
  apply(current);

  // Once the page is parsed: sets the browser's own color for the choice, then shows and wires every switch (`data-theme-toggle`).
  // A click steps to the next choice, applies it, saves it and writes it on the switches.
  function wire() {
    applyThemeColor(current);
    var buttons = document.querySelectorAll("[data-theme-toggle]");
    // Writes the present choice on every switch, with the same in its tooltip.
    function label() {
      for (var i = 0; i < buttons.length; i++) {
        buttons[i].textContent = "Theme: " + LABELS[current];
        buttons[i].setAttribute("title", "Colour theme: " + LABELS[current] + ". Click to change.");
      }
    }
    for (var i = 0; i < buttons.length; i++) {
      buttons[i].hidden = false;
      buttons[i].addEventListener("click", function () {
        current = ORDER[(ORDER.indexOf(current) + 1) % ORDER.length];
        apply(current);
        applyThemeColor(current);
        store(current);
        label();
      });
    }
    label();
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", wire);
  } else {
    wire();
  }
})();
