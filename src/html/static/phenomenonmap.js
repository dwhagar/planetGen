// html/static/phenomenonmap.js
//
// Real interactive zoom/pan for a stellar phenomenon's own AU-scale
// diagram (planetgen/web/maps/phenomenonmap.py) -- wires the shared
// static/mapzoom.js viewBox zoom/pan onto #phenomenonmap-svg, plus the
// +/-/Reset buttons and a live "~X AU/ly across" scale readout.
//
// Unlike the old flat galaxymap.js (superseded by a real 3D scene, see
// planetgen/web/maps/galaxymap3d.py) once did, converting a separate px-per-ly ratio,
// render_phenomenon_map_panel draws every shape in real AU coordinates
// directly -- this diagram's own SVG user units ARE astronomical units,
// one-to-one -- so the live viewBox width itself already IS the current
// "how many AU across" figure, no extra scale-factor lookup needed. No
// linked markers live inside this diagram (it's a passive
// to-scale drawing, not a clickable map), so mapzoom.js's own click-vs-
// drag gate has nothing to protect here -- it's simply inert.

// This module's own `?v=` query, so that what it imports is loaded at the same version.
const VERSION_QUERY = new URL(import.meta.url).search;
const { formatDistanceAu } = await import(`./unitladder.js${VERSION_QUERY}`);

(function () {
  "use strict";

  // The viewBox is in AU; the readout goes through the shared ladder.
  function formatSpan(auValue) {
    return formatDistanceAu(auValue);
  }

  // Wires the diagram's zoom and pan, its three buttons and the readout; nothing when the diagram or mapzoom.js is not on the page.
  function init() {
    var svg = document.getElementById("phenomenonmap-svg");
    var scaleEl = document.getElementById("phenomenonmap-scale");
    var controls = document.getElementById("phenomenonmap-controls");
    if (!svg || typeof window.planetgenInitSvgZoomPan !== "function") {
      return;
    }

    // Makes the readout say how wide the view is (`box.w`, in AU).
    function updateScale(box) {
      if (!scaleEl) {
        return;
      }
      scaleEl.textContent = "≈ " + formatSpan(box.w) + " across";
    }

    var zoomInBtn = controls ? controls.querySelector('[data-action="zoom-in"]') : null;
    var zoomOutBtn = controls ? controls.querySelector('[data-action="zoom-out"]') : null;
    var resetBtn = controls ? controls.querySelector('[data-action="reset"]') : null;

    var controller = window.planetgenInitSvgZoomPan(svg, {
      zoomInBtn: zoomInBtn,
      zoomOutBtn: zoomOutBtn,
      resetBtn: resetBtn,
      onChange: updateScale,
    });

    updateScale(controller.getBox());
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
