// html/static/galaxyminimap.js
//
// MAP.75: the Galaxy Map's mini map, a second camera on the same renderer rather than a renderer of its own (docs/design/interface/
// map-ui-and-frontend-libraries.md section 5.5). It is the whole galaxy seen from outside, from the direction the main camera looks
// along, with a cross where the main view is centered and a line to where its eye is: the picture that says "you are here".
//
// One WebGL context: the main pass draws the whole canvas, then this draws a small square in a corner of it with the scissor test on,
// the depth buffer cleared inside the square, and its own scene and camera, so nothing of the main scene (its shaders read the main
// camera and the canvas size) has to know about it. Its zoom policy is MAP.61's "locked" one (mapcontrol.js): the camera stays at the
// distance that fits the galaxy and neither the wheel nor the buttons move it.

const VERSION_QUERY = new URL(import.meta.url).search;
const MC = await import(`./mapcontrol.js${VERSION_QUERY}`);

// The share of the canvas's short side the square takes, its bounds in CSS pixels, and the margin from the corner.
export const MINI_SHARE = 0.26;
export const MINI_MIN_SIDE = 96;
export const MINI_MAX_SIDE = 220;
export const MINI_MARGIN = 12;
// A canvas whose short side is under this has no room for it.
export const MINI_MIN_CANVAS = 320;
// A canvas narrower than this (a phone held upright) is not given a corner of its picture: the mini map is drawn into a second small canvas
// below the map instead (the design's section 5.5), so it covers none of the stars.
export const STRIP_BELOW = 520;
export const STRIP_MAX_SIDE = 180;
// The galaxy fills this share of the square's half-width.
const FIT_SHARE = 0.86;

// The zoom policy of the mini map: locked, so the camera stays at its fit.
export const MINI_POLICY = MC.zoomPolicy(MC.ZOOM_LOCKED);

// The square of the canvas (CSS pixels, origin at the bottom left like the renderer's) the mini map takes in the bottom right
// corner, or null when the canvas is too small for it.
export function miniRect(canvasWidth, canvasHeight) {
  const shortSide = Math.min(canvasWidth, canvasHeight);
  if (!(shortSide >= MINI_MIN_CANVAS)) return null;
  const side = Math.round(Math.max(MINI_MIN_SIDE, Math.min(MINI_MAX_SIDE, shortSide * MINI_SHARE)));
  return { x: canvasWidth - side - MINI_MARGIN, y: MINI_MARGIN, side: side };
}

// The square the mini map is drawn into for the strip below a narrow map (CSS pixels, origin bottom left like the renderer's, in the canvas's
// own corner: the main pass draws over it a moment later), or null when the canvas is not narrow or has no room.
export function stripRect(canvasWidth, canvasHeight) {
  if (!(canvasWidth < STRIP_BELOW) || !(Math.min(canvasWidth, canvasHeight) >= MINI_MIN_SIDE)) return null;
  const side = Math.round(Math.max(MINI_MIN_SIDE, Math.min(STRIP_MAX_SIDE, canvasWidth * 0.6, canvasHeight * 0.45)));
  return { x: 0, y: 0, side: side };
}

// How far the mini camera stands from the galaxy's center so a sphere of `galaxyRadius` fills FIT_SHARE of the square, for a camera
// of `fovDeg` degrees (the vertical field of a square view). The locked policy returns exactly this whatever distance is asked.
export function miniFitDistance(galaxyRadius, fovDeg) {
  const half = (fovDeg * Math.PI) / 360;
  return (galaxyRadius / FIT_SHARE) / Math.sin(half);
}

// Where the mini camera stands: `distance` from the origin along the direction the main camera's orbit (theta from +x in the xy
// plane, phi from +z, radians) looks from.
export function miniEyeAt(orbit, distance) {
  const sinPhi = Math.sin(orbit.phi);
  return [distance * sinPhi * Math.cos(orbit.theta), distance * sinPhi * Math.sin(orbit.theta), distance * Math.cos(orbit.phi)];
}

// The vertices (as flat x, y, z pairs for a THREE.LineSegments) of the galaxy's outline: rings in the plane at a third, two thirds and
// the whole radius, a pair of thin rings above and below the disk's edge so its thickness reads, and the two axes of the plane.
export function outlineSegments(galaxyRadius, ringSegments) {
  const steps = ringSegments || 64;
  const out = [];
  // One ring of `steps` segments round the galaxy's axis, of `radius`, at `height` above the plane.
  function ring(radius, height) {
    for (let i = 0; i < steps; i++) {
      const a = (i / steps) * 2 * Math.PI;
      const b = ((i + 1) / steps) * 2 * Math.PI;
      out.push(radius * Math.cos(a), radius * Math.sin(a), height, radius * Math.cos(b), radius * Math.sin(b), height);
    }
  }
  ring(galaxyRadius / 3, 0);
  ring((2 * galaxyRadius) / 3, 0);
  ring(galaxyRadius, 0);
  ring(galaxyRadius, galaxyRadius * 0.05);
  ring(galaxyRadius, -galaxyRadius * 0.05);
  out.push(-galaxyRadius, 0, 0, galaxyRadius, 0, 0, 0, -galaxyRadius, 0, 0, galaxyRadius, 0);
  return out;
}

// The cross at the main view's center and the line to its eye, as segments: `target` and `eye` in parsecs, `arm` the cross's half-width.
export function markerSegments(target, eye, arm) {
  const [tx, ty, tz] = target;
  return [
    tx - arm, ty, tz, tx + arm, ty, tz,
    tx, ty - arm, tz, tx, ty + arm, tz,
    tx, ty, tz - arm, tx, ty, tz + arm,
    tx, ty, tz, eye[0], eye[1], eye[2],
  ];
}

// The footprint of `blocks` (each with `bounds`: r0, r1 radii, t0, t1 longitudes, c0, c1 colatitudes, as the stage's blocks carry) in the
// galaxy plane, as flat x, y, z pairs for LineSegments: the two arcs and the two radial edges of each block's ring sector. A block
// with an inner radius of 0 has no inner arc and its radial edges start at the center.
export function blockOutlineSegments(blocks, arcStep) {
  const step = arcStep || Math.PI / 16;
  const out = [];
  blocks.forEach(function (block) {
    const b = block.bounds;
    if (!b) return;
    const pieces = Math.max(1, Math.ceil((b.t1 - b.t0) / step));
    [b.r0, b.r1].forEach(function (r) {
      if (!(r > 0)) return;
      for (let i = 0; i < pieces; i++) {
        const a = b.t0 + ((b.t1 - b.t0) * i) / pieces;
        const c = b.t0 + ((b.t1 - b.t0) * (i + 1)) / pieces;
        out.push(r * Math.cos(a), r * Math.sin(a), 0, r * Math.cos(c), r * Math.sin(c), 0);
      }
    });
    [b.t0, b.t1].forEach(function (t) {
      out.push(Math.max(0, b.r0) * Math.cos(t), Math.max(0, b.r0) * Math.sin(t), 0, b.r1 * Math.cos(t), b.r1 * Math.sin(t), 0);
    });
  });
  return out;
}

// The coarse star layer: one point at the middle of each of `blocks` (x, y, z flat), and a `weight` 0 to 1 for each from `totals` (how
// many sectors each block can hold, `null` for one that is not known: an even weight), the largest total being 1.
export function coarsePoints(blocks, totals) {
  const positions = [];
  const weights = [];
  let top = 0;
  blocks.forEach(function (block, i) { top = Math.max(top, (totals && totals[i]) || 0); });
  blocks.forEach(function (block, i) {
    const b = block.bounds;
    if (!b) return;
    const r = (Math.max(0, b.r0) + b.r1) / 2;
    const t = (b.t0 + b.t1) / 2;
    const c = (b.c0 + b.c1) / 2;
    positions.push(r * Math.sin(c) * Math.cos(t), r * Math.sin(c) * Math.sin(t), r * Math.cos(c));
    weights.push(top > 0 && totals && totals[i] ? totals[i] / top : 0.5);
  });
  return { positions: positions, weights: weights };
}

// Where a point of the mini map's square lands on the galaxy plane at height `planeZ`: the camera stands at `eye` (an array), looks at the
// origin with +z up and has a vertical field of `fovDeg` over the square; `px`, `py` are CSS pixels from the canvas's top left (the pointer's),
// `rect` the square `miniRect` gave (its y from the bottom) and `canvasHeight` the canvas's height. Null outside the square, when the ray
// misses the plane, or past the galaxy.
export function planePointAt(eye, fovDeg, rect, canvasHeight, px, py, planeZ, galaxyRadius) {
  const left = px - rect.x;
  const up = canvasHeight - py - rect.y;
  if (left < 0 || up < 0 || left > rect.side || up > rect.side) return null;
  const nx = (left / rect.side) * 2 - 1;
  const ny = (up / rect.side) * 2 - 1;
  const length = Math.hypot(eye[0], eye[1], eye[2]);
  const f = [-eye[0] / length, -eye[1] / length, -eye[2] / length];
  // right = forward x +z, up = right x forward (a view straight along z has no right: take +x).
  let r = [f[1], -f[0], 0];
  const rl = Math.hypot(r[0], r[1]);
  r = rl < 1e-9 ? [1, 0, 0] : [r[0] / rl, r[1] / rl, 0];
  const u = [r[1] * f[2] - r[2] * f[1], r[2] * f[0] - r[0] * f[2], r[0] * f[1] - r[1] * f[0]];
  const t = Math.tan((fovDeg * Math.PI) / 360);
  const dir = [f[0] + nx * t * r[0] + ny * t * u[0], f[1] + nx * t * r[1] + ny * t * u[1], f[2] + nx * t * r[2] + ny * t * u[2]];
  if (Math.abs(dir[2]) < 1e-9) return null;
  const k = (planeZ - eye[2]) / dir[2];
  if (!(k > 0)) return null;
  const x = eye[0] + dir[0] * k;
  const y = eye[1] + dir[1] * k;
  if (Math.hypot(x, y) > galaxyRadius * 1.02) return null;
  return [x, y, planeZ];
}

// The mini map on `renderer`. `options`: galaxyRadius (pc), fovDeg (default 50), accent, outline and panel colors (hex numbers, each
// with a default) and `strip` (the small canvas below a narrow map, or none).
export function createMiniMap(THREE, renderer, options) {
  const radius = options.galaxyRadius;
  const fovDeg = options.fovDeg || 50;
  const distance = MC.clampDistance(MINI_POLICY, 0, miniFitDistance(radius, fovDeg));
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(fovDeg, 1, distance * 0.01, distance * 4);
  camera.up.set(0, 0, 1);

  const outlineGeometry = new THREE.BufferGeometry();
  outlineGeometry.setAttribute("position", new THREE.Float32BufferAttribute(outlineSegments(radius), 3));
  scene.add(new THREE.LineSegments(outlineGeometry, new THREE.LineBasicMaterial({ color: options.outline || 0x8a93b8, transparent: true, opacity: 0.7, depthTest: false })));

  const markerPositions = new Float32Array(8 * 3);
  const markerGeometry = new THREE.BufferGeometry();
  markerGeometry.setAttribute("position", new THREE.BufferAttribute(markerPositions, 3));
  const marker = new THREE.LineSegments(markerGeometry, new THREE.LineBasicMaterial({ color: options.accent || 0xffd24a, depthTest: false }));
  marker.frustumCulled = false;
  scene.add(marker);

  // The coarse star layer (one point per galaxy block, brighter where it holds more) and the outline of the blocks the main view shows.
  const coarseGeometry = new THREE.BufferGeometry();
  const coarse = new THREE.Points(coarseGeometry, new THREE.PointsMaterial({ size: 2.4, sizeAttenuation: false, vertexColors: true, transparent: true, depthTest: false }));
  coarse.frustumCulled = false;
  scene.add(coarse);
  const viewGeometry = new THREE.BufferGeometry();
  viewGeometry.setAttribute("position", new THREE.Float32BufferAttribute([], 3));
  const viewLines = new THREE.LineSegments(viewGeometry, new THREE.LineBasicMaterial({ color: options.accent || 0xffd24a, transparent: true, opacity: 0.85, depthTest: false }));
  viewLines.frustumCulled = false;
  scene.add(viewLines);
  let coarseCount = 0;
  let shownBlocks = null;
  let shownLines = 0;
  let lastCanvasHeight = 0;

  // The galaxy's blocks as the coarse layer: `totals[i]` is how many sectors `blocks[i]` can hold (or null).
  function setCoarse(blocks, totals) {
    const made = coarsePoints(blocks, totals);
    const colors = made.weights.flatMap(function (w) { const v = 0.25 + 0.75 * w; return [v * 0.8, v * 0.88, v]; });
    coarseGeometry.setAttribute("position", new THREE.Float32BufferAttribute(made.positions, 3));
    coarseGeometry.setAttribute("color", new THREE.Float32BufferAttribute(colors, 3));
    coarseCount = made.weights.length;
    signature = "";
  }

  // The blocks the main view shows (the array itself is the dirty flag): their footprint is outlined.
  function setView(blocks) {
    if (blocks === shownBlocks) return;
    shownBlocks = blocks;
    const segments = blocks ? blockOutlineSegments(blocks) : [];
    viewGeometry.setAttribute("position", new THREE.Float32BufferAttribute(segments, 3));
    shownLines = segments.length / 6;
    signature = "";
  }

  const panel = new THREE.Color(options.panel || 0x000000);
  const saved = new THREE.Color();
  const sizeHolder = new THREE.Vector2();
  let signature = "";
  let drawn = null;
  let drawnStrip = null;

  // Whether the mini map goes to the strip below the map: there is a strip canvas and the main canvas is narrow (`stripRect`).
  function narrow() {
    if (!options.strip) return false;
    renderer.getSize(sizeHolder);
    return stripRect(sizeHolder.x, sizeHolder.y) !== null;
  }

  // Draws the mini map over the canvas the main pass just drew; `orbit` and `target` are the main camera's, `eye` its position.
  // On a narrow canvas the square is drawn into the corner of the canvas BEFORE the main pass (which clears the whole canvas, so nothing of it
  // stays), copied to the strip canvas below the map, and `render` is asked for that phase first ("before") and does nothing after the main
  // pass; on a wide one it draws over the corner after the main pass ("after", the default).
  function render(orbit, target, eye, phase) {
    renderer.getSize(sizeHolder);
    lastCanvasHeight = sizeHolder.y;
    const stripped = !!options.strip && stripRect(sizeHolder.x, sizeHolder.y) !== null;
    if (stripped !== (phase === "before")) return;
    if (!stripped && options.strip) options.strip.hidden = true;
    const rect = stripped ? stripRect(sizeHolder.x, sizeHolder.y) : miniRect(sizeHolder.x, sizeHolder.y);
    drawn = stripped ? null : rect;
    drawnStrip = stripped ? rect : null;
    if (!rect) return;
    // Dirty flag (section 5.5): the marker's geometry and the camera only change when the main view does.
    const next = [orbit.theta, orbit.phi, target.x, target.y, target.z, eye.x, eye.y, eye.z].join(",");
    if (next !== signature) {
      signature = next;
      const placed = miniEyeAt(orbit, distance);
      camera.position.set(placed[0], placed[1], placed[2]);
      camera.lookAt(0, 0, 0);
      camera.updateMatrixWorld();
      markerPositions.set(markerSegments([target.x, target.y, target.z], [eye.x, eye.y, eye.z], radius * 0.04));
      markerGeometry.attributes.position.needsUpdate = true;
    }
    const wasAutoClear = renderer.autoClear;
    const wasAlpha = renderer.getClearAlpha();
    renderer.getClearColor(saved);
    renderer.autoClear = false;
    renderer.setScissorTest(true);
    renderer.setViewport(rect.x, rect.y, rect.side, rect.side);
    renderer.setScissor(rect.x, rect.y, rect.side, rect.side);
    renderer.setClearColor(panel, 0.72);
    renderer.clear(true, true, false);
    renderer.render(scene, camera);
    renderer.setScissorTest(false);
    renderer.setViewport(0, 0, sizeHolder.x, sizeHolder.y);
    renderer.setClearColor(saved, wasAlpha);
    renderer.autoClear = wasAutoClear;
    if (stripped) copyToStrip(rect);
  }

  // The square just drawn in the canvas's corner, copied (in the same task, before the browser composes the canvas) to the strip canvas.
  function copyToStrip(rect) {
    const strip = options.strip;
    const ratio = renderer.getPixelRatio();
    const pixels = Math.round(rect.side * ratio);
    if (strip.width !== pixels) { strip.width = pixels; strip.height = pixels; }
    strip.style.width = rect.side + "px";
    strip.style.height = rect.side + "px";
    strip.hidden = false;
    const context = strip.getContext("2d");
    context.drawImage(renderer.domElement, Math.round(rect.x * ratio), Math.round((sizeHolder.y - rect.y - rect.side) * ratio), pixels, pixels, 0, 0, pixels, pixels);
  }

  // The point of the galaxy plane under `sx`, `sy`, CSS pixels from the strip canvas's top left (its box is the square's size), or null.
  function pointAtStrip(sx, sy, planeZ) {
    if (!drawnStrip) return null;
    return planePointAt(camera.position.toArray(), fovDeg, drawnStrip, lastCanvasHeight, drawnStrip.x + sx, lastCanvasHeight - drawnStrip.y - drawnStrip.side + sy, planeZ, radius);
  }

  // The point of the galaxy plane (at `planeZ`) under the pointer at `px`, `py` (CSS pixels from the canvas's top left), or null when it is
  // not over the mini map.
  function pointAt(px, py, planeZ) {
    if (!drawn) return null;
    return planePointAt(camera.position.toArray(), fovDeg, drawn, lastCanvasHeight, px, py, planeZ, radius);
  }

  return {
    setCoarse: setCoarse,
    setView: setView,
    pointAt: pointAt,
    pointAtStrip: pointAtStrip,
    narrow: narrow,
    render: render,
    camera: camera,
    distance: distance,
    // For the browser tests: the square last drawn (null when the canvas had no room) and where the mini camera stands.
    state: function () { return { rect: drawn, strip: drawnStrip, eye: camera.position.toArray(), distance: distance, coarse: coarseCount, outlined: shownLines }; },
    dispose: function () { outlineGeometry.dispose(); markerGeometry.dispose(); coarseGeometry.dispose(); viewGeometry.dispose(); },
  };
}
