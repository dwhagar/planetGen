// html/static/mapcontrol.js
//
// The camera and input controller the Galaxy Map's drill-down
// (galaxystageview.js), the Sector Map's scene (sectorscene.js) and the 3D system
// view (systemview3d.js) share (MAP.64):
// turning an orbit camera, moving its target in the screen's plane,
// zooming within the view's zoom policy, a two-finger pinch, the arrow
// keys, and telling a drag from a click. Each map keeps its own numbers
// (how far a press may wander and still be a click, how fast a drag
// turns) and its own reaction to a click; this module owns the
// mechanics, so both maps behave alike where they meant to and the rules
// live in one place. No visible change from the code it replaces.
//
// A zoom policy is what a view lets the wheel, a pinch and the zoom
// buttons do (MAP.58's rule is the locked one):
//   "free"   -- any distance;
//   "range"  -- a camera distance from `nearest` to `farthest` times the
//               view's own fit (a short range around it);
//   "locked" -- no zoom at all: the view stays at its fit and the wheel
//               is left to scroll the page.

// The three kinds of zoom policy.
export const ZOOM_FREE = "free";
export const ZOOM_RANGE = "range";
export const ZOOM_LOCKED = "locked";

// A zoom policy of `kind`; `nearest` and `farthest` are only read for a
// range.
export function zoomPolicy(kind, nearest, farthest) {
  return { kind: kind, nearest: nearest, farthest: farthest };
}

// Whether the policy lets the view zoom at all.
export function canZoom(policy) {
  return !!policy && policy.kind !== ZOOM_LOCKED;
}

// A camera distance held to the policy, given the view's fit distance
// (a locked view stays at its fit).
export function clampDistance(policy, distance, fitDistance) {
  if (!policy || policy.kind === ZOOM_FREE) return distance;
  if (policy.kind === ZOOM_LOCKED) return fitDistance;
  return Math.max(fitDistance * policy.nearest, Math.min(fitDistance * policy.farthest, distance));
}

// --- Orbit camera ------------------------------------------------------------------

// Turns an orbit view ({theta, phi}, radians, phi measured from the
// pole) by a drag of dx, dy pixels at `perPx` radians a pixel, the tilt
// held by `clampPhi`. Changes and returns `view`.
export function orbitByDrag(view, dx, dy, perPx, clampPhi) {
  view.theta -= dx * perPx;
  view.phi = clampPhi(view.phi - dy * perPx);
  return view;
}

// The arrow keys' turn of an orbit view: Left and Right swing it around
// by `step`, Up and Down tilt it (held by `clampPhi`). True when the key
// was one of them and the view changed.
export function orbitByKey(view, key, step, clampPhi) {
  if (key === "ArrowLeft") view.theta += step;
  else if (key === "ArrowRight") view.theta -= step;
  else if (key === "ArrowUp") view.phi = clampPhi(view.phi - step);
  else if (key === "ArrowDown") view.phi = clampPhi(view.phi + step);
  else return false;
  return true;
}

// Moves `target` ([x, y, z]) against a drag of dx, dy pixels in the
// screen's plane of `camera` (its matrixWorld up to date), `perPx` world
// units a pixel, so what is under the pointer follows it. Changes and
// returns `target`.
export function panInScreenPlane(THREE, camera, target, dx, dy, perPx) {
  const right = new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld, 0);
  const upward = new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld, 1);
  target[0] -= (right.x * dx - upward.x * dy) * perPx;
  target[1] -= (right.y * dx - upward.y * dy) * perPx;
  target[2] -= (right.z * dx - upward.z * dy) * perPx;
  return target;
}

// --- Pointer, wheel and pinch ------------------------------------------------------

// A wheel event's travel in pixels, lines and pages turned into pixels
// and the whole held to +-`limitPx`.
export function wheelPixels(event, pageHeightPx, limitPx) {
  let deltaPx = event.deltaY;
  if (event.deltaMode === 1) deltaPx *= 33;
  else if (event.deltaMode === 2) deltaPx *= pageHeightPx || 400;
  return Math.max(-limitPx, Math.min(limitPx, deltaPx));
}

// The point where the ray (`origin`, unit `direction`) crosses the plane
// through `target` at right angles to the unit `forward` axis (the way the
// camera looks), or null when the ray runs along the plane or away from it.
export function pointOnFocusPlane(origin, direction, target, forward) {
  const along = direction[0] * forward[0] + direction[1] * forward[1] + direction[2] * forward[2];
  if (!(along > 1e-6)) return null;
  const ahead = (target[0] - origin[0]) * forward[0] + (target[1] - origin[1]) * forward[1] + (target[2] - origin[2]) * forward[2];
  const t = ahead / along;
  if (!(t > 0)) return null;
  return [origin[0] + direction[0] * t, origin[1] + direction[1] * t, origin[2] + direction[2] * t];
}

// MAP.247: where a cursor ray first meets enough of the galaxy to count as a thing under the cursor. The ray
// (`origin`, unit `direction`) is sampled `samples` times out to `reach`; `density(x, y, z)` is the stars' density
// there (1 is the local average) and the column is what the samples add up to along the way (density times the
// length of the step). The point is the first place the column passes `threshold`, found within the sample step,
// or null when it never does (nothing dense enough on the ray, or no density to read).
export function columnDensityPoint(origin, direction, density, threshold, reach, samples) {
  if (!(threshold > 0) || !(reach > 0)) return null;
  const count = samples > 0 ? samples : 192;
  const step = reach / count;
  let column = 0;
  for (let i = 0; i < count; i++) {
    const t = (i + 0.5) * step;
    const rho = density(origin[0] + direction[0] * t, origin[1] + direction[1] * t, origin[2] + direction[2] * t);
    if (!(rho > 0)) continue;
    const next = column + rho * step;
    if (next >= threshold) {
      const at = i * step + step * (threshold - column) / (next - column);
      return [origin[0] + direction[0] * at, origin[1] + direction[1] * at, origin[2] + direction[2] * at];
    }
    column = next;
  }
  return null;
}

// MAP.225: the zoom factor a wheel step may take toward a point `distance` away (the eye to the thing under the
// cursor) without landing on it: a step in (under 1) moves the eye by no more than half of what lies between it
// and `clearance` from the thing, so the approach is logarithmic and the camera never arrives by accident; a step
// out (over 1) is not limited.
export function limitApproach(factor, distance, clearance) {
  if (!(factor < 1) || !(distance > 0)) return factor;
  const room = Math.max(0, distance - Math.max(0, clearance || 0));
  const requested = (1 - factor) * distance;
  const step = Math.min(requested, 0.5 * room);
  return 1 - step / distance;
}

// MAP.245: how much of the straight move from `from` to `to` ([x, y, z]) may be made before the eye comes within
// `clearance` of any of `points` (the pickable things): 1 for the whole move, less when one lies close to the way,
// so the eye never passes through a star on its way to the point under the cursor. A point the eye is already
// within `clearance` of does not limit the move (the eye can still come on in).
export function limitPathClearance(from, to, points, clearance) {
  const move = [to[0] - from[0], to[1] - from[1], to[2] - from[2]];
  const length2 = move[0] * move[0] + move[1] * move[1] + move[2] * move[2];
  if (!(length2 > 0) || !(clearance > 0)) return 1;
  let allowed = 1;
  points.forEach(function (point) {
    const rel = [point[0] - from[0], point[1] - from[1], point[2] - from[2]];
    const away2 = rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2];
    if (away2 <= clearance * clearance) return;
    const along = (rel[0] * move[0] + rel[1] * move[1] + rel[2] * move[2]) / length2;
    if (!(along > 0)) return;
    const room2 = clearance * clearance - (away2 - along * along * length2);
    if (!(room2 > 0)) return;
    const entry = along - Math.sqrt(room2 / length2);
    if (entry < allowed) allowed = Math.max(0, entry);
  });
  return allowed;
}

// MAP.301: the densest layer of `points` ({x, y, z} or [x, y, z]) in front of the eye along a ray, or null. A point is on the ray when it
// lies within `cone` (the tangent of the angle, so `cone * depth` is the width at that depth) of it, in front of the eye by more than
// `nearest` and by no more than `farthest`. The depths are cut into slices each `ratio` times deeper than the one before, so a slice is the
// same share of the way whatever the depth; a slice's density is its count over the volume of the cone it fills, which grows as the cube
// of the depth. The slice with the highest density that holds at least `minPoints` wins, and the answer is `{point, count, depth}`: the
// point on the ray at the mean depth of its points. The wheel heads for it, so it slows and stops in a crowd where it would fly through.
export function densestLayerAlong(origin, direction, points, options) {
  const settings = Object.assign({ cone: 0.02, nearest: 0, farthest: Infinity, ratio: 1.3, minPoints: 12 }, options);
  const near = Math.max(settings.nearest, 1e-12);
  const step = Math.log(settings.ratio);
  const slices = new Map();
  points.forEach(function (point) {
    if (!point) return;
    const x = point.x !== undefined ? point.x : point[0];
    const y = point.y !== undefined ? point.y : point[1];
    const z = point.z !== undefined ? point.z : point[2];
    const rx = x - origin[0], ry = y - origin[1], rz = z - origin[2];
    const depth = rx * direction[0] + ry * direction[1] + rz * direction[2];
    if (!(depth > near) || depth > settings.farthest) return;
    const across2 = rx * rx + ry * ry + rz * rz - depth * depth;
    if (across2 > settings.cone * settings.cone * depth * depth) return;
    const slice = Math.floor(Math.log(depth / near) / step);
    const held = slices.get(slice) || { count: 0, depth: 0 };
    held.count += 1;
    held.depth += depth;
    slices.set(slice, held);
  });
  let best = null;
  slices.forEach(function (held, slice) {
    if (held.count < settings.minPoints) return;
    const density = held.count / Math.pow(near * Math.exp(step * slice), 3);
    if (!best || density > best.density) best = { density: density, count: held.count, depth: held.depth / held.count };
  });
  if (!best) return null;
  return { point: [origin[0] + direction[0] * best.depth, origin[1] + direction[1] * best.depth, origin[2] + direction[2] * best.depth],
    count: best.count, depth: best.depth };
}

// MAP.225: the new center of a view that zooms by `factor` (the distance becomes `factor` times what it was) with
// `anchor` staying where it is on the screen: the center scales about the anchor, `anchor + factor * (center -
// anchor)`, because the eye moves along the line to the anchor by the same factor and the view direction is kept.
export function targetAboutAnchor(target, anchor, factor) {
  return [anchor[0] + factor * (target[0] - anchor[0]), anchor[1] + factor * (target[1] - anchor[1]),
    anchor[2] + factor * (target[2] - anchor[2])];
}

// The pointer half of the controller, as handlers for the canvas's
// pointerdown, pointermove, pointerup (and pointercancel), pointerleave
// and click events; with `options.attach` it adds them to `canvasEl`
// itself. `options`:
//   dragClickPx     how far a press may travel and still be a click;
//   measure         "offset" (straight from where it went down, the
//                   default) or "path" (every move added up);
//   buttons         the mouse buttons that count (default any);
//   isPan(event)    whether a press moves the view rather than turning it
//                   (a pan press never clicks);
//   turnAtOnce      the view follows the pointer from its first move,
//                   before it has traveled dragClickPx;
//   canDrag()       whether a press past dragClickPx may start a drag
//                   (default yes);
//   onDragStart()   a drag has begun;
//   onDrag(dx, dy, pan)   the pointer moved while dragging;
//   pinch           {canStart(), start(), move(ratio)} for two fingers on
//                   a touch screen: ratio is the fingers' first spread
//                   over their spread now (more than 1 when they close);
//   clickOn         "pointerup" (the default: a press released close to
//                   where it went down, not with the right button) or
//                   "click" (the browser's click, skipped after a drag);
//   onClick(event, pointerType)   a click;
//   onDoubleClick(event, pointerType)   a second click within `doubleClickMs` (default 350)
//                   and `doubleClickPx` (default 8) of the first: it is called INSTEAD of
//                   onClick, the first click having been delivered already;
//   now()           the clock for that window (default Date.now; tests pass their own);
//   onPanClick(event)   a pan press (right button or Shift) released where it
//                   went down, a click that moves nothing;
//   onHover(event)  the pointer moved with no press down;
//   onLeave(event)  it left the canvas.
export function createPointerControl(canvasEl, options) {
  const o = options || {};
  const clickPx = o.dragClickPx || 0;
  const byPath = o.measure === "path";
  let pointer = null;
  // Touch points down on the canvas, for a pinch: id -> {x, y}.
  const touches = new Map();
  let pinch = null;
  // After a drag, the browser's click that follows is not a click.
  let suppressNextClick = false;
  // The last click delivered, for telling a second one: {t, x, y}.
  let lastClick = null;
  const doubleMs = o.doubleClickMs || 350;
  const doublePx = o.doubleClickPx || 8;

  // Hands a click to onClick, or, when it is the second of a pair, to onDoubleClick.
  function deliver(event, type) {
    if (o.onDoubleClick) {
      const t = o.now ? o.now() : (Number.isFinite(event.timeStamp) ? event.timeStamp : Date.now());
      if (lastClick && t - lastClick.t <= doubleMs
          && Math.abs(event.clientX - lastClick.x) + Math.abs(event.clientY - lastClick.y) <= doublePx) {
        lastClick = null;
        o.onDoubleClick(event, type);
        return;
      }
      lastClick = { t: t, x: event.clientX, y: event.clientY };
    }
    if (o.onClick) o.onClick(event, type);
  }

  // How far apart the two fingers are, pixels (1 when they are on one point, so that a ratio never divides by zero).
  function spread() {
    const p = Array.from(touches.values());
    return Math.hypot(p[0].x - p[1].x, p[0].y - p[1].y) || 1;
  }

  // How far the press has gone: every move added up (`measure: "path"`), or the city-block distance from where it went down.
  function travelled(event) {
    return byPath ? pointer.path : Math.abs(event.clientX - pointer.x0) + Math.abs(event.clientY - pointer.y0);
  }

  // A press. A second finger on a touch screen starts a pinch, when the view allows one, and ends any press. Otherwise the press is
  // remembered, with whether it is a pan, and the canvas captures the pointer. A mouse button the options leave out is ignored.
  function down(event) {
    if (o.buttons && o.buttons.indexOf(event.button) < 0) return;
    if (event.pointerType === "touch" && o.pinch) {
      touches.set(event.pointerId, { x: event.clientX, y: event.clientY });
      if (touches.size === 2 && o.pinch.canStart()) {
        pinch = { d: spread() };
        o.pinch.start();
        pointer = null;
        return;
      }
    }
    pointer = {
      x0: event.clientX, y0: event.clientY, x: event.clientX, y: event.clientY, path: 0,
      id: event.pointerId, type: event.pointerType,
      pan: !!(o.isPan && o.isPan(event)), dragging: false,
    };
    try {
      canvasEl.setPointerCapture(event.pointerId);
    } catch (err) {
      // Pointer capture isn't essential: dragging still works through
      // ordinary pointermove bubbling if the browser refuses it.
    }
  }

  // A move. During a pinch it reports the fingers' ratio. With a press down it adds up the travel, starts the drag once the press has
  // gone farther than a click may (at once with `turnAtOnce`; `canDrag` can refuse), and reports each step of a drag, as a pan when the
  // press began as one or Shift is held in a view that has pans. With no press down it is a hover.
  function move(event) {
    if (event.pointerType === "touch" && touches.has(event.pointerId)) {
      touches.set(event.pointerId, { x: event.clientX, y: event.clientY });
      if (pinch && touches.size === 2) {
        o.pinch.move(pinch.d / spread());
        return;
      }
    }
    if (pointer && event.pointerId === pointer.id) {
      const dx = event.clientX - pointer.x;
      const dy = event.clientY - pointer.y;
      pointer.x = event.clientX;
      pointer.y = event.clientY;
      pointer.path += Math.abs(dx) + Math.abs(dy);
      if (!pointer.dragging && (o.turnAtOnce || (travelled(event) > clickPx && (!o.canDrag || o.canDrag())))) {
        pointer.dragging = true;
        if (o.onDragStart) o.onDragStart();
      }
      if (pointer.dragging && o.onDrag) {
        o.onDrag(dx, dy, pointer.pan || !!(o.isPan && event.shiftKey));
      }
      return;
    }
    if (o.onHover) o.onHover(event);
  }

  // A release, or a cancel. A finger lifted during a pinch ends the pinch only when it was the last one down. Otherwise the press ends: a
  // pan press that never moved is a pan click; with `clickOn: "click"` a drag makes the browser's click that follows be skipped; else a
  // press that was no drag, and was not the right button, is delivered as a click.
  function up(event) {
    if (event.pointerType === "touch" && o.pinch) {
      touches.delete(event.pointerId);
      if (pinch) {
        if (touches.size === 0) pinch = null;
        pointer = null;
        return;
      }
    }
    if (!pointer || event.pointerId !== pointer.id) return;
    const moved = travelled(event);
    const type = pointer.type;
    // A turn-at-once press is "dragging" from its first move: whether it
    // was a drag is the distance it traveled.
    const wasDrag = (pointer.dragging && !o.turnAtOnce) || pointer.pan || moved > clickPx;
    const panClick = pointer.pan && !pointer.dragging && moved <= clickPx;
    pointer = null;
    try {
      canvasEl.releasePointerCapture(event.pointerId);
    } catch (err) {
      // Already released: nothing to clean up.
    }
    if (panClick && o.onPanClick) o.onPanClick(event);
    if (o.clickOn === "click") {
      if (wasDrag) {
        suppressNextClick = true;
        // A pointerup isn't always followed by a click (a pointercancel):
        // don't leave this eating some later, unrelated click.
        setTimeout(function () {
          suppressNextClick = false;
        }, 0);
      }
      return;
    }
    if (wasDrag || event.button === 2) return;
    deliver(event, type);
  }

  // The browser's click, used only with `clickOn: "click"`: skipped once after a drag, else delivered as a mouse click.
  function click(event) {
    if (o.clickOn !== "click") return;
    if (suppressNextClick) {
      suppressNextClick = false;
      return;
    }
    deliver(event, "mouse");
  }

  // The pointer left the canvas.
  function leave(event) {
    if (o.onLeave) o.onLeave(event);
  }

  const handlers = { down: down, move: move, up: up, leave: leave, click: click };
  if (o.attach) {
    canvasEl.addEventListener("pointerdown", down);
    canvasEl.addEventListener("pointermove", move);
    canvasEl.addEventListener("pointerup", up);
    canvasEl.addEventListener("pointercancel", up);
    canvasEl.addEventListener("pointerleave", leave);
    canvasEl.addEventListener("click", click);
  }
  return handlers;
}
