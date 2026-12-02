// tests/js/galaxyminimap.test.mjs -- static/galaxyminimap.js (MAP.75): the mini map's square, its locked camera and its drawing.

import { test } from "node:test";
import assert from "node:assert/strict";

import { importPage } from "./fakedom.mjs";

const M = await importPage("galaxyminimap.js");

test("the square sits in the bottom right corner, a share of the short side held to its bounds", () => {
  const rect = M.miniRect(1200, 800);
  assert.equal(rect.side, Math.round(800 * M.MINI_SHARE));
  assert.equal(rect.x, 1200 - rect.side - M.MINI_MARGIN);
  assert.equal(rect.y, M.MINI_MARGIN);
  assert.equal(M.miniRect(4000, 3000).side, M.MINI_MAX_SIDE);
  assert.equal(M.miniRect(M.MINI_MIN_CANVAS, 2000).side, M.MINI_MIN_SIDE);
});

test("a canvas too small for it has no mini map", () => {
  assert.equal(M.miniRect(M.MINI_MIN_CANVAS - 1, 900), null);
  assert.equal(M.miniRect(900, 200), null);
});

test("the camera stands where a sphere of the galaxy's radius fills its share of the square, and the locked policy keeps it there", () => {
  const radius = 15000;
  const distance = M.miniFitDistance(radius, 50);
  // The sphere's silhouette angle at that distance: asin(R / d) must be the fitted share of half the field of view.
  const half = (50 * Math.PI) / 360;
  assert.ok(Math.abs(Math.asin(radius / distance) - Math.asin(0.86 * Math.sin(half))) < 1e-9);
  assert.equal(M.MINI_POLICY.kind, "locked");
});

test("the eye looks along the main camera's own direction at the fitted distance", () => {
  const eye = M.miniEyeAt({ theta: 0.7, phi: 1.1 }, 1000);
  assert.ok(Math.abs(Math.hypot(...eye) - 1000) < 1e-9);
  assert.ok(Math.abs(eye[2] - 1000 * Math.cos(1.1)) < 1e-9);
  assert.ok(Math.abs(Math.atan2(eye[1], eye[0]) - 0.7) < 1e-9);
});

test("the outline holds three rings, the disk's two edge rings and two axes; the marker a cross and a line to the eye", () => {
  const outline = M.outlineSegments(100, 16);
  assert.equal(outline.length / 6, 5 * 16 + 2);
  const radii = [];
  for (let i = 0; i < 16; i++) radii.push(Math.hypot(outline[i * 6], outline[i * 6 + 1]));
  assert.ok(radii.every((r) => Math.abs(r - 100 / 3) < 1e-9));
  const marker = M.markerSegments([10, 20, 30], [1, 2, 3], 4);
  assert.equal(marker.length / 6, 4);
  assert.deepEqual(marker.slice(18), [10, 20, 30, 1, 2, 3]);
});

test("the view's blocks are outlined as ring sectors in the galaxy plane: two arcs and two radial edges, no inner arc from the center", () => {
  const block = { bounds: { r0: 1000, r1: 2000, t0: 0, t1: Math.PI / 2, c0: 1, c1: 2 } };
  const lines = M.blockOutlineSegments([block]);
  assert.equal(lines.length % 6, 0);
  for (let i = 0; i < lines.length; i += 3) assert.equal(lines[i + 2], 0, "in the plane");
  // Every vertex is on one of the two radii or on a radial edge (t = 0 or pi/2).
  for (let i = 0; i < lines.length; i += 3) {
    const r = Math.hypot(lines[i], lines[i + 1]);
    const t = Math.atan2(lines[i + 1], lines[i]);
    assert.ok(Math.abs(r - 1000) < 1e-6 || Math.abs(r - 2000) < 1e-6 || Math.abs(t) < 1e-9 || Math.abs(t - Math.PI / 2) < 1e-9);
  }
  const fromCenter = M.blockOutlineSegments([{ bounds: { r0: 0, r1: 2000, t0: 0, t1: 1, c0: 1, c1: 2 } }]);
  const radii = new Set();
  for (let i = 0; i < fromCenter.length; i += 3) radii.add(Math.round(Math.hypot(fromCenter[i], fromCenter[i + 1])));
  assert.ok(radii.has(0) && radii.has(2000) && radii.size === 2, "no inner arc: only the center and the outer radius");
  assert.equal(M.blockOutlineSegments([{}]).length, 0, "a block without bounds has no outline");
});

test("the coarse layer has a point at the middle of each block, brightest where the block holds most", () => {
  const blocks = [
    { bounds: { r0: 0, r1: 2000, t0: 0, t1: Math.PI / 2, c0: Math.PI / 2, c1: Math.PI / 2 } },
    { bounds: { r0: 2000, r1: 4000, t0: Math.PI, t1: 1.5 * Math.PI, c0: 0.5, c1: 1.5 } },
  ];
  const made = M.coarsePoints(blocks, [10, 40]);
  assert.equal(made.positions.length, 6);
  assert.deepEqual(made.weights, [0.25, 1]);
  assert.ok(Math.abs(made.positions[0] - 1000 * Math.cos(Math.PI / 4)) < 1e-6 && made.positions[2] === 1000 * Math.cos(Math.PI / 2));
  assert.deepEqual(M.coarsePoints(blocks, null).weights, [0.5, 0.5], "an even weight without totals");
});

test("a click on the square lands on the galaxy plane under the pointer, and nowhere outside the square or past the galaxy", () => {
  const rect = M.miniRect(1200, 800);
  const eye = M.miniEyeAt({ theta: 0, phi: 0.0001 }, M.miniFitDistance(15000, 50));    // looking straight down at the plane
  const mid = [rect.x + rect.side / 2, 800 - rect.y - rect.side / 2];
  const center = M.planePointAt(eye, 50, rect, 800, mid[0], mid[1], 0, 15000);
  assert.ok(Math.abs(center[0]) < 5 && Math.abs(center[1]) < 5, "the square's middle is the galaxy's center");
  // Right of the middle by a quarter of the square is a point at a quarter of the visible half-width, on one axis.
  const right = M.planePointAt(eye, 50, rect, 800, mid[0] + rect.side / 4, mid[1], 0, 15000);
  const above = M.planePointAt(eye, 50, rect, 800, mid[0], mid[1] - rect.side / 4, 0, 15000);
  assert.ok(Math.hypot(right[0], right[1]) > 1000 && Math.abs(Math.hypot(right[0], right[1]) - Math.hypot(above[0], above[1])) < 5);
  assert.equal(M.planePointAt(eye, 50, rect, 800, rect.x - 1, mid[1], 0, 15000), null, "left of the square");
  assert.equal(M.planePointAt(eye, 50, rect, 800, mid[0], 800 - rect.y + 1, 0, 15000), null, "below the square");
  assert.equal(M.planePointAt(eye, 50, rect, 800, mid[0] + rect.side / 2 - 1, mid[1], 0, 1000), null, "past the galaxy's radius");
});

test("stripRect: a narrow canvas gets the strip below the map, a wide one the corner, a tiny one nothing (MAP.75)", () => {
  const narrow = M.stripRect(390, 700);
  assert.deepEqual({ x: narrow.x, y: narrow.y }, { x: 0, y: 0 });
  assert.ok(narrow.side >= M.MINI_MIN_SIDE && narrow.side <= M.STRIP_MAX_SIDE && narrow.side <= 390 * 0.6 + 1, narrow.side);
  assert.equal(M.stripRect(M.STRIP_BELOW, 700), null, "a canvas as wide as the limit keeps the corner square");
  assert.equal(M.stripRect(1200, 800), null);
  assert.equal(M.stripRect(390, 90), null, "no room for a square");
});
