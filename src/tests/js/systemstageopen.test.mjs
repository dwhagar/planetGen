// tests/js/systemstageopen.test.mjs -- static/galaxysystem.js `open` (UX.335): what the stage answers an open that another open overtook.

import { test } from "node:test";
import assert from "node:assert/strict";

import { h, installDom, STATIC_URL } from "./fakedom.mjs";

installDom("http://localhost/galaxy");
const THREE = await import(new URL("vendor/three.module.min.js", STATIC_URL).href);
const G = await import(new URL("galaxysystem.js", STATIC_URL).href);

function stage(fetches) {
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(50, 800 / 600, 0.01, 1e7);
  return G.createSystemStage({ THREE, scene, camera, canvasEl: h("canvas"), accentColor: 0xffffff, fetchScene: (href) => fetches[href]() });
}

test("an open that another open overtook answers undefined, a scene that is not usable answers null", async () => {
  let release;
  const first = new Promise((resolve) => { release = resolve; });
  const s = stage({ "/a": () => first, "/b": () => Promise.resolve(null) });
  const overtaken = s.open("/a", "A", [0, 0, 0], undefined, true);     // an ambient load that is still fetching
  const second = s.open("/b", "B", [0, 0, 0]);                        // enterSystem took the stage's place
  release({ system: { id: 1, name: "A" } });
  assert.equal(await overtaken, undefined, "overtaken: not a failure of the system");
  assert.equal(await second, null, "no data: a scene that is not usable");
});
