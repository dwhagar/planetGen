// tests/js/sectorscene.test.mjs -- static/sectorscene.js, the Sector Map's
// scene (TEST.58, moved from the old sectormap.js tests with MAP.68): the
// entries it draws, the "Show on map" keys, the screen-reader labels and
// the rogue-planet markers (rings, a bigger point, an easier pick). The
// scene is lib/starmap.py's real JSON (test_js_unit.py's fixtures); the
// picking and the page around it are the browser tests' job
// (test_web_browser_fixture_maps.py).

import { test } from "node:test";
import assert from "node:assert/strict";

import { installDom, STATIC_URL } from "./fakedom.mjs";

const F = JSON.parse(process.env.PLANETGEN_JS_FIXTURES || "null");
if (!F) throw new Error("run through test_js_unit.py (PLANETGEN_JS_FIXTURES is not set)");

installDom("http://localhost/sector/1");
const SS = await import(new URL("sectorscene.js", STATIC_URL).href);

function build() {
  const data = structuredClone(F.sectorMap.data);
  const sector = SS.buildSectorScene(data, { origin: [0, 0, 0], unit: 1, flipY: false, pixelRatio: 1 });
  return { data, sector };
}

test("every star, cloud and neighbor is an entry, in list order", () => {
  const { data, sector } = build();
  assert.equal(sector.entries.length, data.stars.length + data.clouds.length + data.neighbors.length);
  assert.deepEqual(sector.entries.slice(0, data.stars.length).map((e) => e.name), data.stars.map((s) => s.name));
});

test("an entry is found by its key, only if it is on the map", () => {
  const { data, sector } = build();
  const nebula = data.clouds.find((c) => c.key === "nebula:1");
  assert.equal(sector.entryByKey.get("nebula:1").name, nebula.name);
  assert.equal(sector.entryByKey.get("nebula:999"), undefined);
});

test("every entry has a screen-reader label", () => {
  const { sector } = build();
  for (const entry of sector.entries) assert.ok(SS.entryLabel(entry), "a label");
  const neighbor = sector.entries.find((e) => e.isNeighbor);
  assert.equal(SS.entryLabel(neighbor), neighbor.exists ? neighbor.name || "Unnamed sector" : "Not yet generated (" + neighbor.designation + ")");
});

test("a rogue planet is one dim point with no ring or rogue-only mark; the kind's Mark grows it (MAP.184)", () => {
  const { data, sector } = build();
  const all = [];
  sector.group.traverse((o) => all.push(o));
  assert.equal(all.filter((o) => o.isSprite && o.material.sizeAttenuation === false).length, 0, "no ring");
  assert.equal(sector.setRoguesMarked, undefined);
  assert.equal(sector.roguesMarked, undefined);
  const points = all.find((o) => o.isPoints);
  const rogue = data.clouds.find((c) => c.kind === "roguePlanet");
  assert.equal(rogue.markedLight, undefined);
  const index = data.stars.length + data.clouds.filter((c) => c.light).indexOf(rogue);
  const size = () => points.geometry.getAttribute("pointSize").array[index];
  assert.equal(size(), rogue.light.sizePx);
  sector.setKindMarked("roguePlanet", true);
  assert.ok(size() > rogue.light.sizePx, "marked as a kind, it grows");
  sector.setKindMarked("roguePlanet", false);
  assert.equal(size(), rogue.light.sizePx);
});

test("the kinds in a sector are listed in order, and a hidden kind goes from the map (MAP.79)", () => {
  const { data, sector } = build();
  const kinds = sector.kinds();
  assert.deepEqual(kinds.map((k) => k.kind), ["star", "nebula", "roguePlanet", "neighbor"].filter((k) => kinds.some((x) => x.kind === k)));
  assert.equal(kinds.find((k) => k.kind === "star").count, data.stars.length);
  assert.equal(SS.kindOf(data.stars[0]), "star");
  assert.equal(SS.kindOf({ kind: "blackHoleQuiescent" }), "blackHole");

  const all = [];
  sector.group.traverse((o) => all.push(o));
  const points = all.find((o) => o.isPoints);
  const sizes = () => Array.from(points.geometry.getAttribute("pointSize").array);
  const before = sizes();
  const pointLayer = sector.layers.find((l) => l.name === "sector-points");
  const bodies = sector.layers.find((l) => l.name === "sector-bodies");
  const volumes = sector.layers.find((l) => l.name === "sector-volumes");
  const pickable = () => pointLayer.points().length + bodies.meshes().length + volumes.meshes().length;
  const total = pickable();

  sector.setKindHidden("star", true);
  assert.equal(sector.kindHidden("star"), true);
  data.stars.forEach((_, i) => assert.equal(sizes()[i], 0, "a hidden star draws nothing"));
  assert.ok(pointLayer.points().every((e) => SS.kindOf(e) !== "star"), "and can't be picked");
  sector.setKindHidden("star", false);
  assert.deepEqual(sizes(), before, "shown again, as it was");

  for (const kind of ["nebula", "neighbor", "roguePlanet"]) {
    if (!kinds.some((k) => k.kind === kind)) continue;
    sector.setKindHidden(kind, true);
    assert.ok(pickable() < total, kind + " is no longer pickable");
    sector.entries.filter((e) => SS.kindOf(e) === kind).forEach((entry) => {
      assert.equal(pointLayer.points().includes(entry), false);
    });
    sector.setKindHidden(kind, false);
    assert.equal(pickable(), total, kind + " is back");
  }
});

test("a hidden rogue planet is gone from the map and comes back as it was (MAP.79)", () => {
  const { data, sector } = build();
  const all = [];
  sector.group.traverse((o) => all.push(o));
  const points = all.find((o) => o.isPoints);
  const rogue = data.clouds.find((c) => c.kind === "roguePlanet");
  const index = data.stars.length + data.clouds.filter((c) => c.light).indexOf(rogue);
  sector.setKindMarked("roguePlanet", true);
  const marked = points.geometry.getAttribute("pointSize").array[index];
  sector.setKindHidden("roguePlanet", true);
  assert.equal(points.geometry.getAttribute("pointSize").array[index], 0);
  sector.setKindHidden("roguePlanet", false);
  assert.equal(points.geometry.getAttribute("pointSize").array[index], marked, "still marked");
});

test("an object left in an uncharted sector says so and has no page, bookmark or course buttons (MAP.162)", () => {
  const star = { name: "B star (uncharted)", starType: "B", temp: "20000 K", uncharted: true };
  const cloud = { name: "Black hole (uncharted)", kind: "blackHoleQuiescent", typeLabel: "Black Hole (Stellar)",
    distanceText: "1 ly from sector center", key: "black_hole:s5", uncharted: true };
  const nav = { active: () => false, actionsFor: () => [{ label: "Start here" }], nearbyLinks: () => [] };
  [star, cloud].forEach((entry) => {
    const spec = SS.infoSpec(entry, {}, nav);
    assert.equal(spec.title, entry.name);
    assert.deepEqual(spec.links, []);
    assert.deepEqual(spec.nav, []);
    assert.ok(!spec.bookmark);
    assert.ok(spec.fields.some((field) => field[0] === "Status" && /Uncharted/.test(field[1])));
  });
});

test("a charted star's info panel lists its metallicity when one is stored (GEN.158)", () => {
  const nav = { active: () => false, actionsFor: () => [], nearbyLinks: () => [] };
  const star = { name: "Sol", starType: "G2V", temp: "5772 K", metallicity: "−0.40 dex", quadrant: "I", nearest: "Alpha (4.2 ly)",
    endpoint: "system:x", href: "/system/x" };
  const fields = (entry) => SS.infoSpec(entry, {}, nav).fields;
  assert.deepEqual(fields(star).find((field) => field[0] === "Metallicity [Fe/H]"), ["Metallicity [Fe/H]", "−0.40 dex"]);
  // An older row has none: the field is there with no value, which the panel leaves out.
  assert.ok(!fields({ ...star, metallicity: null }).find((field) => field[0] === "Metallicity [Fe/H]")[1]);
});

test("setFade scales every material from the value it was built with, and 0 hides the scene (MAP.152)", () => {
  const { sector } = build();
  const materials = [];
  sector.group.traverse((o) => { if (o.material) materials.push(o.material); });
  const strength = (m) => ({
    fade: m.uniforms && m.uniforms.fade ? m.uniforms.fade.value : undefined,
    maxAlpha: m.uniforms && m.uniforms.maxAlpha ? m.uniforms.maxAlpha.value : undefined,
    glowStrength: m.uniforms && m.uniforms.glowStrength ? m.uniforms.glowStrength.value : undefined,
    opacity: m.uniforms ? undefined : m.opacity,
  });
  const before = materials.map(strength);
  assert.ok(materials.some((m) => m.uniforms && m.uniforms.fade), "the points of light have a fade");
  assert.equal(sector.fade(), 1);
  sector.setFade(0.5);
  assert.equal(sector.fade(), 0.5);
  assert.equal(sector.group.visible, true);
  materials.forEach((m, i) => {
    const now = strength(m);
    for (const name of Object.keys(now)) {
      if (now[name] === undefined) continue;
      assert.ok(Math.abs(now[name] - before[i][name] * 0.5) < 1e-9, `${name} halved`);
    }
  });
  sector.setFade(0.5);
  materials.forEach((m, i) => {
    const now = strength(m);
    for (const name of Object.keys(now)) {
      if (now[name] !== undefined) assert.ok(Math.abs(now[name] - before[i][name] * 0.5) < 1e-9, `${name} still half, not a quarter`);
    }
  });
  sector.setFade(0);
  assert.equal(sector.group.visible, false, "not drawn at all");
  sector.setFade(1);
  assert.equal(sector.group.visible, true);
  materials.forEach((m, i) => assert.deepEqual(strength(m), before[i], "back as built"));
  sector.setFade(7);
  assert.equal(sector.fade(), 1, "held to 0..1");
});

test("a charted star, a phenomenon and a charted neighbor offer What's within, an uncharted object none (NAV.45)", () => {
  const nav = { active: () => false, actionsFor: () => [],
    nearbyLinks: (place) => [{ href: "/nearby?place=" + place, label: "What’s within 10 pc" }] };
  const star = { name: "Sol", starType: "G2V", temp: "5772 K", endpoint: "system:12", href: "/system/12" };
  const cloud = { name: "Veil", kind: "nebulaEmission", typeLabel: "Nebula", key: "nebula:3", href: "/phenomenon/nebula/3" };
  const neighbor = { isNeighbor: true, exists: true, sectorId: 9, name: "Next", designation: "1·2·3", href: "/sector/9",
    shellIndex: 1, bandIndex: 2, wedgeIndex: 3 };
  const last = (spec) => spec.links[spec.links.length - 1];
  assert.equal(last(SS.infoSpec(star, {}, nav)).href, "/nearby?place=system:12");
  assert.equal(last(SS.infoSpec(cloud, {}, nav)).href, "/nearby?place=nebula:3");
  assert.equal(last(SS.infoSpec(neighbor, {}, nav)).href, "/nearby?place=sector:9");
  const waiting = { name: "B star (uncharted)", starType: "B", temp: "20000 K", uncharted: true };
  assert.deepEqual(SS.infoSpec(waiting, {}, nav).links, []);
  assert.deepEqual(SS.infoSpec({ ...neighbor, exists: false, sectorId: null }, {}, nav).links || [], []);
});

test("a remnant's shell thins and brightens the younger it is (MAP.286)", () => {
  const young = SS.remnantShell(50);
  const middle = SS.remnantShell(2000);
  const old = SS.remnantShell(100000);
  assert.ok(young.innerRatio > middle.innerRatio && middle.innerRatio > old.innerRatio, "the hollow fills as it ages");
  assert.ok(young.alpha > middle.alpha && middle.alpha > old.alpha, "an old shell is fainter");
  assert.ok(young.density > old.density);
  assert.notEqual(young.color, old.color);
  assert.match(middle.color, /^#[0-9a-f]{6}$/);
});

test("a remnant's age outside the generator's span is held at its ends, and no age keeps the plain shell", () => {
  assert.deepEqual(SS.remnantShell(1), SS.remnantShell(50));
  assert.deepEqual(SS.remnantShell(1e9), SS.remnantShell(100000));
  for (const age of [undefined, null, 0, -5, NaN]) {
    assert.equal(SS.remnantShell(age).innerRatio, 0.82);
  }
});

test("the remnant in the scene is painted from its age, a plain shell when it has none (MAP.286)", () => {
  function shellOf(ageYears) {
    const data = structuredClone(F.sectorMap.data);
    const cloud = structuredClone(data.clouds.find((c) => c.key === "nebula:1"));
    Object.assign(cloud, { kind: "supernovaRemnant", key: "supernova_remnant:7", ageYears });
    delete cloud.nebulaId;
    data.clouds = [cloud];
    const sector = SS.buildSectorScene(data, { origin: [0, 0, 0], unit: 1, flipY: false, pixelRatio: 1 });
    const found = [];
    sector.group.traverse((object) => { if (object.material && object.material.uniforms && object.material.uniforms.innerRatio) found.push(object.material.uniforms); });
    assert.equal(found.length, 1);
    return found[0];
  }
  const young = shellOf(50);
  const old = shellOf(100000);
  assert.equal(young.innerRatio.value, SS.remnantShell(50).innerRatio);
  assert.ok(young.innerRatio.value > old.innerRatio.value);
  assert.ok(young.maxAlpha.value > old.maxAlpha.value);
  assert.equal(shellOf(undefined).innerRatio.value, 0.82);
});

test("with volumeSingles a nebula is drawn by the host from its own points: the sphere is only picked, and the sources follow the fade and the hidden kind (MAP.142)", () => {
  const data = structuredClone(F.sectorMap.data);
  const sector = SS.buildSectorScene(data, { origin: [10, 20, 30], unit: 1, flipY: false, pixelRatio: 1, volumeSingles: true });
  const nebulae = data.clouds.filter((c) => c.kind === "nebula" && c.nebulaId != null);
  assert.ok(nebulae.length, "the fixture sector holds a nebula");
  const sources = sector.nebulaSources();
  assert.equal(sources.length, nebulae.length);
  const first = sources[0];
  assert.equal(first.key, "nebula:" + nebulae[0].nebulaId);
  assert.equal(first.single, true);
  assert.equal(first.weight, 1);
  const cloud = sector.entryByKey.get(nebulae[0].key);
  assert.deepEqual([first.reaches[0].x, first.reaches[0].y, first.reaches[0].z], [cloud.x, cloud.y, cloud.z], "in the scene's own frame (origin + local)");
  assert.equal(first.reaches[0].radiusPc, cloud.r);
  const volumes = sector.layers.find((l) => l.name === "sector-volumes").meshes();
  const sphere = volumes.find((m) => m.material.visible === false);
  assert.ok(sphere, "the sphere stays to be picked, not drawn");
  sector.setFade(0.4);
  assert.ok(Math.abs(sector.nebulaSources()[0].weight - 0.4) < 1e-9, "a sector fading in draws its nebulae at that share");
  sector.setFade(1);
  sector.setKindHidden("nebula", true);
  assert.equal(sector.nebulaSources()[0].weight, 0, "a hidden kind draws nothing");
});

test("without volumeSingles a scene lists no nebula sources", () => {
  const { sector } = build();
  assert.deepEqual(sector.nebulaSources(), []);
});

test("a cluster's ball takes its brightness from the King profile it is given, and keeps the fixed fade without one (MAP.381)", () => {
  const stops = SS.clusterBallStops([1, 0.6, 0.25, 0.05, 0]);
  assert.equal(stops.length, 5);
  assert.deepEqual(stops.map((s) => s[0]), [0, 0.25, 0.5, 0.75, 1], "equal steps from the middle to the tidal radius");
  const alphas = stops.map((s) => Number(s[1].match(/,([\d.]+)\)$/)[1]));
  assert.equal(alphas[0], SS.CLUSTER_BALL_PEAK_ALPHA);
  assert.equal(alphas[4], 0, "no light at the limb");
  assert.ok(alphas.every((a, i) => i === 0 || a <= alphas[i - 1]), "never brighter outward");
  assert.ok(alphas[1] > 0.6 * alphas[0], "the square-root scale lifts the halo");
  for (const bad of [null, undefined, [], [1], [1, NaN], [1, -0.1], "profile"]) assert.equal(SS.clusterBallStops(bad), null);
});
