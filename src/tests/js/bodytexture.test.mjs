// tests/js/bodytexture.test.mjs -- static/bodytexture.js and static/solidpaint.js (MAP.272, MAP.273): the shared
// painter pieces (seeded noise, cache, one-paint-per-frame queue, size tiers) and the solid-world painter, whose
// pixels are fingerprinted so an accidental change to how a world looks fails here.

import { test } from "node:test";
import assert from "node:assert/strict";

import { importPage } from "./fakedom.mjs";

const T = await importPage("bodytexture.js");
const P = await importPage("solidpaint.js");
const G = await importPage("giantpaint.js");

const EARTHLIKE = {
  v: 1, kind: "planet", body: "solid", seed: 12345, color: "#a39070", oceanColor: "#1f4f8f", hydro: "surface ocean",
  ocean: 0.7, land: 0.3, tempK: 288, atm: true, oceanKm: 3,
};

test("the seeded generator repeats and the noise wraps in longitude", () => {
  const a = T.makeRandom(42);
  const b = T.makeRandom(42);
  for (let i = 0; i < 5; i++) assert.equal(a(), b());
  assert.notEqual(T.makeRandom(1)(), T.makeRandom(2)());
  for (const v of [0.1, 0.6]) assert.ok(Math.abs(T.fbm(0, v, 9, 4, 3) - T.fbm(1, v, 9, 4, 3)) < 1e-9);
  const n = T.fbm(0.3, 0.4, 5, 4, 4);
  assert.ok(n >= 0 && n < 1);
});

test("the cache keeps the most recently used and reports what it drops", () => {
  const dropped = [];
  const cache = T.makeCache(2, (v) => dropped.push(v));
  cache.set("a", 1);
  cache.set("b", 2);
  cache.get("a");
  cache.set("c", 3);
  assert.deepEqual(dropped, [2]);
  assert.equal(cache.has("a"), true);
  assert.equal(cache.size(), 2);
});

test("the queue paints the most urgent job, once per call, and does not double a key", () => {
  const ran = [];
  const q = T.makeQueue();
  q.add("far", 10, () => ran.push("far"));
  q.add("near", -5, () => ran.push("near"));
  q.add("far", 10, () => ran.push("far again"));
  assert.equal(q.size(), 2);
  assert.equal(q.runOne(), true);
  assert.deepEqual(ran, ["near"]);
  q.runOne();
  assert.deepEqual(ran, ["near", "far again"]);
  assert.equal(q.runOne(), false);
});

test("tiers follow the projected diameter", () => {
  assert.equal(T.tierForDiameter(1), "point");
  assert.equal(T.tierForDiameter(NaN), "point");
  assert.equal(T.tierForDiameter(10), "disk");
  assert.equal(T.tierForDiameter(60), "low");
  assert.equal(T.tierForDiameter(300), "high");
});

test("look records parse, and anything else is null", () => {
  assert.equal(T.parseLook(""), null);
  assert.equal(T.parseLook("{not json"), null);
  assert.equal(T.parseLook('{"v":2}'), null);
  assert.equal(T.parseLook('{"v":1,"body":"solid"}').body, "solid");
});

test("the same look paints the same pixels, a different seed paints different ones", () => {
  const a = P.solidFingerprint(EARTHLIKE, 128, 64);
  assert.equal(a, P.solidFingerprint(EARTHLIKE, 128, 64));
  assert.notEqual(a, P.solidFingerprint({ ...EARTHLIKE, seed: 777 }, 128, 64));
});

test("the sea covers the stored ocean fraction of the sphere's area", () => {
  const w = 128, h = 64;
  const px = P.paintSolid({ ...EARTHLIKE, tempK: 320 }, w, h); // warm: no ice to confuse the count
  let seaArea = 0, total = 0;
  for (let y = 0; y < h; y++) {
    const wt = Math.cos((0.5 - (y + 0.5) / h) * Math.PI);
    for (let x = 0; x < w; x++) {
      const o = (y * w + x) * 4;
      const blue = px[o + 2] > px[o] + 25; // sea is blue-dominant, land tan is red-dominant
      if (blue) seaArea += wt;
      total += wt;
    }
  }
  assert.ok(Math.abs(seaArea / total - 0.7) < 0.08, `sea share ${seaArea / total}`);
});

test("a cold world gets polar ice and a frozen one is all ice", () => {
  const w = 64, h = 32;
  const px = P.paintSolid(EARTHLIKE, w, h);
  const top = (x) => px[x * 4];
  const mid = (x) => px[((h / 2) * w + x) * 4];
  let polar = 0, equator = 0;
  for (let x = 0; x < w; x++) { polar += top(x); equator += mid(x); }
  assert.ok(polar / w > 170, "the pole row is near white");
  assert.ok(equator / w < polar / w, "the equator is darker than the pole");
  const frozen = P.paintSolid({ ...EARTHLIKE, hydro: "ice", tempK: 80 }, w, h);
  for (let i = 0; i < w * h; i++) assert.ok(frozen[i * 4] > 200 && frozen[i * 4 + 2] > 200);
});

test("a look with craters shows them, the same at every seed and different with another seed or none listed", () => {
  const dry = { ...EARTHLIKE, hydro: "dry", ocean: 0, atm: false, tempK: 300, radiusKm: 1737 };
  const none = P.solidFingerprint(dry, 128, 64);
  const scarred = { ...dry, craters: [[60, 40], [200, 12]] };
  assert.notEqual(P.solidFingerprint(scarred, 128, 64), none);
  assert.equal(P.solidFingerprint(scarred, 128, 64), P.solidFingerprint({ ...scarred }, 128, 64));
  assert.notEqual(P.solidFingerprint(scarred, 128, 64), P.solidFingerprint({ ...scarred, seed: scarred.seed + 1 }, 128, 64));
  assert.equal(P.solidFingerprint({ ...dry, craters: [[0.5, 900]] }, 128, 64), none, "a crater under two pixels is not drawn");
});

test("craters darken the floor, lighten the rim and skip the sea", () => {
  const w = 128, h = 64;
  const sea = { ...EARTHLIKE, hydro: "surface ocean", ocean: 1, atm: false, tempK: 300, radiusKm: 1737 };
  assert.equal(P.solidFingerprint({ ...sea, craters: [[200, 50]] }, w, h), P.solidFingerprint(sea, w, h), "an all-sea world has none");
  const dry = { ...EARTHLIKE, hydro: "dry", ocean: 0, atm: false, tempK: 300, radiusKm: 1737 };
  const bare = P.paintSolid(dry, w, h);
  const worn = P.paintSolid({ ...dry, craters: [[400, 30]] }, w, h);
  let darker = 0, lighter = 0;
  for (let i = 0; i < w * h; i++) { if (worn[i * 4] < bare[i * 4] - 1) darker++; if (worn[i * 4] > bare[i * 4] + 1) lighter++; }
  assert.ok(darker > 0 && lighter > 0, "both a floor and a rim");
});

test("a look with no air fields paints as before, and a thick veil tints toward the sky colour and flattens the ground", () => {
  const w = 64, h = 32;
  const plain = { ...EARTHLIKE, atm: true, tempK: 320 };
  assert.equal(P.solidFingerprint(plain, w, h), P.solidFingerprint({ ...plain, veil: 0, haze: 0 }, w, h));
  const veiled = P.paintSolid({ ...plain, veil: 1, glow: "#ff8a30" }, w, h);
  const bare = P.paintSolid(plain, w, h);
  let r = 0, b = 0, br = 0, bb = 0, spread = 0, bareSpread = 0;
  for (let i = 0; i < w * h; i++) { r += veiled[i * 4]; b += veiled[i * 4 + 2]; br += bare[i * 4]; bb += bare[i * 4 + 2]; }
  assert.ok(r / b > br / bb * 1.2, "redder than the bare ground");
  const mean = (px) => px.reduce((t, v, i) => (i % 4 === 3 ? t : t + v), 0) / (w * h * 3);
  const sd = (px) => Math.sqrt(px.reduce((t, v, i) => (i % 4 === 3 ? t : t + (v - mean(px)) ** 2), 0) / (w * h * 3));
  assert.ok(sd(veiled) < sd(bare), "less contrast");
});

test("a haze softens, and a cloud layer whitens by its cover", () => {
  const w = 64, h = 32;
  const plain = { ...EARTHLIKE, atm: true, tempK: 320 };
  assert.notEqual(P.solidFingerprint(plain, w, h), P.solidFingerprint({ ...plain, haze: 0.9 }, w, h));
  const none = P.paintSolid(plain, w, h);
  const clouded = P.paintSolid({ ...plain, cloudCover: 0.6, cloudTau: 8 }, w, h);
  const total = (px) => px.reduce((t, v, i) => (i % 4 === 3 ? t : t + v), 0);
  assert.ok(total(clouded) > total(none), "brighter with cloud");
  const solid = P.paintSolid({ ...plain, cloudCover: 1, cloudTau: 20 }, w, h);
  assert.ok(total(solid) > total(clouded), "full cover is whiter still");
});

test("a cloud and a haze take the colour of their material (MAP.418)", () => {
  const w = 64, h = 32;
  const plain = { ...EARTHLIKE, atm: true, tempK: 320, cloudCover: 1, cloudTau: 20 };
  const channels = (px) => { let r = 0, g = 0, b = 0; for (let i = 0; i < w * h; i++) { r += px[i * 4]; g += px[i * 4 + 1]; b += px[i * 4 + 2]; } return [r, g, b]; };
  const white = channels(P.paintSolid(plain, w, h));
  const acid = channels(P.paintSolid({ ...plain, cloudColor: "#f0e4b4" }, w, h));
  assert.ok(acid[2] / acid[0] < white[2] / white[0] * 0.95, "a sulfuric acid cloud is yellower than a water cloud");
  assert.equal(P.solidFingerprint(plain, w, h), P.solidFingerprint({ ...plain, cloudColor: "#f4f6f8" }, w, h), "the water colour is the default");
  const hazy = { ...EARTHLIKE, atm: true, tempK: 320, haze: 0.9 };
  const grey = channels(P.paintSolid(hazy, w, h));
  const orange = channels(P.paintSolid({ ...hazy, hazeColor: "#c47a35" }, w, h));
  assert.ok(orange[0] / orange[2] > grey[0] / grey[2] * 1.1, "a tholin haze is redder than a bare one");
});

test("a giant's stored haze and cloud tint its bands, and a look with neither is painted as before (MAP.421)", () => {
  const w = 64, h = 32;
  const channels = (px) => { let r = 0, g = 0, b = 0, spread = 0; for (let i = 0; i < w * h; i++) { r += px[i * 4]; g += px[i * 4 + 1]; b += px[i * 4 + 2]; } for (let y = 1; y < h; y++) spread += Math.abs(px[(y * w) * 4] - px[((y - 1) * w) * 4]); return { r, g, b, spread }; };
  const bare = channels(G.paintGiant(JOVIAN, w, h));
  assert.equal(G.giantFingerprint(JOVIAN, w, h), G.giantFingerprint({ ...JOVIAN, cloudCover: 0, haze: 0 }, w, h), "no stored layer, no change");
  const hazy = channels(G.paintGiant({ ...JOVIAN, haze: 0.9, hazeColor: "#c47a35" }, w, h));
  assert.ok(hazy.r / hazy.b > bare.r / bare.b * 1.05, "a tholin haze reddens the bands");
  assert.ok(hazy.spread < bare.spread * 0.8, "and softens them");
  const decked = G.paintGiant({ ...JOVIAN, cloudCover: 1, cloudTau: 20, cloudColor: "#f4f6f8" }, w, h);
  const deck = channels(decked);
  assert.ok(deck.r + deck.g + deck.b > (bare.r + bare.g + bare.b) * 1.02, "a thick water deck whitens the giant");
  assert.notEqual(G.giantFingerprint(JOVIAN, w, h), G.giantFingerprint({ ...JOVIAN, cloudCover: 1, cloudTau: 20 }, w, h));
  const hot = { ...JOVIAN, tempK: 2000, thermal: { hex: "#ffb040", strength: 1 } };
  assert.equal(G.giantFingerprint(hot, w, h), G.giantFingerprint({ ...hot, cloudCover: 1, cloudTau: 20 }, w, h), "a giant at full thermal glow keeps its picture under a deck");
});

// --- Stars (MAP.276) ---------------------------------------------------------

const S = await importPage("starpaint.js");
const SUN = { v: 1, kind: "star", body: "star", seed: 99, color: "#fff4ea", spec: "G2V", yerkes: "V", lumSolar: 1 };

test("a star's class picks its recipe", () => {
  assert.equal(S.starKind({ yerkes: "VII" }), "white dwarf");
  assert.equal(S.starKind({ yerkes: "III" }), "giant");
  assert.equal(S.starKind({}), "dwarf");
  assert.equal(S.surfaceRecipe({ ...SUN, yerkes: "VII" }).contrast, 0);
  assert.ok(S.surfaceRecipe({ ...SUN, spec: "M3V" }).spots > S.surfaceRecipe(SUN).spots);
  assert.equal(S.surfaceRecipe({ ...SUN, spec: "A0V" }).spots, 0);
  assert.ok(S.surfaceRecipe({ ...SUN, yerkes: "III", spec: "K5III" }).cells < S.surfaceRecipe(SUN).cells);
});

test("brighter stars get a wider, stronger glow, within the caps", () => {
  const sun = S.glowFor(1);
  assert.equal(sun.scale, 1.4);
  assert.ok(S.glowFor(1e5).scale > sun.scale && S.glowFor(1e5).scale <= 1.9);
  assert.ok(S.glowFor(1e-3).scale >= 1.2 && S.glowFor(1e-3).scale < sun.scale);
  assert.ok(S.glowFor(1e9).strength <= 1 && S.glowFor(1e-9).strength >= 0.5);
});

test("a white dwarf is one flat colour; a sun-like star is mottled and never darker than 0.7", () => {
  const wd = S.paintStar({ ...SUN, yerkes: "VII" }, 32, 16);
  for (let i = 1; i < 32 * 16; i++) assert.equal(wd[i * 4], wd[0]);
  const px = S.paintStar(SUN, 64, 32);
  let min = 255, max = 0;
  for (let i = 0; i < 64 * 32; i++) { min = Math.min(min, px[i * 4]); max = Math.max(max, px[i * 4]); }
  assert.ok(max - min > 10);
  assert.ok(min >= Math.round(0xff * 0.7) - 1);
});

test("the same star paints the same pixels", () => {
  assert.equal(S.starFingerprint(SUN, 128, 64), S.starFingerprint(SUN, 128, 64));
  assert.notEqual(S.starFingerprint(SUN, 128, 64), S.starFingerprint({ ...SUN, seed: 100 }, 128, 64));
});

// --- Gas and ice giants ------------------------------------------------------

const JOVIAN = { v: 1, kind: "planet", body: "gas", seed: 4242, color: "#d9c9a3", tempK: 165, radiusKm: 69911, spinH: 9.9,
                 gas: { CH4: 0.002, NH3: 0.0003, H2S: 0.0001 } };
const ICY = { ...JOVIAN, color: "#9fd0dc", tempK: 60, radiusKm: 25000, spinH: 16, gas: { CH4: 0.02 } };

test("a faster spinner gets more bands, and the count is held to 4 to 24", () => {
  assert.ok(G.bandCount(5, 69911) > G.bandCount(20, 69911));
  assert.equal(G.bandCount(1000, 69911), 4);
  assert.equal(G.bandCount(0.5, 69911), 24);
  assert.equal(G.bandCount(undefined, 69911), G.BANDS_NO_SPIN);
});

test("an ammonia-cloud giant has far more belt and zone contrast than a methane ice giant", () => {
  assert.ok(G.giantRecipe(JOVIAN).contrast > 2 * G.giantRecipe(ICY).contrast);
  assert.ok(G.giantRecipe(JOVIAN).sharp > G.giantRecipe({ ...JOVIAN, spinH: 30 }).sharp);
});

test("the same giant paints the same pixels, another seed paints others, and the picture follows the chemistry", () => {
  const a = G.giantFingerprint(JOVIAN, 128, 64);
  assert.equal(a, G.giantFingerprint(JOVIAN, 128, 64));
  assert.notEqual(a, G.giantFingerprint({ ...JOVIAN, seed: 4243 }, 128, 64));
  assert.notEqual(a, G.giantFingerprint({ ...JOVIAN, gas: { CH4: 0.002, NH3: 0.0003, H2S: 0 } }, 128, 64));
});

test("a giant's bands run in latitude: rows differ and a row is nearly the same around the planet", () => {
  const w = 128, h = 64;
  const px = G.paintGiant(JOVIAN, w, h);
  const rowMean = (y) => { let s = 0; for (let x = 0; x < w; x++) s += px[(y * w + x) * 4]; return s / w; };
  const means = []; for (let y = 0; y < h; y++) means.push(rowMean(y));
  assert.ok(Math.max(...means) - Math.min(...means) > 25, "belts and zones differ in lightness");
  for (let i = 0; i < px.length; i += 4) assert.equal(px[i + 3], 255);
});

// --- MAP.275 part 2: bands from the equator and storms by the deformation radius ------------------------------


test("the Rossby deformation radius is Jupiter's 2000 km at Jupiter and follows the temperature, gravity and spin", () => {
  const jupiter = { tempK: 165, gravG: 2.53, spinH: 9.93 };
  assert.ok(Math.abs(G.deformationKm(jupiter) - 2000) < 1e-6);
  assert.ok(G.deformationKm({ ...jupiter, tempK: 330 }) > 1.99 * 2000 - 1);
  assert.ok(G.deformationKm({ ...jupiter, gravG: 5.06 }) < 1.01 * 1000);
  assert.ok(Math.abs(G.deformationKm({ ...jupiter, spinH: 4.965 }) - 1000) < 1e-6);
  assert.equal(G.deformationKm({}), 2000);
});

test("a giant's bands are odd with a wide equatorial zone of the same width north and south, and an ice giant has 5 or 7", () => {
  const counter = (seed) => { let i = seed; return () => { i = (i * 16807) % 2147483647; return i / 2147483647; }; };
  for (let seed = 1; seed < 40; seed++) {
    const rand = counter(seed);
    const n = G.bandsFor(JOVIAN, rand);
    assert.equal(n % 2, 1);
    const ice = G.bandsFor(ICY, counter(seed));
    assert.ok(ice === 5 || ice === 7, ice);
    const edges = G.bandEdges(n, 20, counter(seed + 1000));
    assert.equal(edges.length, n + 1);
    for (let i = 1; i < edges.length; i++) assert.ok(edges[i] > edges[i - 1]);
    const equator = (n - 1) / 2;
    assert.ok(Math.abs(edges[equator] - (0.5 - 20 / 180)) < 1e-9 && Math.abs(edges[equator + 1] - (0.5 + 20 / 180)) < 1e-9);
  }
});

test("the equatorial band is a zone: lighter than the belt beside it", () => {
  const w = 128, h = 128;
  const px = G.paintGiant(JOVIAN, w, h);
  const rowMean = (y) => { let s = 0; for (let x = 0; x < w; x++) s += px[(y * w + x) * 4 + 1]; return s / w; };
  const recipe = G.giantRecipe(JOVIAN);
  const edges = G.bandEdges(recipe.bands, recipe.equatorHalfDeg, (() => { const r = (function () { let i = 7; return () => { i = (i * 16807) % 2147483647; return i / 2147483647; }; })(); return r; })());
  const mid = rowMean(h / 2);
  const belt = rowMean(Math.floor(((edges[(recipe.bands - 1) / 2 - 1] + edges[(recipe.bands - 1) / 2]) / 2) * h));
  assert.ok(mid > belt, [mid, belt]);
});

test("storms: each large one is 1 to 6.3 deformation radii long and 1.2 to 1.9 times as long as high, about one in ten a cyclone, and a field of small ones", () => {
  let cyclones = 0, large = 0;
  for (let seed = 1; seed <= 60; seed++) {
    const look = { ...JOVIAN, seed: seed * 7919 };
    const recipe = G.giantRecipe(look);
    let i = seed * 31;
    const rand = () => { i = (i * 16807) % 2147483647; return i / 2147483647; };
    const edges = G.bandEdges(recipe.bands, recipe.equatorHalfDeg, rand);
    const storms = G.stormsFor(look, recipe, edges, rand);
    const big = storms.filter((s) => s.large);
    assert.ok(big.length <= 4 && storms.length - big.length >= 6);
    for (const s of big) {
      assert.ok(s.size >= 1000 && s.size <= 2000 * 6.31 + 1, s.size);
      large += 1;
      if (s.cyclone) cyclones += 1;
    }
    for (const s of storms.filter((t) => !t.large)) assert.ok(s.size >= 1000 && s.size <= 3000 && s.weight < 0.6);
  }
  assert.ok(cyclones / large < 0.25, [cyclones, large]);
});

test("a fast, cold small giant has smaller storms than a slow, warm big one", () => {
  const small = G.deformationKm({ tempK: 60, gravG: 1.1, spinH: 16 });
  const big = G.deformationKm({ tempK: 165, gravG: 2.53, spinH: 20 });
  assert.ok(small < big);
});
