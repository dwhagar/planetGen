// html/static/giantpaint.js
//
// The painter for gas and ice giants (R6a of the body-rendering plan, docs/design/interface/body-rendering.md section 5). A pure
// function from a look record (planetgen/web/maps/bodylook.py) and a size to equirectangular RGBA pixels: belts and zones in
// latitude, wavy edges, a few oval storms, and a palette set by what the clouds are made of.
//
// What the numbers mean on the picture (all display choices, a picture and not physics; the constants are stand-ins):
//   * the band count comes from the spin and the size: a fast spinner has narrower bands (the Rossby scale shrinks), so
//     `n = clamp(round(BAND_K * (R / R_JUPITER) / P_hours), 4, 24)`; with no stored spin the count is `BANDS_NO_SPIN`;
//   * the edge sharpness comes from the band count (many narrow bands are crisp, a few wide ones soft);
//   * the contrast between belts and zones comes from the cloud-top temperature, the way the clouds change: methane over
//     everything is nearly featureless (Neptune), ammonia clouds contrast most (Jupiter and Saturn), water clouds less, and
//     a cloudless or silicate-hot giant almost none;
//   * the palette comes from the stored gases: methane tints the air blue-green, ammonia clouds are cream, hydrogen sulfide
//     (the source of the ammonium hydrosulfide browns) warms the belts, water whitens the zones;
//   * MAP.275 part 2: the bands are laid out from the equator outward (a wide equatorial zone, half-width 15 to 30 degrees, then belt and zone by turns,
//     the same on both sides); an ice giant (cloud tops under 130 K) gets 5 or 7 bands (2 or 3 a hemisphere and the equatorial zone);
//   * storms: 1 to 4 large ovals, more with more bands, each 1 to 6.3 Rossby deformation radii across (the radius from the cloud-top temperature,
//     gravity and spin, 2000 km at Jupiter), an aspect ratio of 1.2 to 1.9, nine in ten anticyclones (tinted by the minor chromophore) and the rest
//     dark cyclones, and a field of small ones (1000 to 3000 km) as texture.
//
//   * MAP.421: a giant that stores a haze (`look.haze`, `look.hazeColor`) and a cloud (`look.cloudCover`, `look.cloudTau`, `look.cloudColor`) has them laid over
//     its bands: the haze flattens the bands toward their mean and tints them toward its color at the picture's own brightness, the cloud is a
//     patchy deck, streaked along the longitude, in the cloud's color, thicker with `cloudTau` and over `cloudCover` of the disk; a hot giant's deck
//     fades with its thermal glow so the glow stays. A look with none of these keys is painted as before.
//
// Same look, same size: same pixels. Do not change the noise or the constants without a changelog note.

// Versioned like every sibling import (a static import would drop `?v=`).
const VERSION_QUERY = new URL(import.meta.url).search;
const { fbm, hashPixels, makeRandom, parseHex } = await import(`./bodytexture.js${VERSION_QUERY}`);

// Jupiter's equatorial radius, km: the size the band count is scaled by, and the radius of a giant that stores none.
export var JUPITER_RADIUS_KM = 71492;
// The band count of `bandCount`: `BAND_K` times the radius in Jupiter radii over the spin in hours (12 for Jupiter), kept between
// `BANDS_MIN` and `BANDS_MAX`; a giant with no stored spin gets `BANDS_NO_SPIN`.
export var BAND_K = 120;
export var BANDS_MIN = 4;
export var BANDS_MAX = 24;
export var BANDS_NO_SPIN = 8;

// MAP.275 part 2: the laws of the research report (reports/gen670-body-rendering-research-2026-11-04.md sections 2 and 3, rows RNG11 to RNG18).
export var DEFORMATION_JUPITER_KM = 2000;       // the Rossby deformation radius at Jupiter's mid-latitudes [R5081]
// Jupiter's cloud-top temperature, gravity and spin, which `deformationKm` scales from.
var TEMP_JUPITER_K = 165;
var GRAVITY_JUPITER_G = 2.53;
var SPIN_JUPITER_H = 9.93;
export var STORM_SIZE_MIN_KM = 1000;            // a large storm is no smaller
export var STORM_SIZE_LOG_RANGE = 0.8;          // 1 to 6.3 deformation radii across (log10)
export var STORM_ASPECT_MIN = 1.2;              // the drawn oval's length over its height, 1.2 to 1.9
export var STORM_ASPECT_MAX = 1.9;
export var CYCLONE_SHARE = 0.1;                 // nine in ten of Jupiter's vortices are anticyclones
export var SMALL_STORM_MIN_KM = 1000;
export var SMALL_STORM_MAX_KM = 3000;
export var EQUATOR_HALF_MIN_DEG = 15;           // the equatorial zone's half-width: Jupiter's 15 degrees to Saturn's 30
export var EQUATOR_HALF_MAX_DEG = 30;
export var ICE_GIANT_BANDS = [5, 7];            // an ice giant: 2 or 3 bands a hemisphere and the equatorial zone

// Belt and zone contrast (0 to 1, the lightness step) by cloud-top temperature, K: linear between the rows.
var CONTRAST_BY_TEMP = [
  [60, 0.06],     // methane air over everything: nearly featureless
  [130, 0.08],
  [160, 0.3],     // ammonia clouds
  [240, 0.3],
  [300, 0.18],    // water clouds
  [600, 0.12],
  [900, 0.06],    // cloudless or alkali-dark
  [1400, 0.04],
  [2400, 0.03],
];
// The colors (red, green, blue) the recipe pulls the giant's own color toward: ammonia cloud, a belt warmed by the chromophores,
// a belt of cold methane air, and a red storm.
var CREAM = [240, 232, 214];
var WARM_BELT = [150, 95, 60];
var COLD_BELT = [60, 120, 150];
var STORM_RED = [176, 84, 58];
// The cloud-top temperatures, K, that part the regimes: methane air under `HOT_ONSET_K` (an ice giant), ammonia clouds from there
// to `AMMONIA_END_K`, water clouds from there to `WATER_END_K`, neither above.
var HOT_ONSET_K = 130;
var AMMONIA_END_K = 250;
var WATER_END_K = 800;
// The share of each gas in the stored mixture at which its effect on the palette is full (ammonia's, 1e-4, is written out in
// `giantRecipe`).
var H2S_FULL = 3e-4;
var CH4_FULL = 0.02;
var H2O_FULL = 1e-3;
export var HAZE_TINT_MAX = 0.4;                 // MAP.421: the share of a giant's color a thick haze replaces
export var HAZE_FLATTEN_MAX = 0.5;              // and how far it pulls the bands toward their mean
export var DECK_OPACITY_MAX = 0.6;              // a thick cloud deck hides this much of the bands under it
export var DECK_TAU_SCALE = 2;                  // the cloud depth at which a deck is 63 percent of the way there
// The color of a cloud deck whose material is not known.
var DECK_COLOUR = "#f4f6f8";

// `x` held inside 0 to 1.
function clamp01(x) {
  return x < 0 ? 0 : x > 1 ? 1 : x;
}

// The color the share `t` of the way from `a` to `b` (0 gives `a`, 1 gives `b`); a color is three numbers, 0 to 255.
function mix(a, b, t) {
  return [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
}

// The color `rgb` made `k` times as bright, each of its three numbers capped at 255.
function scaled(rgb, k) {
  return [Math.min(255, rgb[0] * k), Math.min(255, rgb[1] * k), Math.min(255, rgb[2] * k)];
}

// 0 at `lo` and below, 1 at `hi` and above, and a smooth S-curve between.
function smoothstep(lo, hi, x) {
  var t = clamp01((x - lo) / (hi - lo));
  return t * t * (3 - 2 * t);
}

// The value of `table` (rows `[x, value]`, `x` rising) at `x`: a straight line between two rows, the first or the last value outside them.
function interpolate(table, x) {
  if (x <= table[0][0]) return table[0][1];
  for (var i = 1; i < table.length; i++) {
    if (x <= table[i][0]) {
      var t = (x - table[i - 1][0]) / (table[i][0] - table[i - 1][0]);
      return table[i - 1][1] + (table[i][1] - table[i - 1][1]) * t;
    }
  }
  return table[table.length - 1][1];
}

// How many belt and zone bands a giant of this spin and size gets.
export function bandCount(spinH, radiusKm) {
  if (!(spinH > 0)) return BANDS_NO_SPIN;
  var size = radiusKm > 0 ? radiusKm / JUPITER_RADIUS_KM : 1;
  return Math.max(BANDS_MIN, Math.min(BANDS_MAX, Math.round((BAND_K * size) / spinH)));
}

// The Rossby deformation radius, km, of a giant: Jupiter's 2000 km scaled by the pressure scale height (the cloud-top temperature over gravity) and
// by the spin (the Coriolis parameter grows with it), `L_D = 2000 km * (T / 165 K) * (2.53 g / g) * (P / 9.93 h)`; what the look record does not store counts as Jupiter's.
export function deformationKm(look) {
  var temp = look.tempK > 0 ? look.tempK : TEMP_JUPITER_K;
  var gravity = look.gravG > 0 ? look.gravG : GRAVITY_JUPITER_G;
  var spin = look.spinH > 0 ? look.spinH : SPIN_JUPITER_H;
  return DEFORMATION_JUPITER_KM * (temp / TEMP_JUPITER_K) * (GRAVITY_JUPITER_G / gravity) * (spin / SPIN_JUPITER_H);
}

// The number of bands laid out from the equator: odd (one equatorial zone and the same number on each side), an ice giant 5 or 7.
export function bandsFor(look, rand) {
  var temp = look.tempK > 0 ? look.tempK : 160;
  if (temp < HOT_ONSET_K) return ICE_GIANT_BANDS[Math.floor(rand() * ICE_GIANT_BANDS.length)];
  var n = bandCount(look.spinH, look.radiusKm);
  return n % 2 === 1 ? n : n + 1;
}

// The edges of `n` bands (n odd) as shares of the way from the north pole (0) to the south pole (1): the equatorial band is centered on 0.5 and
// `halfDeg` degrees either way, the rest share what is left on each side evenly, with a seeded jitter.
export function bandEdges(n, halfDeg, rand) {
  var half = halfDeg / 180;
  var each = (n - 1) / 2;
  var north = [0];
  for (var i = 1; i < each; i++) north.push((i / each) * (0.5 - half) + ((rand() - 0.5) * 0.5 * (0.5 - half)) / each);
  north.push(0.5 - half);
  var edges = north.slice();
  for (var j = each; j >= 0; j--) edges.push(1 - north[j]);
  return edges;
}

// The recipe for a giant's picture: every number the painter uses, from the look record alone.
export function giantRecipe(look) {
  var rand = makeRandom((look.seed >>> 0) ^ 0x6a09e667);
  var temp = look.tempK > 0 ? look.tempK : 160;
  var gas = look.gas || {};
  var known = look.gas !== undefined;
  var base = parseHex(look.color);
  var bands = bandsFor(look, rand);
  var equatorHalfDeg = EQUATOR_HALF_MIN_DEG + (EQUATOR_HALF_MAX_DEG - EQUATOR_HALF_MIN_DEG) * rand();
  var contrast = interpolate(CONTRAST_BY_TEMP, temp) * (0.8 + 0.4 * rand());

  // With no stored mixture the temperature regime stands in: ammonia in its band, methane below it.
  var nh3 = known ? clamp01((gas.NH3 || 0) / 1e-4) : temp >= HOT_ONSET_K && temp < AMMONIA_END_K ? 1 : 0;
  var ch4 = known ? clamp01((gas.CH4 || 0) / CH4_FULL) : temp < HOT_ONSET_K ? 1 : 0;
  var h2s = known ? clamp01((gas.H2S || 0) / H2S_FULL) : 0.5;
  var h2o = known ? clamp01((gas.H2O || 0) / H2O_FULL) : temp >= AMMONIA_END_K && temp < WATER_END_K ? 1 : 0;

  var ammoniaRegime = temp >= HOT_ONSET_K && temp < AMMONIA_END_K;
  var waterRegime = temp >= AMMONIA_END_K && temp < WATER_END_K;
  // How strongly the chromophores color the belts and the storms, 0 to 1: most under ammonia clouds rich in hydrogen sulfide, a
  // little under water clouds, not at all elsewhere.
  var chromo = ammoniaRegime ? clamp01(0.3 + 0.7 * h2s) * (0.7 + 0.3 * nh3) : waterRegime ? 0.15 * (0.5 + 0.5 * h2s) : 0;

  // A zone is the giant's own color pulled toward cream and brightened; a belt is that color darkened and pulled toward the warm
  // belt (ammonia and water regimes) or the cold one (by the methane); a storm is red where the chromophores are strong and
  // whitish elsewhere. The zone's pull and both changes of brightness grow with the contrast.
  var zone = mix(base, CREAM, (ammoniaRegime ? 0.4 * (0.5 + 0.5 * nh3) : waterRegime ? 0.45 * (0.4 + 0.6 * h2o) : 0.12) * clamp01(contrast * 4));
  zone = scaled(zone, 1 + contrast * 0.35);
  var belt = scaled(base, 1 - contrast * 1.4);
  belt = mix(belt, ammoniaRegime || waterRegime ? WARM_BELT : COLD_BELT, ammoniaRegime || waterRegime ? chromo * 0.55 : ch4 * 0.3);
  var storm = chromo > 0.45 ? mix(zone, STORM_RED, 0.5 + 0.4 * chromo) : mix(zone, [255, 255, 255], 0.5);

  // 1 to 4 large storms, more with more bands; one for a nearly featureless giant.
  var stormCount = Math.max(1, Math.min(4, 1 + Math.floor(rand() * 2) + (bands >= 11 ? 1 : 0) + (bands >= 19 ? 1 : 0)));
  if (contrast < 0.1) stormCount = 1;

  return {
    bands: bands,
    equatorHalfDeg: equatorHalfDeg,
    deformationKm: deformationKm(look),
    sharp: 0.25 + 0.7 * clamp01((bands - BANDS_MIN) / 16),
    contrast: contrast,
    chromo: chromo,
    waviness: 0.25 + 0.5 * rand(),
    meanColour: mix(zone, belt, 0.5),
    storms: stormCount,
    stormStrength: clamp01(contrast * 4) * 0.6 + 0.2,
    zone: zone,
    belt: belt,
    stormColor: storm,
  };
}

// The storms of a giant: `r.storms` large ovals and a field of small ones, each `{ u, v, rx, ry, weight, colour, size, cyclone, large }` with the center
// at longitude share `u` and latitude share `v`, the half-sizes `rx` (of the longitude circle) and `ry` (of the half circle from pole to pole), `size` the
// storm's length in km. A large storm is 1 to 6.3 deformation radii long (none under 1000 km), 1.2 to 1.9 times as long as high, nine in ten an
// anticyclone (the tinted oval) and the rest a dark cyclone; the small ones are 1000 to 3000 km, faint.
export function stormsFor(look, r, edges, rand) {
  var radiusKm = look.radiusKm > 0 ? look.radiusKm : JUPITER_RADIUS_KM;
  var n = r.bands;
  var dark = scaled(r.belt, 0.65);
  // One storm `size` km long in a band drawn by lot, centered on the band's middle (never nearer a pole than 0.12 of the way from pole to pole).
  // Its half-sizes are shares of the map, capped at 0.2 and 0.12 so that no storm wraps the planet; the longitude circle it is
  // measured against shrinks with the latitude, to a quarter of the equator's at the least.
  function oval(size, aspect, weight, cyclone, large) {
    var band = Math.floor(rand() * n);
    var v = Math.max(0.12, Math.min(0.88, (edges[band] + edges[band + 1]) / 2));
    var cosLat = Math.max(0.25, Math.cos((v - 0.5) * Math.PI));
    var rx = Math.min(0.2, size / 2 / (2 * Math.PI * radiusKm * cosLat));
    var ry = Math.min(0.12, size / aspect / 2 / (Math.PI * radiusKm));
    return { u: rand(), v: v, rx: rx, ry: ry, weight: weight, size: size, cyclone: cyclone, large: large,
      colour: cyclone ? dark : large ? r.stormColor : mix(r.zone, [255, 255, 255], 0.35) };
  }
  var storms = [];
  for (var s = 0; s < r.storms; s++) {
    var size = r.deformationKm * Math.pow(10, STORM_SIZE_LOG_RANGE * rand());
    var aspect = STORM_ASPECT_MIN + (STORM_ASPECT_MAX - STORM_ASPECT_MIN) * rand();
    var cyclone = rand() < CYCLONE_SHARE;
    if (size >= STORM_SIZE_MIN_KM) storms.push(oval(size, aspect, 1, cyclone, true));
  }
  var small = Math.min(40, 6 + 2 * n);
  for (var q = 0; q < small; q++) {
    var length = SMALL_STORM_MIN_KM + (SMALL_STORM_MAX_KM - SMALL_STORM_MIN_KM) * rand();
    storms.push(oval(length, STORM_ASPECT_MIN + (STORM_ASPECT_MAX - STORM_ASPECT_MIN) * rand(), 0.25 + 0.3 * rand(), rand() < CYCLONE_SHARE, false));
  }
  return storms;
}

// How bright a color is to the eye, 0 to 255 (the Rec. 709 weights of red, green and blue).
function luminance(c) {
  return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
}

// What a giant's stored haze and cloud do to its bands (MAP.421): null when the look stores neither, so the bands are painted as they were.
function airOf(look, r) {
  var haze = clamp01(typeof look.haze === "number" ? look.haze : 0);
  var cover = clamp01(typeof look.cloudCover === "number" ? look.cloudCover : 0);
  var tau = typeof look.cloudTau === "number" ? look.cloudTau : 0;
  var thermal = look.thermal && typeof look.thermal.strength === "number" ? clamp01(look.thermal.strength) : 0;
  var hazeTint = haze > 0 && look.hazeColor ? parseHex(look.hazeColor) : null;
  var hazeLum = hazeTint ? luminance(hazeTint) : 0;
  if (hazeLum <= 0) hazeTint = null;
  var deckOpacity = cover > 0 && tau > 0 ? DECK_OPACITY_MAX * (1 - Math.exp(-tau / DECK_TAU_SCALE)) * (1 - thermal) : 0;
  if (haze <= 0 && deckOpacity <= 0) return null;
  return {
    hazeKeep: 1 - HAZE_FLATTEN_MAX * haze,
    hazeTint: hazeTint,
    hazeLum: hazeLum,
    hazeAmount: hazeTint ? HAZE_TINT_MAX * haze : 0,
    cover: cover,
    deckOpacity: deckOpacity,
    deckCut: 0.8 - 0.6 * cover,          // the share of the field over the cut is about the cover
    deckColour: parseHex(look.cloudColor || DECK_COLOUR),
  };
}

// Equirectangular RGBA pixels, w by h (row 0 is the north pole, column 0 the 0-degree meridian).
export function paintGiant(look, w, h) {
  var r = giantRecipe(look);
  var seed = look.seed >>> 0;
  var rand = makeRandom(seed ^ 0xbb67ae85);
  var n = r.bands;

  // Band edges from the equator outward (a wide equatorial zone, then the rest evenly with a seeded jitter), and a seeded strength for each band.
  var edges = bandEdges(n, r.equatorHalfDeg, rand);
  var strength = [];
  for (var k = 0; k < n; k++) strength.push(0.6 + 0.4 * rand());
  var storms = stormsFor(look, r, edges, rand);

  var out = new Uint8ClampedArray(w * h * 4);
  var air = airOf(look, r);
  var edgeWidth = (1 - r.sharp) * 0.45 + 0.05; // transition width as a share of a band
  for (var y = 0; y < h; y++) {
    var v = (y + 0.5) / h;
    // The bands fade toward the poles: full contrast at the equator, 0.4 of it at a pole.
    var polar = 1 - 0.6 * Math.pow(Math.abs(v - 0.5) * 2, 3);
    for (var x = 0; x < w; x++) {
      var u = (x + 0.5) / w;
      // Wavy edges: shift the latitude with seeded noise along the longitude.
      var wob = (fbm(u, v * 3, seed + 11, 6, 2) - 0.5) * r.waviness * 2;
      var t = Math.max(0, Math.min(0.9999, v + wob / n));
      var b = 0;
      while (b < n - 1 && t >= edges[b + 1]) b++;
      var width = edges[b + 1] - edges[b];
      // 0 for a belt, 1 for a zone, softened across the edges; the equatorial band is a zone and they alternate outward from it.
      var here = (Math.abs(b - (n - 1) / 2) % 2 === 0) ? 1 : 0;
      var near = Math.min(t - edges[b], edges[b + 1] - t) / (width * edgeWidth);
      var tone = here + (0.5 - here) * (1 - smoothstep(0, 1, near));
      var level = clamp01(0.5 + (tone - 0.5) * strength[b] * 2 * polar);
      var rgb = mix(r.belt, r.zone, level);
      // Streaks: fine noise stretched along the longitude.
      var streak = (fbm(u, v * 6, seed + 29, 8, 3) - 0.5) * 2 * r.contrast * 0.9;
      var shade = 1 + streak;
      var pr = rgb[0] * shade;
      var pg = rgb[1] * shade;
      var pb = rgb[2] * shade;
      for (var q = 0; q < storms.length; q++) {
        var st = storms[q];
        var du = Math.abs(u - st.u);
        if (du > 0.5) du = 1 - du;
        var d = Math.sqrt((du / st.rx) * (du / st.rx) + ((v - st.v) / st.ry) * ((v - st.v) / st.ry));
        if (d < 1) {
          var a = (1 - smoothstep(0.4, 1, d)) * r.stormStrength * st.weight;
          pr += (st.colour[0] - pr) * a;
          pg += (st.colour[1] - pg) * a;
          pb += (st.colour[2] - pb) * a;
        }
      }
      if (air) {
        // MAP.421: the haze over the bands, then the cloud deck over the haze.
        if (air.hazeKeep < 1) {
          pr = r.meanColour[0] + (pr - r.meanColour[0]) * air.hazeKeep;
          pg = r.meanColour[1] + (pg - r.meanColour[1]) * air.hazeKeep;
          pb = r.meanColour[2] + (pb - r.meanColour[2]) * air.hazeKeep;
        }
        if (air.hazeTint) {
          var kh = luminance([pr, pg, pb]) / air.hazeLum;
          pr += (Math.min(255, air.hazeTint[0] * kh) - pr) * air.hazeAmount;
          pg += (Math.min(255, air.hazeTint[1] * kh) - pg) * air.hazeAmount;
          pb += (Math.min(255, air.hazeTint[2] * kh) - pb) * air.hazeAmount;
        }
        if (air.deckOpacity > 0) {
          var field = fbm(u, v * 6, seed + 53, 8, 3);       // streaked along the longitude, as the bands are
          var cover = clamp01((field - air.deckCut) / 0.15 + 0.5);
          var da = air.cover >= 1 ? air.deckOpacity : air.deckOpacity * cover;
          var shade = 0.9 + 0.2 * field;
          pr += (Math.min(255, air.deckColour[0] * shade) - pr) * da;
          pg += (Math.min(255, air.deckColour[1] * shade) - pg) * da;
          pb += (Math.min(255, air.deckColour[2] * shade) - pb) * da;
        }
      }
      var o = (y * w + x) * 4;
      out[o] = Math.round(pr);
      out[o + 1] = Math.round(pg);
      out[o + 2] = Math.round(pb);
      out[o + 3] = 255;
    }
  }
  return out;
}

// The picture's fingerprint, for the determinism tests.
export function giantFingerprint(look, w, h) {
  return hashPixels(paintGiant(look, w, h));
}
