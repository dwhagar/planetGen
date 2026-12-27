// html/static/solidpaint.js
//
// The painter for solid worlds (planets and moons) -- MAP.273, R4a of the body-rendering plan
// (docs/design/interface/body-rendering.md). A pure function from a look record (planetgen/web/maps/bodylook.py)
// and a size to equirectangular RGBA pixels: ocean, land and ice, in a deliberately rough few-tone vector style,
// with soft edges and a thin lighter coast.
//
// What the numbers mean on the picture:
//   * the sea level is chosen so the area under it (weighted by cos(latitude), the area an equirectangular row
//     really covers) equals the stored `ocean` fraction, so the page's numbers and the picture agree;
//   * ice sits where the mean temperature, lowered toward the poles, is below the freezing point of water, with a
//     ragged edge from the same seeded noise;
//   * land is one color, two tones by height: the lab color of the stored ground types (look.quality "composition",
//     MAP.274), or a stand-in from temperature (look.quality "estimate") where no ground is stored;
//   * `look.craters` (the impact history, planetgen/physics/crater_history.py: [diameter km, count over the whole body], smallest first) is drawn as
//     seeded craters, a darker floor inside a lighter rim, each size from its own stream so a crater is the same at every picture size; a pixel of sea has none;
//   * the air is seen through (MAP.350): `veil` (0 to 1, the air's optical depth) tints the ground toward the sky color `glow` and
//     lowers its contrast, `haze` (haze and dust depth) lowers the contrast and softens it further, and `cloudCover` with `cloudTau`
//     lay a seeded, whitish cloud layer over it. A look without those fields is painted exactly as it was.
//
// Same look, same size: same pixels. Do not change the noise without a changelog note.

// Versioned like every sibling import (a static import would drop `?v=`).
const VERSION_QUERY = new URL(import.meta.url).search;
const { fbm, hashPixels, makeRandom, parseHex } = await import(`./bodytexture.js${VERSION_QUERY}`);

// The colors of ice on land and of ice over the sea (display choices, not stored).
export var ICE_COLOR = "#f2f6fa";
export var SEA_ICE_COLOR = "#dbe8f2";
// The local temperature, K, under which a pixel is drawn as ice (about where sea water freezes).
var FREEZING_K = 271;
// How much colder than the mean a pole is drawn, K. The cooling grows with the fourth power of the sine of the latitude, so it is
// felt only near the poles.
var POLE_COOLING_K = 35;
// The number of height steps `seaLevel` sorts the heights into: the level it returns is exact to one step.
var HISTOGRAM_BINS = 1024;

// `x` held inside 0 to 1.
function clamp01(x) {
  return x < 0 ? 0 : x > 1 ? 1 : x;
}

// The color `rgb` made `k` times as bright, each of its three numbers capped at 255.
function scaled(rgb, k) {
  return [Math.min(255, rgb[0] * k), Math.min(255, rgb[1] * k), Math.min(255, rgb[2] * k)];
}

// The color the share `t` of the way from `a` to `b` (0 gives `a`, 1 gives `b`); a color is three numbers, 0 to 255.
function mix(a, b, t) {
  return [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
}

// The elevation at which `fraction` of the sphere's area lies below, from the elevation field `elev` (w * h values
// in [0, 1)), weighting each row by cos(latitude).
export function seaLevel(elev, w, h, fraction) {
  var bins = new Float64Array(HISTOGRAM_BINS);
  var total = 0;
  for (var y = 0; y < h; y++) {
    var weight = Math.cos((0.5 - (y + 0.5) / h) * Math.PI);
    for (var x = 0; x < w; x++) {
      var bin = Math.min(HISTOGRAM_BINS - 1, Math.floor(elev[y * w + x] * HISTOGRAM_BINS));
      bins[bin] += weight;
      total += weight;
    }
  }
  var target = clamp01(fraction) * total;
  var run = 0;
  for (var b = 0; b < HISTOGRAM_BINS; b++) {
    run += bins[b];
    if (run >= target) return (b + 1) / HISTOGRAM_BINS;
  }
  return 1;
}

// How the stored water state turns into what is drawn: the sea fraction, and whether the whole surface is ice or
// hidden under a haze deck.
function waterState(look) {
  var hydro = look.hydro;
  var ocean = typeof look.ocean === "number" ? clamp01(look.ocean) : 0;
  if (hydro === "ice") return { ocean: 0, allIce: true, haze: false };
  if (hydro === "ice-covered ocean") return { ocean: 0, allIce: true, haze: false, underIce: true };
  if (hydro === "vapor") return { ocean: 0, allIce: false, haze: true };
  if (hydro === "hycean") return { ocean: 1, allIce: false, haze: false };
  if (hydro === "dry") return { ocean: 0, allIce: false, haze: false };
  return { ocean: ocean, allIce: false, haze: false };
}

// The color of a cloud whose material is not known.
export var CLOUD_COLOR = "#f4f6f8";
// The most the air does to the ground (MAP.350), each reached at a `veil` or a `haze` of 1: the share of a pixel's color that the
// sky's color replaces (`VEIL_TINT_MAX`) or the haze's (`HAZE_TINT_MAX`), and the share of the contrast that is taken away
// (`VEIL_FLATTEN_MAX`, `HAZE_FLATTEN_MAX`).
var VEIL_TINT_MAX = 0.55;
var VEIL_FLATTEN_MAX = 0.4;
var HAZE_TINT_MAX = 0.45;
var HAZE_FLATTEN_MAX = 0.6;
// The opacity a very thick cloud reaches, and the cloud depth (`cloudTau`) at which a cloud is 63 percent of the way there.
var CLOUD_OPACITY_MAX = 0.85;
var CLOUD_TAU_SCALE = 2;

// How bright a color is to the eye, 0 to 255 (the Rec. 709 weights of red, green and blue).
function luminance(c) {
  return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
}

// The air over the ground (MAP.350): flattens the picture toward its mean, tints it toward the sky color at the same brightness, and lays
// the cloud over it. Changes `rgb` in place; returns how many extra blur passes the picture takes (a thick haze softens it).
function applyAir(look, rgb, w, h, seed) {
  var veil = clamp01(typeof look.veil === "number" ? look.veil : 0);
  var haze = clamp01(typeof look.haze === "number" ? look.haze : 0);
  var cover = clamp01(typeof look.cloudCover === "number" ? look.cloudCover : 0);
  var cloudTau = typeof look.cloudTau === "number" ? look.cloudTau : 0;
  var n = w * h;
  if (veil > 0 || haze > 0) {
    var mean = [0, 0, 0];
    for (var i = 0; i < n; i++) {
      mean[0] += rgb[i * 3];
      mean[1] += rgb[i * 3 + 1];
      mean[2] += rgb[i * 3 + 2];
    }
    mean = [mean[0] / n, mean[1] / n, mean[2] / n];
    var keep = (1 - VEIL_FLATTEN_MAX * veil) * (1 - HAZE_FLATTEN_MAX * haze);
    var tint = look.glow ? parseHex(look.glow) : null;
    var tintLum = tint ? luminance(tint) : 0;
    var amount = tint && tintLum > 0 ? VEIL_TINT_MAX * veil : 0;
    // MAP.418: the haze layer is colored by its material (tholin orange, dust tan), at the picture's own brightness.
    var hazeTint = look.hazeColor ? parseHex(look.hazeColor) : null;
    var hazeLum = hazeTint ? luminance(hazeTint) : 0;
    var hazeAmount = hazeTint && hazeLum > 0 ? HAZE_TINT_MAX * haze : 0;
    for (var j = 0; j < n; j++) {
      var c = [rgb[j * 3], rgb[j * 3 + 1], rgb[j * 3 + 2]];
      c = mix(mean, c, keep);
      if (amount > 0) {
        var k = luminance(c) / tintLum;
        c = mix(c, [tint[0] * k, tint[1] * k, tint[2] * k], amount);
      }
      if (hazeAmount > 0) {
        var kh = luminance(c) / hazeLum;
        c = mix(c, [hazeTint[0] * kh, hazeTint[1] * kh, hazeTint[2] * kh], hazeAmount);
      }
      rgb[j * 3] = Math.min(255, c[0]);
      rgb[j * 3 + 1] = Math.min(255, c[1]);
      rgb[j * 3 + 2] = Math.min(255, c[2]);
    }
  }
  if (cover > 0 && cloudTau > 0) {
    var field = new Float32Array(n);
    for (var y = 0; y < h; y++) {
      var v = (y + 0.5) / h;
      // More cloud near the equator and the middle latitudes than at about 30 degrees and the poles (a loose Hadley pattern).
      var lat = Math.abs(0.5 - v) * 2;
      var band = 0.08 * Math.cos(lat * Math.PI * 3);
      for (var x = 0; x < w; x++) field[y * w + x] = fbm((x + 0.5) / w, v, seed ^ 0xc10d, 5, 4) + band;
    }
    var cut = seaLevel(field.map(function (f) { return clamp01(f); }), w, h, 1 - cover);
    var opacity = CLOUD_OPACITY_MAX * (1 - Math.exp(-cloudTau / CLOUD_TAU_SCALE));
    var white = parseHex(look.cloudColor || CLOUD_COLOR);       // MAP.418: the cloud's own color when its material is known
    for (var m = 0; m < n; m++) {
      var t = clamp01((field[m] - cut) / 0.12 + 0.5);
      if (cover >= 1) t = 1;
      var a = opacity * t;
      if (a <= 0) continue;
      var shade = 0.9 + 0.2 * field[m];
      rgb[m * 3] += (Math.min(255, white[0] * shade) - rgb[m * 3]) * a;
      rgb[m * 3 + 1] += (Math.min(255, white[1] * shade) - rgb[m * 3 + 1]) * a;
      rgb[m * 3 + 2] += (Math.min(255, white[2] * shade) - rgb[m * 3 + 2]) * a;
    }
  }
  return haze > 0.5 || veil > 0.8 ? 1 : 0;
}

// The most of the ground one size of crater covers on the picture, as a share of the sphere: however many the history lists, a size is drawn with no more craters than this (a picture has only so many pixels).
var CRATER_COVER_MAX = 0.06;
// How much a fresh crater darkens its floor and lightens its rim (a share of the ground's brightness).
var CRATER_CONTRAST = 0.12;
// The smallest crater drawn, pixels across; a smaller one is not a crater on this picture.
var CRATER_MIN_PIXELS = 2;
// How far a crater is stretched across longitude near a pole, at most (an equirectangular picture is wider than the ground there by 1 over cos(latitude)).
var CRATER_POLE_STRETCH = 6;

// Draws the craters of `look.craters` into `rgb` (w x h x 3): each [diameter km, count] is drawn from its own seeded stream, uniform on the sphere, with a darker floor and a lighter rim,
// fainter the older (a random share). Craters smaller than `CRATER_MIN_PIXELS` on this picture are left out, and sea has none (the sea level is `tone` under 2) unless the whole world is `allIce`.
function paintCraters(look, rgb, tone, w, h, seed, allIce) {
  var list = look.craters;
  if (!list || !list.length || !(look.radiusKm > 0)) return;
  // Pixels a kilometre of the ground covers along a meridian: a half turn of the sphere is h rows.
  var perKm = h / (Math.PI * look.radiusKm);
  for (var i = 0; i < list.length; i++) {
    var diameterKm = list[i][0];
    var radiusKm = look.radiusKm;
    var count = Math.min(list[i][1], Math.floor((CRATER_COVER_MAX * 16 * radiusKm * radiusKm) / (diameterKm * diameterKm)));
    var size = diameterKm * perKm;
    if (size < CRATER_MIN_PIXELS) continue;
    var rnd = makeRandom((seed ^ 0x5bd1e995 ^ Math.imul(Math.round(diameterKm * 1000), 0x9e3779b1)) >>> 0);
    for (var n = 0; n < count; n++) {
      var lon = rnd();
      var lat = Math.asin(2 * rnd() - 1);
      var fresh = 0.3 + 0.7 * rnd();
      var span = 0.8 + 0.4 * rnd();
      var cx = lon * w;
      var cy = (0.5 - lat / Math.PI) * h;
      var ix = Math.min(w - 1, Math.floor(cx));
      var iy = Math.min(h - 1, Math.floor(cy));
      if (!allIce && tone[iy * w + ix] < 2) continue;
      var ry = (size * span) / 2;
      var stretch = Math.min(CRATER_POLE_STRETCH, 1 / Math.max(Math.cos(lat), 1e-6));
      var rx = ry * stretch;
      for (var dy = -Math.ceil(ry); dy <= Math.ceil(ry); dy++) {
        var py = Math.floor(cy) + dy;
        if (py < 0 || py >= h) continue;
        for (var dx = -Math.ceil(rx); dx <= Math.ceil(rx); dx++) {
          var d = Math.sqrt((dx / rx) * (dx / rx) + (dy / ry) * (dy / ry));
          if (d > 1) continue;
          var px = (((Math.floor(cx) + dx) % w) + w) % w;
          var at = (py * w + px) * 3;
          // Floor: darker toward the middle edge; rim: a lighter ring at the edge.
          var k = d < 0.78 ? 1 - CRATER_CONTRAST * fresh : 1 + CRATER_CONTRAST * fresh * (1 - Math.abs(d - 0.89) / 0.11);
          rgb[at] = Math.min(255, rgb[at] * k);
          rgb[at + 1] = Math.min(255, rgb[at + 1] * k);
          rgb[at + 2] = Math.min(255, rgb[at + 2] * k);
        }
      }
    }
  }
}

// Paints `look` into a w x h RGBA array (Uint8ClampedArray).
// Row 0 is the north pole and the picture wraps in longitude. The work, in order: the heights and the sea level, the four tones,
// the color of each pixel (a haze deck, an ice sheet, or sea and land with a lighter coast and ice where it is cold), the air
// the craters, the air over it, the blur.
export function paintSolid(look, w, h) {
  var seed = look.seed >>> 0;
  var water = waterState(look);
  var land = parseHex(look.color);
  var sea = parseHex(look.oceanColor || "#1f4f8f");
  var ice = parseHex(ICE_COLOR);
  var seaIce = parseHex(SEA_ICE_COLOR);
  var temp = typeof look.tempK === "number" ? look.tempK : null;

  var elev = new Float32Array(w * h);
  var iceNoise = new Float32Array(w * h);
  for (var y = 0; y < h; y++) {
    for (var x = 0; x < w; x++) {
      var u = (x + 0.5) / w;
      var v = (y + 0.5) / h;
      elev[y * w + x] = fbm(u, v, seed, 4, 4);
      iceNoise[y * w + x] = fbm(u, v, seed ^ 0x51ed, 6, 2);
    }
  }

  // The sea level as a height: under every height (-1) on a world with no sea, over every height (1.01) on one that is all sea.
  var level = water.ocean > 0 ? (water.ocean >= 1 ? 1.01 : seaLevel(elev, w, h, water.ocean)) : -1;
  // Where the land starts: land under the middle between here and the top is the low tone, the rest the high tone.
  var base = level < 0 ? 0 : Math.min(level, 1);
  // How deep the sea is, 0 to 1 (4 km and deeper is 1; 2 km stands in for a depth that is not stored). A deeper sea is drawn darker,
  // with a narrower shallow rim.
  var depthT = clamp01((look.oceanKm || 2) / 4);
  var deepMul = 0.85 - 0.3 * depthT;
  var shallowSpan = 0.08 + 0.05 * (1 - depthT);

  // Tone classes: 0 deep sea, 1 shallow sea, 2 low land, 3 high land.
  var tone = new Uint8Array(w * h);
  for (var i = 0; i < w * h; i++) {
    var e = elev[i];
    if (e < level) tone[i] = e < level - shallowSpan ? 0 : 1;
    else tone[i] = e < base + (1 - base) * 0.5 ? 2 : 3;
  }

  var rgb = new Float32Array(w * h * 3);
  for (var yy = 0; yy < h; yy++) {
    var lat = (0.5 - (yy + 0.5) / h) * Math.PI;
    var s = Math.abs(Math.sin(lat));
    // The share of the polar cooling this row feels: 0 at the equator, 1 at a pole.
    var cap = s * s * s * s;
    for (var xx = 0; xx < w; xx++) {
      var k = yy * w + xx;
      var t = tone[k];
      var isSea = t < 2;
      var c;
      if (water.haze) {
        c = mix(land, [255, 255, 255], 0.35 + 0.25 * iceNoise[k]);
      } else if (water.allIce) {
        c = scaled(water.underIce ? mix(ice, sea, 0.18) : ice, 0.92 + 0.12 * elev[k]);
      } else {
        if (t === 0) c = scaled(sea, deepMul);
        else if (t === 1) c = scaled(sea, 1.08);
        else if (t === 2) c = scaled(land, 0.95);
        else c = scaled(land, 1.2);
        // Thin lighter coast: a land pixel with sea beside it.
        if (!isSea) {
          var x0 = xx > 0 ? xx - 1 : w - 1;
          var x1 = xx < w - 1 ? xx + 1 : 0;
          var nearSea =
            tone[yy * w + x0] < 2 ||
            tone[yy * w + x1] < 2 ||
            (yy > 0 && tone[(yy - 1) * w + xx] < 2) ||
            (yy < h - 1 && tone[(yy + 1) * w + xx] < 2);
          if (nearSea) c = mix(c, [255, 255, 255], 0.3);
        }
        if (temp !== null) {
          var localT = temp - POLE_COOLING_K * cap + (iceNoise[k] - 0.5) * 8;
          if (localT < FREEZING_K) c = mix(c, isSea ? seaIce : ice, isSea ? 0.85 : 0.95);
        }
      }
      rgb[k * 3] = c[0];
      rgb[k * 3 + 1] = c[1];
      rgb[k * 3 + 2] = c[2];
    }
  }

  // The scars come first, so the air (its veil, haze and cloud) is seen over them as it is over the ground.
  if (!water.haze) paintCraters(look, rgb, tone, w, h, seed, water.allIce);

  var extraBlur = look.atm ? applyAir(look, rgb, w, h, seed) : 0;

  // Soft edges: one 3 x 3 weighted blur, wrapping in longitude (a second pass under a thick haze).
  var out = new Uint8ClampedArray(w * h * 4);
  var weights = [1, 2, 1, 2, 4, 2, 1, 2, 1];
  for (var pass = 0; pass <= extraBlur; pass++) {
    for (var by = 0; by < h; by++) {
      for (var bx = 0; bx < w; bx++) {
        var r = 0;
        var g = 0;
        var b = 0;
        var sum = 0;
        var wi = 0;
        for (var oy = -1; oy <= 1; oy++) {
          var ny = by + oy;
          for (var ox = -1; ox <= 1; ox++, wi++) {
            if (ny < 0 || ny >= h) continue;
            var nx = (bx + ox + w) % w;
            var j = (ny * w + nx) * 3;
            var wt = weights[wi];
            r += rgb[j] * wt;
            g += rgb[j + 1] * wt;
            b += rgb[j + 2] * wt;
            sum += wt;
          }
        }
        var o = (by * w + bx) * 4;
        out[o] = Math.round(r / sum);
        out[o + 1] = Math.round(g / sum);
        out[o + 2] = Math.round(b / sum);
        out[o + 3] = 255;
      }
    }
    if (pass < extraBlur) {
      for (var q = 0; q < w * h; q++) {
        rgb[q * 3] = out[q * 4];
        rgb[q * 3 + 1] = out[q * 4 + 1];
        rgb[q * 3 + 2] = out[q * 4 + 2];
      }
    }
  }
  return out;
}

// The picture's fingerprint, for the determinism tests.
export function solidFingerprint(look, w, h) {
  return hashPixels(paintSolid(look, w, h));
}
