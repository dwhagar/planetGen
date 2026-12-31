# planetgen/web/maps/systemmap.py

"""
Interactive 2D "System Map" for the system page (`web/system_pages.py`): a true
top-down plot of every body's *real* position, not a schematic. Each star, planet, moon, and
asteroid belt is placed at its actual angle (from `position_x/y_km`,
already stored relative to whatever it orbits -- see
`physics.planets.update_orbital_position`'s docstring) and a distance from
its own anchor that's log-scaled into a shared pixel budget the whole
scene uses (`_radial_scale_bounds`/`_radial_px`) -- a log scale is what
lets one diagram span both a close binary's ~0.05-0.3 AU separation and an
outer planet's tens-of-AU orbit without either collapsing to a point or
blowing out the frame, the same reasoning `docs/design/galaxy/
galaxy-coordinate-system.md` gives for using parsecs (not km/ly) one scale
level up. A once-only pass of `_relax_markers` then nudges apart any two
markers real angle happened to place too close together (the exact,
minimal-displacement fix, not a wholesale relayout) -- true position
first, decluttering only where it's actually needed.

A single-star or 'close' (P-type) binary system's planets all orbit a
shared origin (the barycenter -- see `pair_host.PairHost`'s
docstring: a 'close' pair's own two stars are placed around that same
origin too, split by their real mass ratio from
`query.system_detail`'s `binary_mutual_position_x/y/z_km` (read from the pair's orbit node), the secondary's position
relative to the primary). A 'wide' (S-type) pair's two stars each anchor
their own independent set of planets/belts (`planets.star_id`/
`asteroid_belts.star_id` says which), and each star gets a scene of its
own (`_render_wide_binary_scenes`): the primary's is the "system" scene,
with a small marker for the secondary at its real direction, and a click
on that marker opens the secondary's scene. A wide pair's real separation
(tens to thousands of AU) is far larger than either star's own planetary
system, so one radial scale shared by both would crush the planets. A
system's further stars, and the inner pairs of its tree that hold planets
or belts, get a marker and a scene of their own the same way
(`_member_stars_scenes`, MAP.290; `_node_pair_hosts`, GEN.332).

Each body is colored by planet class, and a planet's marker is sized
(log-scaled, so a small Class D body and a Class J gas giant both stay
visible on the same diagram) by `radius_km` -- unrelated to the *radial
position* log scale above, which only ever concerns where a body sits,
never how big its own marker is.

Unlike the Sector Map's 3D scene (`starmap.py`: positions come straight
from stored (x, y, z) coordinates -- there's real 3D data to project), this
diagram only ever needs a flat top-down projection (x, y; z is dropped, the
same way a real solar-system diagram ignores the small inclination every
planet's orbit actually has) -- so instead of a rotatable scene, this
renders one flat drawing (two sibling `<svg>` layers, `_scene_svg_pair`)
per "scene": the whole system, plus one more for every planet that has
moons (moons orbit their own parent planet, a completely different
distance scale, so they get their own scene on one linear scale of its
own, MAP.308, rather than sharing the system scene's log scale; a second
scene at true body size where that differs, and one for a planet's
irregular moons, GEN.1086). `static/systemmap.js` just toggles which scene
is visible. Clicking a planet with moons swaps the view so that planet
sits at the scene's own origin with its own moons arranged around it
(mirroring a real "zoom into this planet's moon system" diagram); clicking
any other object or a belt instead fills the info side panel from its
`data-*` attributes, the same click-for-info pattern the Sector Map has
(`static/sectorscene.js`).

The panel also holds the 3D view when `render_system_map_panel` is given a
`scene_url` (MAP.74): the page scripts (`static/systempage3d.js`,
`static/systemview3d.js`) fetch the system's scene JSON there
(`systemscene.build_scene`) and draw it, and the Diagram and 3D buttons
switch between the two.

Every star/planet/moon marker's flat SVG circle is also live-rendered as a
small rotating shaded sphere (three.js, same vendored build
`sectorscene.js` uses -- `static/systemmap.js`'s `#sysmap-spheres-canvas`),
drawn over the flat marker (whose fill stays the class colour, `class_color`); the sphere itself is painted from the body's look
record, `data-look` (`bodylook.py`, MAP.271): a solid world's ocean, land and
ice from its stored water fractions and temperature, a star's colour from
`star_color`, banded with a tilted ring for a gas giant, and wrapped in a
soft fresnel-glow atmosphere shell when the record says it has an atmosphere. One shared
WebGL context draws every visible marker's own sphere each frame via
scissored sub-viewports (not one `<canvas>`/context per body -- browsers
cap how many WebGL contexts can exist at once, easily blown through by a
crowded system), positioned and sized to exactly cover that marker's own
`<circle>` (whose own fill becomes transparent once its sphere is live,
via `sysmap-sphere-active` -- see `static/systemmap.js`), so the sphere
reads as *replacing* the flat marker rather than a separate preview
floating beside it. This is an appearance layer only (no real position
data goes into it) -- the true-position diagram (marker placement, labels,
click-for-info, scene switching) remains this map's actual subject and is
untouched by whether a sphere successfully renders on top of it.
"""

import colorsys
import json
import math
import statistics
import time

from planetgen.physics.constants import AU_TO_KM
from planetgen.web.lib.fmt import (
    esc, format_distance_km, format_gravity_g_short, format_pressure_pa, format_speed_kms, format_temperature_k)
from planetgen.web.maps import impactsources
from planetgen.web.maps.bodylook import look_json, look_note, planet_look, star_look
from planetgen.physics import constants
from planetgen.physics.kepler import true_anomaly_and_distance_elliptical
from planetgen.physics.state_vectors import state_from_elements
from planetgen.web.maps.moonorbits import moon_orbit
from planetgen.web.maps.starmap import _SUN_RADIUS_KM, _rgb_hex, star_color
from planetgen.web.lib.tabledisplay import (
    format_body_distance, format_body_radius, format_period, format_luminosity, format_mass, format_star_radius,
    to_plain_text,
)

from planetgen.names import tree_names
from planetgen.physics import planet_class_text, planet_type, trojan_overlay, trojans

# The whole diagram's fixed coordinate space -- square (unlike the old
# short/wide letterboxed strip), since a true top-down position plot needs
# room in every direction, not just "away from the star". Never scrolled
# or zoomed, so every system's worth of bodies has to fit inside it
# regardless of how many there are (`_radial_px`'s shared log scale is
# what keeps that bounded).
_VIEW_SIZE_PX = 700.0
_CENTER_PX = _VIEW_SIZE_PX / 2
"""float: The middle of the square frame on both axes: where a scene's own anchor is drawn (its star, a pair's barycenter, a
moon scene's planet)."""

# A body's *ideal* radial distance from its own anchor is log-scaled
# between these two bounds (see `_radial_scale_bounds`/`_radial_px`) --
# `_MIN_RADIUS_PX` leaves room near the center for the star marker(s)
# themselves, `_RADIUS_SPREAD_PX` is how much room is left after that
# before running into the fixed frame's own edge (with a small margin for
# labels).
_MIN_RADIUS_PX = 55.0
_RADIUS_SPREAD_PX = 280.0

# Minimum clearance (beyond simple non-overlap) enforced between any two
# markers by `_relax_markers` -- stars and planets/moons alike share one
# list, so a giant/supergiant star's own marker gets exactly the same
# "push the other one out of the way" treatment as two crowded planets,
# rather than the separate, star-specific clearance hack the old
# fixed-layout map needed.
_MARKER_GAP_PX = 6.0

# MAP.290: how far in toward the middle a further star's marker steps when it would land on another one, how far it turns (MAP.213)
# when that line is full, and the angle (radians) the directions of further stars with no stored offset are spread by.
_COMPANION_STEP_PX = 36.0
_COMPANION_TURN_RAD = 0.35
_GOLDEN_ANGLE_RAD = 2.399963
_RELAX_ITERATIONS = 30
"""int: The most passes `_relax_markers` makes over the markers; it stops sooner, after a pass that moves none."""

# A planet's marker radius is log-scaled against these two fixed bounds
# (a small Class D body and the largest Class J giant; `tuning.PLANET_CLASSES`
# itself lists no sizes) -- rather than each system's own
# min/max, so a given radius_km always maps to the same dot size across
# every system's map, not just relative to its own system-mates.
_BODY_RADIUS_LO_KM = 50.0
_BODY_RADIUS_HI_KM = 250_000.0
_PLANET_MIN_R = 6.0
_PLANET_MAX_R = 24.0
"""float: With `_PLANET_MIN_R`, the smallest and the largest radius, px, of a planet's marker (`_planet_radius_px`)."""
_MOON_MIN_R = 4.5
_MOON_MAX_R = 19.0
"""float: With `_MOON_MIN_R`, the same two bounds for a moon's marker. Nothing reads them today: a moon scene sizes its bodies
on its own linear scale (`_moon_scene_scale`, MAP.308)."""

_STAR_MIN_R = 22.0
_STAR_MAX_R = 48.0
"""float: With `_STAR_MIN_R`, the smallest and the largest radius, px, of a star's marker (`_star_radius_px`)."""

# The one fixed size a drilled-into planet was drawn at as its own
# moon-system's "star", regardless of its actual radius_km. Nothing reads
# it today: a moon scene sizes its planet from its real radius on the
# scene's own linear scale (`_moon_scene_scale`, MAP.308).
_CENTER_PLANET_R = 36.0

_ZONE_LABELS = {"h": "Hot zone", "e": "Ecosphere", "c": "Cold zone"}
"""dict: The info panel's words for a planet's or a moon's stored `zone` letter; any other value shows nothing."""

# An asteroid belt is a *range* of orbit radii -- drawn as a full ring
# around its own anchor, the natural true-position shape for "every angle
# at roughly this distance", rather than the old schematic map's
# directional shaded band. The ring runs from the belt's inner edge to its
# outer edge, both mapped through the same log scale as every orbit
# (`_belt_band`), so a planet orbit outside the belt is drawn outside the
# ring. A belt too thin to see is widened to `_BELT_MIN_BAND_PX`, but never
# past a neighboring orbit (less `_BELT_ORBIT_GAP_PX`).
_BELT_MIN_BAND_PX = 9.0
_BELT_ORBIT_GAP_PX = 2.0

# Anchor color per planet class, hand-picked (not derived from any
# physical model, unlike `starmap.py`'s spectral colors -- there's no
# single physical quantity a planet class maps to the way a star's
# spectral letter maps to a blackbody hue) to read as distinct from its
# neighbors while still gesturing at the class's own flavor: A/B/K's
# reds-and-rust for volcanic and scorched worlds, R and Q's hot pinks and
# salmons, C/D's muted greys for dead/icy small bodies, E/P/W's cold blues
# (E deep-frozen, P pale glacier, W the steel between them), F/G/H/L's earthy
# greens-and-tans for the barren-to-vegetated progression, M/O's blues for the
# habitable "water world" spread (M dark, O a brighter ocean blue), I/J/T's
# gas-giant palette, N/Z's hot dry mustard and tan (Venus-hot N, thin-air Z),
# V's high-gravity magenta, S's dark slate for the barren rocky super-Earth,
# and the four named families: U's haze brown (Titan), Y's acid yellow-green
# and X's ammonia aqua. Every class letter has a color (`test_systemmap`
# checks it), so no class reads as the grey default.
_CLASS_COLORS = {
    "A": "#d9483f",
    "B": "#e8823a",
    "C": "#8a7a66",
    "D": "#c9d6e0",
    "E": "#6b84b8",
    "F": "#5f8a72",
    "G": "#a89a5c",
    "I": "#7fd6d0",
    "J": "#d9a441",
    "K": "#b5651d",
    "L": "#4f9e5f",
    "M": "#1c3f7a",
    "N": "#cbb03a",
    "O": "#ff7a1a",
    "S": "#5b6878",
    "T": "#7a86d9",
    "Q": "#d06f6f",
    "R": "#e86f9a",
    "U": "#8c6d3f",
    "V": "#9c3f63",
    "W": "#9bb0c8",
    "X": "#5ec2a0",
    "Y": "#c4d13a",
    "Z": "#d6b08a",
}
_DEFAULT_CLASS_COLOR = "#8a8f9c"
"""str: The grey `class_color` gives a body with no class letter or one `_CLASS_COLORS` lacks."""


def class_color(planet_class):
    """The marker color (`#rrggbb`) of a planet class letter, in either case; `_DEFAULT_CLASS_COLOR` for none or an unknown one."""
    return _CLASS_COLORS.get((planet_class or "").upper(), _DEFAULT_CLASS_COLOR)


def _class_description(planet_class, moon=False):
    """The info panel's description of a class letter (`planet_class_text.description`; `moon` words it for a moon), or "" for
    none or a letter `planet_class_text.DESCRIPTIONS` lacks."""
    letter = (planet_class or "").upper()
    return planet_class_text.description(letter, moon) if letter in planet_class_text.DESCRIPTIONS else ""


def _hex_to_rgb01(hex_color):
    """`(r, g, b)`, each 0 to 1, of a `#rrggbb` color."""
    hex_color = hex_color.lstrip("#")
    return tuple(int(hex_color[i:i + 2], 16) / 255 for i in (0, 2, 4))


def _darken_hex(hex_color, amount):
    """`hex_color` with its lightness (HLS) lowered by `amount`, never under 0: a marker's stroke is its fill darkened."""
    r, g, b = _hex_to_rgb01(hex_color)
    hue, light, sat = colorsys.rgb_to_hls(r, g, b)
    light = max(0.0, light - amount)
    return _rgb_hex(colorsys.hls_to_rgb(hue, light, sat))


def _text_color_for(hex_color):
    """Picks black or white text for a class letter drawn on top of
    `hex_color`, via the standard relative-luminance threshold -- so a
    pale class (D, P) gets dark text and a dark class (M) gets light text
    instead of one hardcoded color washing out on half the palette."""
    r, g, b = _hex_to_rgb01(hex_color)
    luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return "#1b1e28" if luminance > 0.55 else "#ffffff"


def _log_scale(value_km, lo_km, hi_km, min_px, max_px):
    """Where `value_km`, held between `lo_km` and `hi_km`, falls on a log scale that runs from `min_px` to `max_px`; `min_px`
    for no value or one of 0 or less."""
    if not value_km or value_km <= 0:
        return min_px
    value_km = max(lo_km, min(hi_km, value_km))
    frac = (math.log10(value_km) - math.log10(lo_km)) / (math.log10(hi_km) - math.log10(lo_km))
    return min_px + (max_px - min_px) * frac


def _planet_radius_px(radius_km):
    """A planet marker's radius, px: its `radius_km` on the fixed log scale from `_BODY_RADIUS_LO_KM` to `_BODY_RADIUS_HI_KM`."""
    return _log_scale(radius_km, _BODY_RADIUS_LO_KM, _BODY_RADIUS_HI_KM, _PLANET_MIN_R, _PLANET_MAX_R)


def _star_radius_px(radius_km):
    """A star marker's radius, px: `_STAR_MIN_R` plus 9 px times the square root of its radius in solar radii, at most
    `_STAR_MAX_R`; `_STAR_MIN_R` for a star with no radius."""
    if not radius_km or radius_km <= 0:
        return _STAR_MIN_R
    ratio = radius_km / _SUN_RADIUS_KM
    dot_r = _STAR_MIN_R + 9.0 * math.sqrt(ratio)
    return max(_STAR_MIN_R, min(_STAR_MAX_R, dot_r))


def _radial_scale_bounds(distances_km):
    """
    Picks the `(lo, hi)` log bounds every body's own orbital distance is
    scaled between (`_radial_px`) -- shared across the *whole* scene
    (every star's own separation from the barycenter, every planet's own
    distance from its anchor, every belt's own nominal distance), which is
    exactly what makes this one continuous log scale rather than several
    incompatible ones: a close binary's ~0.05 AU separation and an outer
    planet's 30+ AU orbit both land somewhere sane on it instead of either
    collapsing together or blowing out the frame.

    Mirrors the old fixed-layout map's own dynamic-range derivation (a
    typical log-step below the smallest real distance as the floor, rather
    than anchoring the floor to the smallest distance itself, which would
    force it to `frac=0` by construction and collapse the star-to-first-
    orbit gap to nothing) -- just no longer tied to any particular ordering
    of bodies, since real angle (not rank) now decides direction.

    Args:
        distances_km (list[float]): Every real, meaningful distance in the
            scene (0 or negative entries are ignored -- a body sitting
            exactly on its own anchor has nothing to scale).

    Returns:
        tuple[float, float]: `(lo_km, hi_km)`.
    """
    valid = sorted(d for d in distances_km if d and d > 0)
    if len(valid) >= 2:
        log_vals = [math.log10(d) for d in valid]
        typical_step = statistics.median(b - a for a, b in zip(log_vals, log_vals[1:]))
        if typical_step <= 0:
            typical_step = 0.3
        lo = 10 ** (log_vals[0] - typical_step)
        hi = 10 ** log_vals[-1]
    elif valid:
        lo, hi = valid[0] / 3.0, valid[0]
    else:
        lo = hi = 1.0
    return lo, hi


def _radial_px(distance_km, lo_km, hi_km):
    """Maps `distance_km` to a pixel radius via the shared log scale
    (`_radial_scale_bounds`) -- `0.0` for a body sitting on its own anchor
    (nothing to place it away from), `_MIN_RADIUS_PX + _RADIUS_SPREAD_PX`
    (the scale's own far edge) when every real distance in the scene
    happens to be identical (`hi_km <= lo_km`, nothing to spread across)."""
    if not distance_km or distance_km <= 0:
        return 0.0
    if hi_km <= lo_km:
        return _MIN_RADIUS_PX + _RADIUS_SPREAD_PX
    return _log_scale(distance_km, lo_km, hi_km, _MIN_RADIUS_PX, _MIN_RADIUS_PX + _RADIUS_SPREAD_PX)


def _orbit_radius_km(planet):
    """A planet's distance from its anchor in 3D, which is its orbit's
    radius. Not the top-down `hypot(x, y)`: on an inclined orbit that is
    shorter, and drew a planet just outside a belt (whose edges are real
    radii) with its orbit inside the belt's ring."""
    return math.hypot(planet.get("position_x_km") or 0.0, planet.get("position_y_km") or 0.0,
                      planet.get("position_z_km") or 0.0) or planet.get("distance_km") or 0.0


def _polar_to_px(anchor_x_px, anchor_y_px, radius_px, x_km, y_km):
    """
    Places a body at `radius_px` from `(anchor_x_px, anchor_y_px)`, in its
    *real* direction (`atan2(y_km, x_km)`) -- the one place this module
    turns a real position into a screen point. `+y` is "up" in the
    generator's own convention; SVG's own `y` grows downward, so the sign
    flips here once, same as `starmap.py`'s identical convention one scale
    level up.
    """
    if radius_px <= 0 or (not x_km and not y_km):
        return anchor_x_px, anchor_y_px
    theta = math.atan2(y_km, x_km)
    return anchor_x_px + radius_px * math.cos(theta), anchor_y_px - radius_px * math.sin(theta)


def _relax_markers(markers, min_gap):
    """
    Nudges apart any two markers (each a dict with `cx`/`cy`/`r`, mutated
    in place) that ended up closer than `r_a + r_b + min_gap` after real
    angle/distance placement -- the standard pairwise-repulsion micro-
    adjustment (move each of a colliding pair half the overlap apart,
    along the line between them), repeated a fixed number of times so a
    tightly-packed run settles into a stable, minimally-displaced, non-
    overlapping layout instead of one collision cascading arbitrarily far.
    Real position is the primary layout signal; this only ever moves a
    marker as far as legibility actually requires, unlike the old fixed
    schematic map's rank-based spacing (which never had real angles to
    preserve in the first place).

    A marker with `fixed: True` (a star, already relaxed against its own
    companion in an earlier pass -- see `_render_system_scene`) still
    repels others but never moves itself: planets/moons are anchored on a
    star's own *final* drawn position, so letting a later pass keep
    nudging that star around here would silently pull its own orbit rings
    out from under it.

    Args:
        markers (list[dict]): Each with `cx`, `cy`, `r` (pixels), and
            optionally `fixed` (bool, default False) -- updated in place.
        min_gap (float): Minimum clearance, beyond simple non-overlap,
            between any two markers' own edges.
    """
    for _ in range(_RELAX_ITERATIONS):
        moved = False
        for i in range(len(markers)):
            for j in range(i + 1, len(markers)):
                a, b = markers[i], markers[j]
                dx = b["cx"] - a["cx"]
                dy = b["cy"] - a["cy"]
                dist = math.hypot(dx, dy)
                min_dist = a["r"] + b["r"] + min_gap
                if dist >= min_dist:
                    continue
                if dist < 1e-6:
                    dx, dy, dist = 1.0, 0.0, 1.0
                ux, uy = dx / dist, dy / dist
                a_fixed, b_fixed = a.get("fixed", False), b.get("fixed", False)
                if a_fixed and b_fixed:
                    continue  # both pinned -- nothing this pass can do
                moved = True
                overlap = min_dist - dist
                if a_fixed:
                    b["cx"] += ux * overlap
                    b["cy"] += uy * overlap
                elif b_fixed:
                    a["cx"] -= ux * overlap
                    a["cy"] -= uy * overlap
                else:
                    a["cx"] -= ux * overlap / 2.0
                    a["cy"] -= uy * overlap / 2.0
                    b["cx"] += ux * overlap / 2.0
                    b["cy"] += uy * overlap / 2.0
        if not moved:
            break


_LABEL_CHAR_WIDTH_PX = 8.5
_LABEL_MIN_HALFWIDTH_PX = 20.0
_LABEL_HALF_HEIGHT_PX = 9.0
_LABEL_GAP_PX = 4.0
"""The numbers a name label's box is worked out from, px: the width a character is taken to have and the least half width of
a label (`_label_half_width_px`), half the height of a line of text, and the gap between a marker's edge and its label."""

# Tried in this order for every body -- "below"/"above" first (the
# original two, cheapest to read since they sit on the marker's own
# vertical axis), then the two horizontal sides, before finally trying
# "below"/"above" again at _LABEL_PUSH_GAP_PX clearance (a second, further-
# out tier in the same two directions, rather than new directions or a
# multiplied gap in all four): a "below" rect pushed out by at least one
# full label-height clears any earlier "below" rect regardless of either
# label's own text width (their x-ranges never have to be compared at all
# once their y-ranges are made disjoint by construction), which a
# multiplied-gap push in "right"/"left" can't promise the same way (there,
# the two rects' clearance instead depends on the OTHER label's own width,
# which isn't known when placing this one). A body whose label still
# collides in all 6 tries (an extremely dense cluster) is the only
# remaining case that drops its label entirely -- rare enough now that
# it's a last resort, not the common outcome the old 2-direction version
# made it.
_LABEL_DIRECTIONS = ("below", "above", "right", "left")
_LABEL_PUSH_DIRECTIONS = ("below", "above")
_LABEL_PUSH_GAP_PX = _LABEL_GAP_PX + _LABEL_HALF_HEIGHT_PX * 2 + 2.0

# A label never runs off the fixed viewBox (MAP.50): a "below"/"above"
# label crossing a side edge slides sideways back inside, a "right"/"left"
# one crossing the top or bottom slides up or down, and a candidate that
# would cross an edge it can't slide along (a "right" label at the right
# edge) isn't used.
_LABEL_EDGE_MARGIN_PX = 3.0

# A scene's drawn area, `(lo, hi)` on both axes: the fixed 700 px frame
# unless MAP.88's fit (`_fit_bounds`) widened the viewBox around the center
# so that everything drawn stays inside it.
_DEFAULT_BOUNDS = (0.0, _VIEW_SIZE_PX)


def _slide_into_view(lo, hi, bounds=_DEFAULT_BOUNDS):
    """How far to move the span `[lo, hi]` to sit inside `bounds` (less
    `_LABEL_EDGE_MARGIN_PX`), 0.0 when it already does."""
    if lo < bounds[0] + _LABEL_EDGE_MARGIN_PX:
        return bounds[0] + _LABEL_EDGE_MARGIN_PX - lo
    if hi > bounds[1] - _LABEL_EDGE_MARGIN_PX:
        return bounds[1] - _LABEL_EDGE_MARGIN_PX - hi
    return 0.0


def _edge_anchor(dx, bounds=_DEFAULT_BOUNDS):
    """`(x, text_anchor)` pinning a label slid by `dx` against the side
    edge it was slid away from."""
    if dx > 0:
        return bounds[0] + _LABEL_EDGE_MARGIN_PX, "start"
    return bounds[1] - _LABEL_EDGE_MARGIN_PX, "end"


def _fit_label_rect(rect, direction, bounds=_DEFAULT_BOUNDS):
    """`(rect, dx, dy)` with `rect` slid back inside the viewBox along the
    label's own line, or `None` when it crosses an edge across that line."""
    x1, y1, x2, y2 = rect
    if direction in ("below", "above"):
        dx, dy = _slide_into_view(x1, x2, bounds), 0.0
        if _slide_into_view(y1, y2, bounds):
            return None
    else:
        dx, dy = 0.0, _slide_into_view(y1, y2, bounds)
        if _slide_into_view(x1, x2, bounds):
            return None
    return (x1 + dx, y1 + dy, x2 + dx, y2 + dy), dx, dy


# MAP.88: nothing drawn runs past the frame. Once a scene's markers,
# orbits, belts and facilities are placed, `_fit_bounds` widens the square
# viewBox evenly around the center until every one of them (and each
# star's name below it) sits inside with `_FIT_MARGIN_PX` to spare, which
# shrinks the whole scene on screen; planet and moon names are then placed
# inside those bounds. A scene that already fits keeps the 700 px frame.
_FIT_MARGIN_PX = 6.0
_STAR_LABEL_DROP_PX = 20.0  # the star name's baseline (r + 15) plus its descenders
_HALO_EXTRA_PX = 9.0
_RING_REACH = 1.7  # a gas giant's ring ellipse, `rx` = 1.7 r


def _circle_box(cx, cy, r):
    """The `(x1, y1, x2, y2)` box of a circle."""
    return (cx - r, cy - r, cx + r, cy + r)


def _body_box(cx, cy, r_px, body_type=None, is_self=False):
    """Everything `_body_marker_svg` draws for a planet or moon but its
    name: the circle, a gas giant's ring, a moon scene's halo."""
    reach = r_px * _RING_REACH if body_type == "g" else r_px
    if is_self:
        reach = max(reach, r_px + _HALO_EXTRA_PX)
    return _circle_box(cx, cy, reach)


def _star_box(cx, cy, r_px):
    """A star marker and the name `_star_marker_svg` writes under it
    (sideways, that name slides back inside like any label)."""
    return (cx - r_px, cy - r_px, cx + r_px, cy + r_px + _STAR_LABEL_DROP_PX)


def _fit_bounds(boxes):
    """The square `(lo, hi)` around `_CENTER_PX` that holds every
    `(x1, y1, x2, y2)` in `boxes` with `_FIT_MARGIN_PX` to spare, and
    never less than the fixed frame."""
    half = _CENTER_PX
    for x1, y1, x2, y2 in boxes:
        half = max(half, _CENTER_PX - x1 + _FIT_MARGIN_PX, x2 - _CENTER_PX + _FIT_MARGIN_PX,
                   _CENTER_PX - y1 + _FIT_MARGIN_PX, y2 - _CENTER_PX + _FIT_MARGIN_PX)
    return (_CENTER_PX - half, _CENTER_PX + half)


def _label_half_width_px(text):
    """A cheap stand-in for actually measuring `text` at `.sysmap-label`'s
    font size (not available server-side, since this is a static SVG) --
    just enough to decide whether two labels would collide, not to lay out
    precisely."""
    return max(_LABEL_MIN_HALFWIDTH_PX, len(text or "") * _LABEL_CHAR_WIDTH_PX / 2)


def _rects_overlap(a, b):
    """Whether two `(x1, y1, x2, y2)` boxes overlap; two that only touch do not."""
    ax1, ay1, ax2, ay2 = a
    bx1, by1, bx2, by2 = b
    return ax1 < bx2 and ax2 > bx1 and ay1 < by2 and ay2 > by1


def _star_label_rect(cx, cy, r_px, name, bounds=_DEFAULT_BOUNDS):
    """The bounding box `_star_marker_svg` always draws a star's own name
    label in -- unconditionally below the marker, never collision-checked
    the way a planet/moon's own label is (`_label_sides_2d`) since a scene
    only ever has one or two of these. Exposed so a *planet's* label can
    still be kept out of it via `_label_sides_2d`'s `seed_rects` (see
    `_render_wide_binary_scenes`'s companion marker, which sits close
    enough to some of the primary's own far-out planets to otherwise
    collide with one)."""
    half_w = _label_half_width_px(name)
    top = cy + r_px + _LABEL_GAP_PX
    dx = _slide_into_view(cx - half_w, cx + half_w, bounds)
    return (cx - half_w + dx, top, cx + half_w + dx, top + _LABEL_HALF_HEIGHT_PX * 2)


def _label_candidate_rect(cx, cy, marker_r, half_w, direction, gap):
    """One candidate placement's bounding box for `direction` (one of
    `_LABEL_DIRECTIONS`), at `gap` clearance from the marker's own edge."""
    if direction == "below":
        top = cy + marker_r + gap
        return (cx - half_w, top, cx + half_w, top + _LABEL_HALF_HEIGHT_PX * 2)
    if direction == "above":
        bottom = cy - marker_r - gap
        return (cx - half_w, bottom - _LABEL_HALF_HEIGHT_PX * 2, cx + half_w, bottom)
    if direction == "right":
        left = cx + marker_r + gap
        return (left, cy - _LABEL_HALF_HEIGHT_PX, left + half_w * 2, cy + _LABEL_HALF_HEIGHT_PX)
    # "left"
    right = cx - marker_r - gap
    return (right - half_w * 2, cy - _LABEL_HALF_HEIGHT_PX, right, cy + _LABEL_HALF_HEIGHT_PX)


# The server's placement is the no-script layout; widths are estimated
# (_label_half_width_px), so static/systemmap.js's layoutLabels measures
# the real text once a scene is shown and nudges or hides any label that
# still overlaps.
def _label_sides_2d(entries, seed_rects=None, bounds=_DEFAULT_BOUNDS):
    """
    Given `[(cx, cy, marker_r, name), ...]`, returns one
    `{"direction", "rect", "pushed"}` dict (or `None` to skip drawing
    that label entirely) per entry: where that body's name label should
    be drawn. Unlike the old fixed schematic map's `_label_sides` (which
    only ever had to de-collide labels along one shared horizontal band,
    since every marker sat on the same line), markers here can be
    anywhere in the plane, so this checks each candidate label's own
    bounding box against every *other* label already placed, in true 2D,
    rather than assuming any shared axis.

    Tries all four cardinal directions (`_LABEL_DIRECTIONS`) at the normal
    gap first, then "below"/"above" again at `_LABEL_PUSH_GAP_PX` clearance
    before giving up -- a "pushed" placement is far enough from its own
    marker that `_body_marker_svg` draws a thin leader line connecting
    them, so a repositioned label still visibly belongs to its body. Only
    a body whose label collides in all 6 tries (an extremely dense
    cluster) drops its label entirely -- that body's name, and everything
    else about it, is still one click away in the info panel.

    Args:
        entries (list[tuple]): `(cx, cy, marker_r, name)`, in the order
            markers should be given placement priority (earlier entries
            never yield to a later one).
        seed_rects (list[tuple], optional): Extra already-occupied label
            rects (e.g. `_star_label_rect`'s) no candidate here may
            collide with, even though they belong to no entry in this
            call.
        bounds (tuple, optional): The scene's `(lo, hi)` drawn area
            (`_fit_bounds`) every label must stay inside.

    Returns:
        list[dict or None]: One entry per input, in the same order. Each
            dict has `direction` (one of `_LABEL_DIRECTIONS`), `rect` (the
            accepted bounding box), `pushed` (bool, whether this used
            the further-out "below"/"above" tier and so needs a leader
            line), and `shift` (`(dx, dy)`, how far the label slid to stay
            inside the view, see `_fit_label_rect`).
    """
    accepted_rects = list(seed_rects or [])
    placements = []
    for cx, cy, marker_r, name in entries:
        half_w = _label_half_width_px(name)
        chosen = None
        for pushed, gap, directions in (
            (False, _LABEL_GAP_PX, _LABEL_DIRECTIONS),
            (True, _LABEL_PUSH_GAP_PX, _LABEL_PUSH_DIRECTIONS),
        ):
            for direction in directions:
                fitted = _fit_label_rect(_label_candidate_rect(cx, cy, marker_r, half_w, direction, gap), direction, bounds)
                if fitted is None:
                    continue
                rect, dx, dy = fitted
                if not any(_rects_overlap(rect, other) for other in accepted_rects):
                    chosen = {"direction": direction, "rect": rect, "pushed": pushed, "shift": (dx, dy)}
                    break
            if chosen:
                break
        if chosen:
            accepted_rects.append(chosen["rect"])
        placements.append(chosen)
    return placements


def _data_attrs(attrs):
    """`attrs` as ` data-<key>="<value>"` attributes, each value escaped; a key whose value is `None` is left out."""
    return "".join(f' data-{key}="{esc(value)}"' for key, value in attrs.items() if value is not None)


_LIFE_BADGE_FILL = "#3ecf6e"
_LIFE_BADGE_STROKE = "#1c7a3e"
"""str: The fill and the rim of the small green "Supports life" badge on a marker (`_body_marker_svg`)."""


def _label_position(cx, cy, r_px, direction, gap):
    """The `(x, y, text_anchor)` a `.sysmap-label` `<text>` should render
    at for `direction`/`gap` (see `_label_candidate_rect`, which this
    mirrors so the rendered text actually lands inside the rect that was
    reserved for it during collision checking). "below"/"above" keep this
    module's original hand-tuned baseline offsets (10/-4 past the rect's
    own near edge) at the default gap; "right"/"left" are new."""
    if direction == "below":
        return cx, cy + r_px + gap + 10, "middle"
    if direction == "above":
        return cx, cy - r_px - gap - 4, "middle"
    if direction == "right":
        return cx + r_px + gap, cy + 4, "start"
    # "left"
    return cx - r_px - gap, cy + 4, "end"


def _leader_line_svg(cx, cy, r_px, direction, gap):
    """A short stub `<line>` from the marker's own edge to just short of
    where its label begins -- drawn whenever a label isn't in its default,
    immediately-adjacent "below" spot (see `_body_marker_svg`), so a label
    `_label_sides_2d` had to reposition to avoid a collision still reads as
    visually connected to its own body rather than looking like a stray,
    unrelated label floating nearby."""
    if direction == "below":
        x1, y1, x2, y2 = cx, cy + r_px, cx, cy + r_px + gap
    elif direction == "above":
        x1, y1, x2, y2 = cx, cy - r_px, cx, cy - r_px - gap
    elif direction == "right":
        x1, y1, x2, y2 = cx + r_px, cy, cx + r_px + gap, cy
    else:  # "left"
        x1, y1, x2, y2 = cx - r_px, cy, cx - r_px - gap, cy
    return f'<line class="sysmap-label-leader" x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}"></line>'


def _planet_marker_attrs(row):
    """A planet marker's attributes: a scene target for a planet with moons, or (GEN.1086) with only irregular moons."""
    return _planet_attrs(row, kind="planet", scene_target=moon_scene_target(row))


def _body_marker_svgs(markers, placements, css_class, attrs_of, bounds):
    """The marker SVG of each of `markers` (`cx`, `cy`, `r`, `row`) with its label where `placements` (one per marker, `None` for
    a label left out) puts it; `attrs_of(row)` gives the marker's attributes."""
    out = []
    for marker, placement in zip(markers, placements):
        row = marker["row"]
        out.append(_body_marker_svg(
            marker["cx"], marker["cy"], marker["r"], row["planet_class"], row["body_type"], row["name"],
            css_class, attrs_of(row),
            label_direction=(placement["direction"] if placement else "below"),
            label_pushed=bool(placement and placement["pushed"]),
            label_shift=(placement["shift"] if placement else (0.0, 0.0)),
            show_label=(placement is not None),
            has_life=bool(row.get("life_stage")),
            bounds=bounds,
        ))
    return out


def _body_marker_svg(cx, cy, r_px, planet_class, body_type, label_text, extra_class, attrs, is_self=False,
                      label_direction="below", label_pushed=False, show_label=True, has_life=False,
                      label_shift=(0.0, 0.0), bounds=_DEFAULT_BOUNDS):
    """
    Builds one clickable `<g>` for a planet or moon: a filled/stroked
    circle colored by `planet_class` (see `_CLASS_COLORS`), the class
    letter centered inside it once the circle is big enough to hold text
    legibly, a small tilted ring behind gas giants (`body_type == "g"`)
    for an at-a-glance silhouette cue beyond just color, a small green
    "supports life" badge at the marker's own edge when `has_life` is set
    (`planets`/`moons`.`life_stage` is non-NULL), and (when
    `show_label` is set) a name label at `label_direction` (one of
    `_LABEL_DIRECTIONS` -- "below", this function's own default, needs no
    further reasoning; any other value, or `label_pushed` being set,
    means `_label_sides_2d` had to move this label to avoid colliding with
    a neighbor, so a short leader line is drawn connecting it back to this
    marker). `show_label` alone going False (also from `_label_sides_2d`,
    when no direction at any distance could clear a tight enough cluster)
    only drops the visible text, not the body's name from `aria-label` --
    it's still reachable, just via a click on the marker rather than a
    glance at the diagram. `is_self` marks the one body a moon-scene is
    *about* (the planet drilled into, now standing in for the scene's own
    origin) -- drawn with a soft halo and picked out by
    `static/systemmap.js` as the default info-panel content when that
    scene opens, via its `data-self="true"` marker.
    """
    fill = class_color(planet_class)
    stroke = _darken_hex(fill, 0.22)
    text_color = _text_color_for(fill)

    parts = []
    if is_self:
        parts.append(f'<circle class="sysmap-halo" cx="{cx:.1f}" cy="{cy:.1f}" r="{r_px + 9:.1f}" fill="{fill}"></circle>')
    if body_type == "g":
        parts.append(
            f'<ellipse class="sysmap-ring" cx="{cx:.1f}" cy="{cy:.1f}" rx="{r_px * 1.7:.1f}" ry="{r_px * 0.5:.1f}" '
            f'transform="rotate(-20 {cx:.1f} {cy:.1f})"></ellipse>'
        )
    parts.append(
        f'<circle class="sysmap-body-fill" cx="{cx:.1f}" cy="{cy:.1f}" r="{r_px:.1f}" '
        f'fill="{fill}" stroke="{stroke}"></circle>'
    )
    if planet_class and r_px >= 8:
        parts.append(
            f'<text class="sysmap-classletter" x="{cx:.1f}" y="{cy:.1f}" fill="{text_color}" '
            f'text-anchor="middle" dominant-baseline="central">{esc(planet_class.upper())}</text>'
        )
    if has_life:
        badge_r = max(2.5, r_px * 0.32)
        badge_x = cx + r_px * 0.72
        badge_y = cy - r_px * 0.72
        parts.append(
            f'<circle class="sysmap-life-badge" cx="{badge_x:.1f}" cy="{badge_y:.1f}" r="{badge_r:.1f}" '
            f'fill="{_LIFE_BADGE_FILL}" stroke="{_LIFE_BADGE_STROKE}"><title>Supports life</title></circle>'
        )
    if label_text and show_label:
        gap = _LABEL_PUSH_GAP_PX if label_pushed else _LABEL_GAP_PX
        # "below"/"above" at the normal gap need no leader -- immediately
        # adjacent, above/below is the obvious default reading, exactly
        # like this map's original (pre-collision-avoidance) behavior.
        # "right"/"left" get one even at the normal gap, since a label
        # floating to a marker's side isn't as self-evidently "this
        # marker's own name" without one; the further-out pushed tier
        # (below/above only -- see _LABEL_PUSH_DIRECTIONS) always does too.
        needs_leader = label_pushed or label_direction in ("right", "left")
        if needs_leader:
            parts.append(_leader_line_svg(cx, cy, r_px, label_direction, gap))
        label_x, label_y, anchor = _label_position(cx, cy, r_px, label_direction, gap)
        label_y += label_shift[1]
        if label_shift[0]:
            # Slid off a side edge: pin the text to that edge, so the real
            # (unestimated) width still sits right against it.
            label_x, anchor = _edge_anchor(label_shift[0], bounds)
        parts.append(
            f'<text class="sysmap-label" x="{label_x:.1f}" y="{label_y:.1f}" text-anchor="{anchor}">{esc(label_text)}</text>'
        )

    self_attr = ' data-self="true"' if is_self else ""
    return (
        f'<g class="sysmap-body {extra_class}" tabindex="0" role="button"{self_attr}{_data_attrs(attrs)} '
        f'aria-label="{esc(label_text or "body")}">{"".join(parts)}</g>'
    )


def _star_marker_svg(cx, cy, r_px, star, attrs, bounds=_DEFAULT_BOUNDS):
    """One star's clickable `<g>`: a circle in the star's color (`star_color`) with its name under it, the name slid back
    inside `bounds` where it would cross a side edge. `attrs` are its `data-*` attributes (`_star_attrs`); its look record
    (`bodylook.star_look`) is added to them as `data-look`."""
    fill, stroke = star_color(star["star_type"], star["temperature_k"], star["luminosity_w"])
    name = attrs.get("name", "star")
    # Handed to the client as `data-look` like a planet's (see `_planet_attrs`) so `static/systemmap.js`'s
    # sphere renderer paints the star from the record without duplicating `star_color`'s logic in JS.
    star_attrs = dict(attrs)
    star_attrs["look"] = look_json(star_look(star))
    half_w = _label_half_width_px(name)
    label_x, anchor = cx, "middle"
    shift = _slide_into_view(cx - half_w, cx + half_w, bounds)
    if shift:
        label_x, anchor = _edge_anchor(shift, bounds)
    return (
        f'<g class="sysmap-body sysmap-star" tabindex="0" role="button"{_data_attrs(star_attrs)} '
        f'aria-label="{esc(name)}">'
        f'<circle class="sysmap-body-fill" cx="{cx:.1f}" cy="{cy:.1f}" r="{r_px:.1f}" '
        f'fill="{fill}" stroke="{stroke}"></circle>'
        f'<text class="sysmap-label sysmap-star-label" x="{label_x:.1f}" y="{cy + r_px + 15:.1f}" '
        f'text-anchor="{anchor}">{esc(name)}</text>'
        "</g>"
    )


def _life_class_text(planet):
    """The side panel's line for the life class that lives on a body (`"Class 1a"`), `None` for none (and for a class it suits but has no life stage for yet)."""
    class_id = planet.get("life_class_id")
    return None if class_id is None else f"Class {class_id}"


def _atmosphere_text(planet):
    """The info panel's atmosphere line: the stored `atmosphere` text, or "None (airless)" when the row has none or stores
    the word "None"."""
    atmosphere = planet.get("atmosphere")
    return atmosphere if atmosphere and atmosphere != "None" else "None (airless)"


def _pressure_text(planet, has_atmosphere):
    """MAP.117: the side panel's surface pressure, "0 kPa" for an airless
    body (as the habitability text says it), left out when the row has no value."""
    if not has_atmosphere:
        return "0 kPa"
    pressure_pa = planet.get("atmospheric_pressure_pa")
    return None if pressure_pa is None else to_plain_text(format_pressure_pa(pressure_pa))


def _planet_attrs(planet, kind="planet", parent_name=None, scene_target=None):
    """
    The `data-*` attributes of a planet's or a moon's marker (`_data_attrs`): what the info panel shows, already formatted,
    the look record its sphere is painted from, and the raw numbers the page scripts work with (`xkm`, `ykm`, `radiuskm`,
    `masskg`, `vxkms`, `vykms`).

    Args:
        planet (dict): The `planets` or `moons` row.
        kind (str): `"planet"` or `"moon"`.
        parent_name (str, optional): For a moon, the name of its planet (`parent`).
        scene_target (str, optional): The scene a click on the marker opens (`scene`); with it goes `moons`, the count of
            the body's moons.
    """
    atmosphere = planet.get("atmosphere")
    has_atmosphere = bool(atmosphere) and atmosphere != "None"
    surface_temp_k = planet.get("surface_temperature_k")
    look = planet_look(planet, kind)
    attrs = {
        "kind": kind,
        "id": planet["id"],
        "name": planet["name"],
        "class": (planet["planet_class"] or "").upper(),
        "classdesc": _class_description(planet["planet_class"], planet.get("_is_moon", False)),
        # MAP.271: one look record (`bodylook.planet_look`) with everything the page's painter needs, in place of the
        # separate colour, atmosphere flag and temperature the page used to parse.
        "look": look_json(look),
        "looknote": look_note(look),
        "bodytype": "Gas Giant" if planet["body_type"] == "g" else "Terrestrial",
        # MAP.92: the side panel's radius and mass, formatted here like
        # every other field.
        "radius": to_plain_text(format_body_radius(planet.get("radius_km"))),
        "mass": to_plain_text(format_mass(planet.get("mass_kg"))),
        "zone": _ZONE_LABELS.get(planet["zone"], ""),
        "distance": to_plain_text(format_body_distance(planet["distance_km"])),
        "period": format_period(planet["period_years"]),
        "gravity": format_gravity_g_short(planet["gravity_g"]) if planet["gravity_g"] is not None else "",
        "life": _life_class_text(planet),
        "atmosphere": _atmosphere_text(planet),
        "composition": planet.get("composition"),
        "surfacetemp": format_temperature_k(surface_temp_k) if surface_temp_k is not None else None,
        "surfacepressure": _pressure_text(planet, has_atmosphere),
        "pressurelabel": planet_type.pressure_label(planet.get("planet_type")),      # UX.297: a body with no ground shows its reference-level pressure under that name
        # Raw, real (not log-scaled, not pixel) coordinates -- relative to
        # this body's own anchor (the star it orbits, or the planet it
        # moons), same units `_star_scene_svg`/`_render_system_scene`
        # themselves compute `cx`/`cy` from. `static/systemmap.js`'s own
        # "measure distance" feature reads these directly rather than
        # trying to reconstruct a real km distance from two markers'
        # drawn pixel positions, which the shared log radial scale
        # (`_radial_px`) makes lossy for that purpose -- real angle is
        # preserved, but real *distance* isn't recoverable from pixels
        # alone. `radiuskm` (this body's own physical size) is included
        # too so the same feature can treat it as a "can't route through
        # this body" obstacle when it's the scene's own center (a moon
        # scene's `data-self="true"` planet) -- unused, harmless, for
        # every other body.
        "xkm": planet.get("position_x_km") or 0.0,
        "ykm": planet.get("position_y_km") or 0.0,
        "radiuskm": planet.get("radius_km"),
        # MAP.169: the raw mass (kg) and the motion in the plane (km/s), which the Gravity layer reads (`static/systemgravity.js`).
        "masskg": planet.get("mass_kg"),
        "vxkms": planet.get("velocity_x_kms"), "vykms": planet.get("velocity_y_kms"),
        "note": planet.get("_position_note"),
    }
    if parent_name is not None:
        attrs["parent"] = parent_name
    if scene_target is not None:
        attrs["scene"] = scene_target
        attrs["moons"] = len(planet.get("moons") or [])
    return attrs


def _belt_band(belt, lo_km, hi_km, orbit_radii_px=()):
    """
    The drawn ring for `belt`: `(center_px, width_px)`.

    Its inner and outer edges are the belt's own `lower_limit_km` and
    `upper_limit_km` through `_radial_px`, the scale every orbit uses (a
    belt's `distance_km` is its inner edge, not its middle, so centering
    the ring on it drew half the ring inside the belt). A ring thinner than
    `_BELT_MIN_BAND_PX` is widened about its middle, but each edge stops
    `_BELT_ORBIT_GAP_PX` short of the nearest orbit in `orbit_radii_px`
    (the drawn orbit radii around the same anchor) that lies outside it.
    """
    inner = _radial_px(belt["lower_limit_km"] or belt["distance_km"], lo_km, hi_km)
    outer = _radial_px(belt["upper_limit_km"] or belt["distance_km"], lo_km, hi_km)
    inner, outer = min(inner, outer), max(inner, outer)
    if outer - inner < _BELT_MIN_BAND_PX:
        middle = (inner + outer) / 2
        inner_limit = max((r + _BELT_ORBIT_GAP_PX for r in orbit_radii_px if r < inner), default=0.0)
        outer_limit = min((r - _BELT_ORBIT_GAP_PX for r in orbit_radii_px if r > outer), default=math.inf)
        inner = max(min(inner, middle - _BELT_MIN_BAND_PX / 2), min(inner, inner_limit))
        outer = min(max(outer, middle + _BELT_MIN_BAND_PX / 2), max(outer, outer_limit))
    return (inner + outer) / 2, outer - inner


def _belt_ring_svg(cx, cy, radius_px, band_px, belt):
    """A belt is a *range* of orbit radii, drawn as a full ring (a plain
    stroked circle, `stroke-width` = its own radial spread) around its own
    anchor -- every angle at roughly this distance, the natural true-
    position shape, unlike the old schematic map's one-directional shaded
    band (which only ever made sense when every body was forced due-east
    of its star to begin with)."""
    attrs = {
        "kind": "belt",
        "id": belt["id"],
        "name": "Asteroid Belt",
        "density": belt["density"].capitalize(),
        "distance": f'{format_distance_km(belt["lower_limit_km"])} - {format_distance_km(belt["upper_limit_km"])}',
        "composition": belt["composition_summary"],
    }
    label = f'Asteroid belt ({belt["density"]})'
    return (
        f'<circle class="sysmap-belt" tabindex="0" role="button"{_data_attrs(attrs)} '
        f'aria-label="{esc(label)}" cx="{cx:.1f}" cy="{cy:.1f}" r="{radius_px:.1f}" '
        f'stroke-width="{band_px:.1f}"></circle>'
    )


_TROJAN_MIN_HALF_ARC_DEG = 3.0
"""float: The least half-width, degrees, a trojan region's arc is drawn with, so a region of tightly librating bodies still shows."""

_TROJAN_ARC_STEPS = 12
"""int: The segments of a trojan region's drawn arc."""


def _now_unix_s():
    """The clock the libration overlay reads (a function so a test can set it)."""
    return time.time()


def _rotated(x_km, y_km, degrees):
    """`(x_km, y_km)` turned `degrees` about the anchor, counter-clockwise in the generator's own convention."""
    angle = math.radians(degrees)
    return x_km * math.cos(angle) - y_km * math.sin(angle), x_km * math.sin(angle) + y_km * math.cos(angle)


def _trojan_region_svg(region, planets, star_of, anchor_of, lo, hi):
    """
    The marker of a giant's trojan region (GEN.1150 slice 2, MAP.354): an arc on the giant's own orbit, as wide as the libration of the region's bodies, centered where the region is now (the giant's
    direction turned by `trojan_overlay.offset_deg`: `+-60` degrees plus the libration at this moment), and a small diamond at its center with the label `<giant>-L4` (`trojans.point_label`).
    `star_of(star_id)` gives the giant's star row and `anchor_of(star_id)` the scene point that star is drawn at. Empty for a region whose giant is not among `planets` or has no place yet.
    """
    host = next((planet for planet in planets if planet.get("id") == region.get("parent_id")), None)
    if host is None:
        return ""
    x_km, y_km = host.get("position_x_km") or 0.0, host.get("position_y_km") or 0.0
    if not x_km and not y_km:
        return ""
    r_px = _radial_px(_orbit_radius_km(host), lo, hi)
    ax_px, ay_px = anchor_of(host.get("star_id"))
    mu = trojan_overlay.mass_parameter(host.get("mass_kg"), star_of(host.get("star_id")).get("mass_kg"))
    center = trojan_overlay.offset_deg(region["lagrange_point"], region.get("libration_amplitude_deg"), region.get("libration_phase_deg"), _now_unix_s(), host.get("period_years"), mu)
    half = max(region.get("libration_amplitude_deg") or 0.0, _TROJAN_MIN_HALF_ARC_DEG)
    points = []
    for step in range(_TROJAN_ARC_STEPS + 1):
        rx, ry = _rotated(x_km, y_km, center - half + 2.0 * half * step / _TROJAN_ARC_STEPS)
        px, py = _polar_to_px(ax_px, ay_px, r_px, rx, ry)
        points.append(f"{px:.1f},{py:.1f}")
    cx, cy = _polar_to_px(ax_px, ay_px, r_px, *_rotated(x_km, y_km, center))
    name = trojans.point_label(host.get("name") or "", region["lagrange_point"])
    attrs = {
        "kind": "belt", "id": region["id"], "name": name, "density": (region.get("density") or "").capitalize(),
        "distance": format_distance_km(region["distance_km"]), "composition": region.get("composition_summary") or "",
    }
    arc = f'<polyline class="sysmap-trojan-arc" points="{" ".join(points)}"></polyline>'
    icon = (f'<g class="sysmap-trojan" tabindex="0" role="button"{_data_attrs(attrs)} aria-label="{esc(name)} (trojan region)">'
            f'<polygon class="sysmap-trojan-icon" points="{cx:.1f},{cy - 5:.1f} {cx + 5:.1f},{cy:.1f} {cx:.1f},{cy + 5:.1f} {cx - 5:.1f},{cy:.1f}"></polygon>'
            f'<text class="sysmap-trojan-label" x="{cx + 8:.1f}" y="{cy + 4:.1f}">{esc(name)}</text></g>')
    return arc + icon


# --- Facilities (schema v42) -------------------------------------------------
#
# A facility is a small diamond at its host: an orbital one on a dashed
# orbit around its star (on the scene's own log scale) or just outside its
# planet's or moon's marker (a facility's orbit is far too small to show on
# the system's scale, so it hugs its host the way the host's real orbit
# would look from that far out), a terrestrial one on its world's rim, and
# a belt one on the belt's ring. Its angle is its stored `orbit_phase_deg`;
# a facility with none gets a fixed angle from its id. Clicking one fills
# the info panel from its `data-*` attributes like any other marker; it is
# not a `.sysmap-body`, so it gets no 3D sphere and isn't measurable.

_FACILITY_HALF_PX = 4.5
_FACILITY_HOST_GAP_PX = 6.0
"""float: Half the width of a facility's diamond, and the least distance outside its host's marker an orbital facility's ring
is drawn at, px."""


def _facility_angle_deg(facility):
    """A facility's angle round its host, degrees: its stored `orbit_phase_deg`, or without one a fixed angle worked out from its id."""
    phase = facility.get("orbit_phase_deg")
    return phase if phase is not None else (int(str(facility["id"]).replace("-", ""), 16) % 4096 * 137.5) % 360.0


def _facility_point(anchor_x_px, anchor_y_px, radius_px, facility):
    """The point `radius_px` from the anchor at the facility's angle (`_facility_angle_deg`), +y up the page."""
    theta = math.radians(_facility_angle_deg(facility))
    return anchor_x_px + radius_px * math.cos(theta), anchor_y_px - radius_px * math.sin(theta)


def _facility_marker_svg(cx, cy, facility):
    """One facility's clickable diamond."""
    kind_label = facility["kind"].replace("-", " ").capitalize()
    orbital = facility.get("orbit_distance_km") is not None
    attrs = {
        "kind": "facility",
        "name": facility["name"],
        "facilitykind": kind_label,
        "host": facility.get("host_name") or facility["host_type"].replace("_", " ").capitalize(),
        "placement": {"terrestrial": "On the surface", "orbital": "In orbit", "asteroid": "Among the asteroids"}
        .get(facility["placement"], facility["placement"]),
        "distance": format_distance_km(facility["orbit_distance_km"]) if orbital else None,
        "period": format_period(facility["orbit_period_years"])
        if orbital and facility.get("orbit_period_years") is not None else None,
        "speed": format_speed_kms(facility["orbital_speed_kms"])
        if orbital and facility.get("orbital_speed_kms") is not None else None,
    }
    h = _FACILITY_HALF_PX
    points = f"{cx:.1f},{cy - h:.1f} {cx + h:.1f},{cy:.1f} {cx:.1f},{cy + h:.1f} {cx - h:.1f},{cy:.1f}"
    label = f'{facility["name"]} ({kind_label})'
    return (
        f'<g class="sysmap-facility sysmap-facility-{esc(facility["kind"])}" tabindex="0" role="button"'
        f'{_data_attrs(attrs)} aria-label="{esc(label)}">'
        f'<polygon points="{points}"></polygon><title>{esc(label)}</title></g>'
    )


def _facility_orbit_svg(cx, cy, radius_px):
    """The ring an orbital facility is drawn on (`.sysmap-facility-orbit`)."""
    return (f'<circle class="sysmap-facility-orbit" cx="{cx:.1f}" cy="{cy:.1f}" '
            f'r="{radius_px:.1f}"></circle>')


def _facilities_svg(facilities, hosts, scale):
    """
    Every facility whose host is drawn in this scene.

    Args:
        facilities (list[dict]): `GET /api/systems/<id>/facilities` items.
        hosts (dict): `{(host_type, host_id): (cx, cy, r_px, centered)}`
            for each marker drawn in this scene, `r_px` its drawn radius
            (a belt's ring radius). `centered` marks the host the scene is
            built around (a star, or a moon scene's planet): its orbital
            facilities go on the scene's own log scale.
        scale (tuple or float): The scene's `(lo_km, hi_km)`, or its pixels a kilometre when it is on one linear scale.

    Returns:
        tuple[str, str, list]: `(orbit lines, markers, boxes)`, `boxes`
            the drawn extent of each (`_fit_bounds`).
    """
    orbits, markers, boxes = [], [], []
    for facility in facilities or ():
        host = hosts.get((facility["host_type"], facility["host_id"]))
        if host is None:
            continue
        cx, cy, r_px, centered = host
        if facility["host_type"] == "asteroid_belt" or facility["placement"] != "orbital":
            radius_px = r_px
        else:
            radius_px = r_px + _FACILITY_HOST_GAP_PX
            if centered:
                on_scale = (facility["orbit_distance_km"] or 0.0) * scale if isinstance(scale, (int, float)) \
                    else _radial_px(facility["orbit_distance_km"], *scale)
                radius_px = max(on_scale, radius_px)
            orbits.append(_facility_orbit_svg(cx, cy, radius_px))
            boxes.append(_circle_box(cx, cy, radius_px))
        fx, fy = _facility_point(cx, cy, radius_px, facility)
        markers.append(_facility_marker_svg(fx, fy, facility))
        boxes.append(_circle_box(fx, fy, _FACILITY_HALF_PX))
    return "".join(orbits), "".join(markers), boxes


def _binary_star_positions_km(system, stars):
    """
    Splits `query.system_detail`'s `binary_mutual_position_x/y/z_km` (read from the pair's orbit node) (the secondary's
    position relative to the primary) into each star's own position
    relative to their shared mass-weighted barycenter -- `primary * m2 +
    secondary * m1 = 0` around that point, by definition of a barycenter --
    rather than treating the primary as a fixed, unmoving anchor. Used both
    to actually place each star's own marker and, for a 'close' (P-type)
    pair, as the shared origin every planet/belt in the system also orbits
    (`pair_host.PairHost` merges the pair into one *effective*
    star sitting at that same barycenter -- see its own docstring).

    Args:
        system (dict): `planetgen.db.query.system_detail`'s return shape -- reads
            `binary_mutual_position_x/y/z_km`.
        stars (list[dict]): Exactly 2 entries (primary, then secondary),
            each with `id`/`mass_kg`.

    Returns:
        dict: `{star_id: (x_km, y_km)}` for both stars.
    """
    primary, secondary = stars[0], stars[1]
    m1 = primary.get("mass_kg") or 0.0
    m2 = secondary.get("mass_kg") or 0.0
    total = m1 + m2
    bx = system.get("binary_mutual_position_x_km") or 0.0
    by = system.get("binary_mutual_position_y_km") or 0.0
    primary_frac = (m2 / total) if total else 0.5
    secondary_frac = (m1 / total) if total else 0.5
    return {
        primary["id"]: (-bx * primary_frac, -by * primary_frac),
        secondary["id"]: (bx * secondary_frac, by * secondary_frac),
    }


def _host_mass_attr(mass_kg):
    """` data-hostkg="<kg>"` for a scene's body layer (MAP.169): the mass its bodies orbit, which the Gravity layer sets the Hill spheres and Lagrange points by."""
    return f' data-hostkg="{mass_kg:.6g}"' if mass_kg and mass_kg > 0 else ""


def _scene_svg_pair(scene_id, aria_label, hidden, orbits_inner, bodies_inner, scale=None, bounds=_DEFAULT_BOUNDS,
                    linear_px_per_km=None, extra_attrs=""):
    """
    Wraps a scene's own orbit-line markup and body-marker markup as TWO
    sibling `<svg data-scene="...">` elements sharing the same
    `data-scene`/`viewBox`/hidden state, instead of the one combined
    `<svg>` every scene-builder function used to return.

    Why: `static/systemmap.js`'s per-marker sphere canvas
    (`#sysmap-spheres-canvas`) sits at a fixed z-index relative to the
    SVG content -- but within a single `<svg>`, a body's own opaque
    sphere (drawn on an entirely separate `<canvas>` element, never as
    SVG content of its own) has no way to occlude an orbit line that's a
    sibling SVG element painted in that very same stacking context, which
    is why an orbit line used to visibly cut across every rendered sphere
    it passed under/through. Splitting each scene into an orbits-only
    layer and a body-marker layer lets `style.css` stack them either side
    of that canvas (`.sysmap-orbits-layer`'s own z-index rule) instead.

    `static/systemmap.js`'s `showScene` already toggles every
    `.sysmap-svg` sharing one `data-scene` value together (see that
    function's own `orbitLayers` handling) -- both `<svg>`s below carry
    the same `class="sysmap-svg"` (the orbits one with the additional
    `sysmap-orbits-layer` modifier `style.css` positions/z-indexes by),
    so no further JS wiring is needed to keep them in lockstep.

    Args:
        scene_id (str): Shared `data-scene` value for both `<svg>`s.
        aria_label (str): The body-marker layer's own `aria-label` (raw,
            not pre-escaped -- this function escapes it). The orbits
            layer is `aria-hidden` instead -- it carries no information
            of its own beyond what the body markers already expose.
        hidden (bool): Whether both `<svg>`s start `sysmap-hidden`.
        orbits_inner (str): This scene's own decorative `<circle
            class="sysmap-orbit">` markup (already-built SVG fragments) --
            NOT a belt ring, which (unlike a plain orbit line) is itself a
            real focusable/clickable marker (`tabindex="0" role="button"`,
            see `_belt_ring_svg`) and belongs in `bodies_inner` instead,
            alongside the other body markers -- this layer is
            `aria-hidden`, which must never contain focusable content.
        bodies_inner (str): This scene's own star/planet/moon/belt marker
            markup (already-built SVG fragments).
        scale (tuple, optional): `(lo_km, hi_km)`, the scene's own
            `_radial_scale_bounds`. Written onto the body-marker layer as
            `data-lokm`/`data-hikm` (with `data-cpx`, the scene's center)
            so `static/systemmap.js` can draw a measured route with the
            same log scale the markers were placed with.
        bounds (tuple, optional): The scene's `(lo, hi)` drawn area
            (`_fit_bounds`), which becomes both `<svg>`s' viewBox.
        linear_px_per_km (float, optional): For a scene on one linear scale (a moon system, MAP.308): the pixels a
            kilometre is, written as `data-pxperkm` in place of the log scale's `data-lokm`/`data-hikm`.
        extra_attrs (str, optional): Further attributes (already escaped, with a leading space) for the body-marker
            layer.

    Returns:
        str: Two concatenated sibling `<svg>` elements.
    """
    scale_attrs = ""
    if scale is not None:
        scale_attrs = (f' data-lokm="{scale[0]:.6g}" data-hikm="{scale[1]:.6g}" data-cpx="{_CENTER_PX:.1f}"'
                       f' data-minpx="{_MIN_RADIUS_PX:.1f}" data-spreadpx="{_RADIUS_SPREAD_PX:.1f}"')
    if linear_px_per_km is not None:
        scale_attrs = f' data-pxperkm="{linear_px_per_km:.6g}" data-cpx="{_CENTER_PX:.1f}"'
    scale_attrs += extra_attrs
    hidden_class = " sysmap-hidden" if hidden else ""
    lo, size = round(bounds[0], 1), round(bounds[1] - bounds[0], 1)
    view_box = f'viewBox="{lo:g} {lo:g} {size:g} {size:g}"'
    orbits_svg = (
        f'<svg class="sysmap-svg sysmap-orbits-layer{hidden_class}" data-scene="{esc(scene_id)}" '
        f'{view_box} aria-hidden="true">{orbits_inner}</svg>'
    )
    bodies_svg = (
        f'<svg class="sysmap-svg{hidden_class}" data-scene="{esc(scene_id)}" '
        f'{view_box}{scale_attrs} role="group" aria-label="{esc(aria_label)}">{bodies_inner}</svg>'
    )
    return orbits_svg + bodies_svg


def _scene_distances_km(planets, belts):
    """Every real distance a scene's log scale must hold (`_radial_scale_bounds`): each planet's orbit radius and both edges of each belt."""
    distances = [_orbit_radius_km(planet) for planet in planets]
    for belt in belts:
        distances.extend((belt["lower_limit_km"], belt["upper_limit_km"]))
    return distances


def _star_scene_svg(scene_id, aria_label, hidden, star, planets, belts, star_attrs, extra_svg="", extra_obstacles=(),
                    facilities=None):
    """
    Builds one star-centered scene: the given `star` fixed at this scene's
    own origin with its own `planets`/`belts` arranged around it on their
    own dedicated log scale (`_radial_scale_bounds`, computed from nothing
    but this star's own bodies) -- shared by a 'wide' (S-type) binary's
    two scenes, the primary's "system" scene and the secondary's own
    drilled-into one (`_render_wide_binary_scenes`), and by the scene of
    each further star or inner pair (`_member_stars_scenes`), so each star's planetary system
    always gets this diagram's full radial pixel budget to itself, never
    sharing it with a companion star's own (potentially vastly larger,
    tens-to-thousands-of-AU) orbital separation the way one shared scale
    across the whole pair used to force.

    Args:
        scene_id (str): This `<svg>`'s own `data-scene` value.
        aria_label (str): This `<svg>`'s own `aria-label`.
        hidden (bool): Whether this scene starts hidden (`sysmap-hidden`) --
            `False` only for the one scene `static/systemmap.js` shows by
            default (`data-scene="system"`).
        star (dict): The star anchoring this scene.
        planets (list[dict]): Only this star's own planets.
        belts (list[dict]): Only this star's own asteroid belts.
        star_attrs (dict): `_data_attrs`-ready attributes for the star's
            own marker (name/role/kind/etc, plus `scene`/`self` when this
            star should itself be clickable into a deeper scene, or is the
            scene's own "you are here" body -- see `_data_attrs`).
        extra_svg (str): Extra raw SVG appended after every body in this
            scene (e.g. a wide pair's companion-star marker, in the
            primary's own "system" scene only).
        extra_obstacles (list[dict], optional): `{"cx", "cy", "r", "label_rect"}`
            for each marker drawn separately (via `extra_svg`) that this
            scene's own planets/belts must still be kept clear of -- the
            companion-star markers `extra_svg` draws aren't among this
            scene's own relaxed `markers`, so without this it would be
            invisible to `_relax_markers`/`_label_sides_2d` and a
            far-enough-out planet could still be placed right on top of
            it (or its label) instead of being pushed aside like any two
            of this scene's own bodies already are from each other.
            `label_rect` (a `_star_label_rect`) is optional within this
            dict -- omitted when the obstacle has no label of its own to
            avoid. `box` (also optional) is the drawn extent the scene's
            fit (`_fit_bounds`) must keep inside the frame.
        facilities (list[dict], optional): The system's facilities; those
            on this star, its planets and its belts are drawn
            (`_facilities_svg`).

    Returns:
        str: The scene's two sibling `<svg class="sysmap-svg">` layers (`_scene_svg_pair`).
    """
    regions = [belt for belt in belts if belt.get("lagrange_point")]       # GEN.1150: a giant's trojan region is an arc about its point, not a ring
    belts = [belt for belt in belts if not belt.get("lagrange_point")]
    lo, hi = _radial_scale_bounds(_scene_distances_km(planets, belts))
    star_r = _star_radius_px(star["radius_km"])
    orbit_paths = []
    # Kept OUT of orbit_paths (which _scene_svg_pair puts in the
    # aria-hidden, non-interactive orbits layer) -- unlike a plain
    # sysmap-orbit circle, a belt ring is itself a real clickable/
    # focusable marker (tabindex="0" role="button", see
    # _belt_ring_svg), so it belongs with the other body markers in the
    # scene's normal, accessible layer instead.
    belt_svgs = []
    markers = [{"type": "star", "cx": _CENTER_PX, "cy": _CENTER_PX, "r": star_r, "fixed": True}]
    for obstacle in extra_obstacles:
        markers.append({
            "type": "obstacle", "cx": obstacle["cx"], "cy": obstacle["cy"], "r": obstacle["r"], "fixed": True,
        })
    orbit_radii = []
    boxes = [_star_box(_CENTER_PX, _CENTER_PX, star_r)]
    boxes.extend(obstacle["box"] for obstacle in extra_obstacles if obstacle.get("box"))
    for planet in planets:
        lx_km, ly_km = planet.get("position_x_km") or 0.0, planet.get("position_y_km") or 0.0
        r_px = _radial_px(_orbit_radius_km(planet), lo, hi)
        orbit_radii.append(r_px)
        boxes.append(_circle_box(_CENTER_PX, _CENTER_PX, r_px))
        cx, cy = _polar_to_px(_CENTER_PX, _CENTER_PX, r_px, lx_km, ly_km)
        orbit_paths.append(f'<circle class="sysmap-orbit" cx="{_CENTER_PX:.1f}" cy="{_CENTER_PX:.1f}" r="{r_px:.1f}"></circle>')
        markers.append({"type": "planet", "cx": cx, "cy": cy, "r": _planet_radius_px(planet["radius_km"]), "row": planet})
    facility_hosts = {("star", star["id"]): (_CENTER_PX, _CENTER_PX, star_r, True)}
    for belt in belts:
        r_px, band_px = _belt_band(belt, lo, hi, orbit_radii)
        belt_svgs.append(_belt_ring_svg(_CENTER_PX, _CENTER_PX, r_px, band_px, belt))
        boxes.append(_circle_box(_CENTER_PX, _CENTER_PX, r_px + band_px / 2))
        facility_hosts[("asteroid_belt", belt["id"])] = (_CENTER_PX, _CENTER_PX, r_px, False)

    _relax_markers(markers, _MARKER_GAP_PX)
    planet_markers = [m for m in markers if m["type"] == "planet"]
    for marker in planet_markers:
        facility_hosts[("planet", marker["row"]["id"])] = (marker["cx"], marker["cy"], marker["r"], False)
        boxes.append(_body_box(marker["cx"], marker["cy"], marker["r"], marker["row"]["body_type"]))
    facility_orbits, facility_markers, facility_boxes = _facilities_svg(facilities, facility_hosts, (lo, hi))
    bounds = _fit_bounds(boxes + facility_boxes)

    star_svg = _star_marker_svg(_CENTER_PX, _CENTER_PX, star_r, star, star_attrs, bounds)

    seed_rects = [obstacle["label_rect"] for obstacle in extra_obstacles if obstacle.get("label_rect")] or None
    placements = _label_sides_2d(
        [(m["cx"], m["cy"], m["r"], m["row"]["name"]) for m in planet_markers], seed_rects=seed_rects, bounds=bounds,
    )
    body_svgs = _body_marker_svgs(planet_markers, placements, "sysmap-planet", _planet_marker_attrs, bounds)

    return _scene_svg_pair(
        scene_id, aria_label, hidden,
        "".join(orbit_paths) + facility_orbits,
        # belt_svgs drawn first, same relative "underneath" stacking its
        # old spot (inside orbit_paths, before star_svg/body_svgs) had.
        f'{"".join(belt_svgs)}{star_svg}{"".join(body_svgs)}{"".join(_trojan_region_svg(region, planets, lambda _id: star, lambda _id: (_CENTER_PX, _CENTER_PX), lo, hi) for region in regions)}{extra_svg}{facility_markers}',
        scale=(lo, hi), bounds=bounds, extra_attrs=_host_mass_attr(star.get("mass_kg")),
    )


def _star_temp_text(star):
    """A star's temperature for its info panel, in K alone (`format_temperature_k` without the Celsius and Fahrenheit); an en
    dash when the row has none."""
    temperature_k = star.get("temperature_k")
    return format_temperature_k(temperature_k, companions=False) if temperature_k is not None else "\u2013"


def _star_label(system, star):
    """A star's shown name: its own (a binary's stars are `<system> <word>`
    -- see `names/bodies.py`), falling back to the system's."""
    return star.get("name") or system["name"]


def _star_attrs(system, star, role, scene_target=None, xkm=0.0, ykm=0.0):
    """The `star_attrs` dict of a star marker (`_star_marker_svg`): in its own scene, in either of a wide (S-type) pair's two scenes,
    in a further star's (`role` "Member") own scene, and in the whole-system scene of a single star or a close pair, where `xkm`/`ykm`
    are its real km from the shared barycenter."""
    attrs = {
        "kind": "star", "id": star["id"], "name": _star_label(system, star),
        "role": role,
        "type": star["star_type"], "temp": _star_temp_text(star),
        "mass": to_plain_text(format_mass(star["mass_kg"])),
        "radius": to_plain_text(format_star_radius(star["radius_km"])),
        "lum": to_plain_text(format_luminosity(star["luminosity_w"])),
        # Raw km, alongside the formatted display string above -- see
        # `_planet_attrs`'s identical `radiuskm` for why (the "measure
        # distance" feature's own around-the-star obstacle radius).
        "radiuskm": star["radius_km"],
        # This star, viewed in its own scene, always sits at that scene's
        # own local origin -- exactly like a moon scene's own drilled-
        # into planet. `_render_wide_binary_scenes` overrides both keys
        # for the one case that isn't this star's own scene: the
        # companion marker it draws *inside the other star's* scene,
        # where the real separation (not 0, 0) is what a "measure
        # distance" click needs.
        "xkm": xkm, "ykm": ykm,
        "masskg": star["mass_kg"],
    }
    if scene_target is not None:
        attrs["scene"] = scene_target
    return attrs


def _companion_position(x_km, y_km, reach, placed):
    """
    Where a companion marker (`_companion_star`) of footprint `reach` goes: the first spot that clears every obstacle in `placed`,
    looked for at its real direction first, stepping in from this scene's outer edge toward the middle, then, when that line is
    full, at the next direction round the circle (`_COMPANION_TURN_RAD` at a time, one side and the other, nearest first), so six
    stars that lie the same way (a tree's members often do) still get six places. When no spot clears, the one farthest from every
    obstacle.

    Returns:
        tuple: `(cx, cy)` in pixels.
    """
    direction = math.atan2(y_km, x_km)
    best, best_gap = None, -math.inf
    turns = [0.0]
    for number in range(1, int(math.pi / _COMPANION_TURN_RAD) + 1):
        turns.extend((number * _COMPANION_TURN_RAD, -number * _COMPANION_TURN_RAD))
    for turn in turns:
        distance_px = _MIN_RADIUS_PX + _RADIUS_SPREAD_PX
        while True:
            cx, cy = _polar_to_px(_CENTER_PX, _CENTER_PX, distance_px, math.cos(direction + turn), math.sin(direction + turn))
            gap = min((math.hypot(cx - other["cx"], cy - other["cy"]) - reach - other["r"] for other in placed), default=math.inf)
            if gap >= 0:
                return cx, cy
            if gap > best_gap:
                best, best_gap = (cx, cy), gap
            if distance_px - _COMPANION_STEP_PX < _MIN_RADIUS_PX:
                break
            distance_px -= _COMPANION_STEP_PX
    return best


def _companion_star(system, star, role, scene_target, x_km, y_km, placed):
    """
    The marker a scene draws for a star whose own planets are in a scene of
    their own (a wide pair's secondary, a further star of a triple or larger
    system, MAP.290): at its real direction (`x_km`, `y_km` from the scene's
    origin) but a fixed, merely representative distance -- this scene's own
    outer edge -- rather than the real separation, which is routinely
    10-1000x any planet's own distance from its star and would otherwise
    place the marker far outside this diagram's fixed frame (see
    `_render_wide_binary_scenes`). A marker that would land on one already
    `placed` (the obstacle dicts of the companions drawn so far) steps in
    toward the middle until it clears, and when that line of directions is full
    turns to the nearest free one (`_companion_position`, MAP.213).

    Returns:
        tuple: `(marker_svg, obstacle)`, the obstacle in `_star_scene_svg`'s
            `extra_obstacles` shape.
    """
    radius = _star_radius_px(star["radius_km"])
    # Inflated past the marker's own drawn radius to also cover its label's
    # footprint (always directly below it -- see `_star_marker_svg`):
    # `_relax_markers` only ever repels by circle, so without this a
    # planet's own circle could clear the companion's circle only to still
    # land its *label* on top of the companion's name underneath it.
    reach = radius + _LABEL_GAP_PX + _LABEL_HALF_HEIGHT_PX * 2
    cx, cy = _companion_position(x_km, y_km, reach, placed)
    attrs = _star_attrs(system, star, role, scene_target=scene_target)
    # Override the "own scene" (0, 0) default `_star_attrs`
    # sets -- this marker represents the star at its real position
    # *relative to the scene's origin*, and that real separation is exactly
    # what a "measure distance" click needs, decoupled from `cx`/`cy`'s own
    # fixed, merely-representative drawn position.
    attrs["xkm"], attrs["ykm"] = x_km, y_km
    obstacle = {
        "cx": cx, "cy": cy, "r": reach,
        "label_rect": _star_label_rect(cx, cy, radius, attrs["name"]),
        "box": _star_box(cx, cy, radius),
    }
    return _star_marker_svg(cx, cy, radius, star, attrs), obstacle


def _member_stars_scenes(system, members, facilities, placed):
    """
    MAP.290: what a system's stars beyond the pair add to the whole-system
    scene and to the diagram: for each further star (`role` "member") a
    companion marker (`_companion_star`) in the whole-system scene, at the
    direction of its stored offset from the system's origin, and a scene of
    its own (`star-<id>`, hidden until its marker is clicked, like a wide
    pair's secondary) with its own planets and belts.

    Args:
        members (list[tuple]): `(star, planets, belts)` for each further star: its `stars` row (with
            `offset_x_au`/`offset_y_au`) and its own planets and belts. An inner pair that holds planets or belts comes
            the same way (`_node_pair_hosts`), its row carrying its own `scene_id` and `map_role`.
        placed (list[dict]): The obstacles already in the whole-system
            scene; each marker drawn here is appended.

    Returns:
        tuple: `(markers_svg, scenes)`.
    """
    markers = []
    scenes = []
    for index, (member, member_planets, member_belts) in enumerate(members):
        x_km = (member.get("offset_x_au") or 0.0) * AU_TO_KM
        y_km = (member.get("offset_y_au") or 0.0) * AU_TO_KM
        if not (x_km or y_km):
            # No stored direction: spread them round the frame instead of stacking them.
            x_km, y_km = math.cos(index * _GOLDEN_ANGLE_RAD), math.sin(index * _GOLDEN_ANGLE_RAD)
        scene_id = member.get("scene_id") or f'star-{member["id"]}'
        role = member.get("map_role", "Member")
        svg, obstacle = _companion_star(system, member, role, scene_id, x_km, y_km, placed)
        placed.append(obstacle)
        markers.append(svg)
        attrs = _star_attrs(system, member, role)
        attrs["self"] = "true"
        scenes.append(_star_scene_svg(
            scene_id, f'Planets of {_star_label(system, member)}', True, member,
            member_planets, member_belts, attrs, facilities=facilities,
        ))
    return "".join(markers), scenes


def _render_wide_binary_scenes(system, stars, planets, belts, facilities=None, members=()):
    """
    Builds a wide (S-type) binary's two scenes: the primary's own "system"
    scene (default-visible) and the secondary's own scene, reached by
    clicking its small companion marker in the primary's scene -- mirroring
    `_render_moon_scene`'s "drill into it" pattern one level up (a star,
    not a planet), per the module docstring's note on why a wide pair's
    true star-to-star separation (tens to thousands of AU -- see
    `generation/companion_law.py`) can't share one radial pixel
    budget with either star's own, much smaller planetary system: sharing
    one budget either crushed both stars' planets down near the frame's
    center to make room for the real separation, or -- since the two
    stars' own drawn positions themselves then sat close to the frame's
    outer edge -- pushed their planets (and label text) straight off the
    visible canvas. Each star's own planets get this diagram's full
    radial budget in its own scene instead; only the companion *marker*
    (no planets of its own drawn in this scene) uses a fixed, merely
    representative distance along the real direction to it.

    Args:
        system (dict): As `render_system_map_panel` receives it.
        stars (list[dict]): Exactly 2 entries, primary then secondary.
        planets (list[dict]): Every planet in the system (both stars'
            own -- distinguished by `star_id`).
        belts (list[dict]): Ditto, for asteroid belts.
        members (list[tuple]): The system's further stars, if any (`_member_stars_scenes`).

    Returns:
        list[str]: `[primary_scene_svg, secondary_scene_svg]`, then the scene of each further star (`members`,
            MAP.290: see `_member_stars_scenes`).
    """
    primary, secondary = stars[0], stars[1]
    primary_planets = [p for p in planets if p.get("star_id") == primary["id"]]
    primary_belts = [b for b in belts if b.get("star_id") == primary["id"]]
    secondary_planets = [p for p in planets if p.get("star_id") == secondary["id"]]
    secondary_belts = [b for b in belts if b.get("star_id") == secondary["id"]]

    secondary_scene_id = f'star-{secondary["id"]}'

    # The companion marker's real direction (from `binary_mutual_position_
    # x/y_km`, "the secondary's position relative to the primary" -- see
    # `planetgen.db.query.system_detail`'s docstring), at a representative distance.
    bx = system.get("binary_mutual_position_x_km") or 0.0
    by = system.get("binary_mutual_position_y_km") or 0.0
    companion_marker_svg, companion_obstacle = _companion_star(
        system, secondary, "Secondary", secondary_scene_id, bx, by, [])
    obstacles = [companion_obstacle]
    members_svg, member_scenes = _member_stars_scenes(system, members, facilities, obstacles)

    primary_scene = _star_scene_svg(
        "system", f'System map for {system["name"]}', False,
        primary, primary_planets, primary_belts,
        _star_attrs(system, primary, "Primary"),
        extra_svg=companion_marker_svg + members_svg, extra_obstacles=obstacles, facilities=facilities,
    )
    secondary_attrs = _star_attrs(system, secondary, "Secondary")
    secondary_attrs["self"] = "true"
    secondary_scene = _star_scene_svg(
        secondary_scene_id, f'Planets of {_star_label(system, secondary)}', True,
        secondary, secondary_planets, secondary_belts, secondary_attrs, facilities=facilities,
    )
    return [primary_scene, secondary_scene] + member_scenes


def _render_system_scene(system, stars, planets, belts, facilities=None, members=()):
    """Builds the "whole system" scene -- see the module docstring for the
    barycenter/anchor model this uses for a close binary pair (a wide
    pair instead gets two separate scenes -- see
    `_render_wide_binary_scenes`). A system's further stars (`members`,
    MAP.290) are companion markers in it, each with a scene of its own,
    which come after it in the returned list.

    Returns:
        list[str]: The whole-system scene, then the scene of each member."""
    is_binary = len(stars) > 1
    # A 'close' (P-type) pair's planets orbit the merged effective proxy,
    # which sits at the shared barycenter -- `planets.star_id`/
    # `asteroid_belts.star_id` are both NULL for these (see schema.sql's
    # "v15" note), so `anchor_px` below never needs to distinguish them by
    # id at all, only by whether this system is a 'close' pair.
    close_binary = is_binary and system.get("binary_configuration") != "wide"

    if is_binary:
        star_pos_km = _binary_star_positions_km(system, stars)
    elif stars:
        star_pos_km = {stars[0]["id"]: (0.0, 0.0)}
    else:
        star_pos_km = {}

    star_distances_km = [math.hypot(*star_pos_km[star["id"]]) for star in stars] if is_binary else []
    regions = [belt for belt in belts if belt.get("lagrange_point")]       # GEN.1150: a giant's trojan region is an arc about its point, not a ring
    belts = [belt for belt in belts if not belt.get("lagrange_point")]
    lo, hi = _radial_scale_bounds(star_distances_km + _scene_distances_km(planets, belts))

    # Phase 1: place and relax the star(s) alone. A close binary's tiny
    # real separation (as little as ~0.05 AU) routinely log-compresses to
    # near `_MIN_RADIUS_PX` for both stars, so their drawn markers
    # frequently *do* overlap even though the real stars themselves never
    # do -- this settles that on its own, before anything else anchors to
    # the result.
    star_markers = []
    for index, star in enumerate(stars):
        sx, sy = star_pos_km[star["id"]]
        r_px = _radial_px(math.hypot(sx, sy), lo, hi)
        cx, cy = _polar_to_px(_CENTER_PX, _CENTER_PX, r_px, sx, sy)
        is_primary = index == 0
        star_markers.append({
            "type": "star", "cx": cx, "cy": cy, "r": _star_radius_px(star["radius_km"]),
            "star": star, "is_primary": is_primary,
        })
    _relax_markers(star_markers, _MARKER_GAP_PX)
    for marker in star_markers:
        marker["fixed"] = True

    star_anchor_px = {m["star"]["id"]: (m["cx"], m["cy"]) for m in star_markers}

    def anchor_px(star_id):
        """The scene point the bodies of star `star_id` are drawn around: the middle for a single star or a close pair (the
        shared barycenter), else that star's own marker."""
        if close_binary or not is_binary:
            return _CENTER_PX, _CENTER_PX
        return star_anchor_px.get(star_id, (_CENTER_PX, _CENTER_PX))

    # Phase 2: place every planet/belt against those now-final star
    # positions, then relax planets/moons against each other AND against
    # the (already-fixed) stars together -- a large star marker pushes a
    # too-close planet out of the way, but the star itself never moves
    # again here (see `_relax_markers`'s own `fixed` handling).
    orbit_paths = []
    # See _star_scene_svg's identical belt_svgs comment -- kept out of
    # orbit_paths (the aria-hidden orbits layer) since a belt ring is a
    # real focusable/clickable marker, not decorative.
    belt_svgs = []
    markers = list(star_markers)
    obstacles = []
    members_svg, member_scenes = _member_stars_scenes(system, members, facilities, obstacles)
    for obstacle in obstacles:
        markers.append({"type": "obstacle", "cx": obstacle["cx"], "cy": obstacle["cy"], "r": obstacle["r"], "fixed": True})
    orbit_radii = {}  # anchor -> drawn orbit radii around it
    boxes = [_star_box(m["cx"], m["cy"], m["r"]) for m in star_markers]
    boxes.extend(obstacle["box"] for obstacle in obstacles)
    for planet in planets:
        ax_px, ay_px = anchor_px(planet.get("star_id"))
        lx_km, ly_km = planet.get("position_x_km") or 0.0, planet.get("position_y_km") or 0.0
        r_px = _radial_px(_orbit_radius_km(planet), lo, hi)
        orbit_radii.setdefault((ax_px, ay_px), []).append(r_px)
        boxes.append(_circle_box(ax_px, ay_px, r_px))
        cx, cy = _polar_to_px(ax_px, ay_px, r_px, lx_km, ly_km)
        orbit_paths.append(f'<circle class="sysmap-orbit" cx="{ax_px:.1f}" cy="{ay_px:.1f}" r="{r_px:.1f}"></circle>')
        markers.append({"type": "planet", "cx": cx, "cy": cy, "r": _planet_radius_px(planet["radius_km"]), "row": planet})

    facility_hosts = {}
    for belt in belts:
        ax_px, ay_px = anchor_px(belt.get("star_id"))
        r_px, band_px = _belt_band(belt, lo, hi, orbit_radii.get((ax_px, ay_px), ()))
        belt_svgs.append(_belt_ring_svg(ax_px, ay_px, r_px, band_px, belt))
        boxes.append(_circle_box(ax_px, ay_px, r_px + band_px / 2))
        facility_hosts[("asteroid_belt", belt["id"])] = (ax_px, ay_px, r_px, False)

    _relax_markers(markers, _MARKER_GAP_PX)
    # A close pair is orbited as one (`store._facility_host`): a facility on
    # either star circles the barycenter, clear of both markers.
    pair_r = max((math.hypot(m["cx"] - _CENTER_PX, m["cy"] - _CENTER_PX) + m["r"] for m in star_markers),
                 default=0.0)
    for marker in markers:
        if marker["type"] == "obstacle":
            continue
        if marker["type"] == "star":
            host = (_CENTER_PX, _CENTER_PX, pair_r, True) if close_binary else (
                marker["cx"], marker["cy"], marker["r"], True)
            facility_hosts[("star", marker["star"]["id"])] = host
        else:
            facility_hosts[("planet", marker["row"]["id"])] = (marker["cx"], marker["cy"], marker["r"], False)
            boxes.append(_body_box(marker["cx"], marker["cy"], marker["r"], marker["row"]["body_type"]))
    facility_orbits, facility_markers, facility_boxes = _facilities_svg(facilities, facility_hosts, (lo, hi))
    bounds = _fit_bounds(boxes + facility_boxes)

    star_svgs = []
    planet_markers = []
    for marker in markers:
        if marker["type"] == "obstacle":
            continue
        if marker["type"] != "star":
            planet_markers.append(marker)
            continue
        star = marker["star"]
        is_primary = marker["is_primary"]
        sx, sy = star_pos_km[star["id"]]
        # Real km (a close binary's own true, small separation from the shared barycenter -- (0, 0) for a single star, per
        # `star_pos_km`'s own construction above), not this marker's drawn `cx`/`cy` -- same reasoning as `_planet_attrs`'s
        # identical `xkm`/`ykm`.
        role = ("Primary" if is_primary else "Secondary") if is_binary else "Single"
        star_svgs.append(_star_marker_svg(marker["cx"], marker["cy"], marker["r"], star,
                                          _star_attrs(system, star, role, xkm=sx, ykm=sy), bounds))

    placements = _label_sides_2d([(m["cx"], m["cy"], m["r"], m["row"]["name"]) for m in planet_markers],
                                 seed_rects=[o["label_rect"] for o in obstacles] or None, bounds=bounds)
    body_svgs = _body_marker_svgs(planet_markers, placements, "sysmap-planet", _planet_marker_attrs, bounds)
    star_by_id = {star["id"]: star for star in stars}
    trojan_svgs = "".join(_trojan_region_svg(region, planets, lambda star_id: star_by_id.get(star_id, stars[0]), anchor_px, lo, hi) for region in regions)

    return [_scene_svg_pair(
        "system", f'System map for {system["name"]}', False,
        "".join(orbit_paths) + facility_orbits,
        # belt_svgs drawn first, same relative "underneath" stacking its
        # old spot (inside orbit_paths, before star_svgs/body_svgs) had.
        f'{"".join(belt_svgs)}{"".join(star_svgs)}{"".join(body_svgs)}{trojan_svgs}{members_svg}{facility_markers}',
        scale=(lo, hi), bounds=bounds,
        # a close pair is orbited as one (the barycenter is the scene's middle): its planets feel both stars' mass
        extra_attrs=_host_mass_attr(sum(star.get("mass_kg") or 0.0 for star in stars) if close_binary else (stars[0].get("mass_kg") if stars else None)),
    )] + member_scenes


# MAP.308: a planet's moon system is drawn at one linear scale, each moon on the ellipse its stored state gives
# (`moonorbits.moon_orbit`) about the planet, so the planet's radius, the moons' radii and their orbits are all in
# the same kilometres. The outermost apoapsis lands `_MOON_SCENE_REACH_PX` from the middle.
# Bodies are small against their orbits (Earth's radius is a sixtieth of the Moon's distance), so the scene comes in
# two sizes of body: the default enlarges the planet and every moon by one factor (the planet to
# `_ENLARGED_PLANET_PX`, never more than `_ENLARGED_CLEARANCE` of the way to the nearest moon's closest approach, never
# smaller than true) and says so, and the "True scale" twin draws them at their true radii (at least
# `_TRUE_PLANET_MIN_PX` and `_TRUE_MOON_MIN_PX`, so they can be found and clicked).
_MOON_SCENE_REACH_PX = _CENTER_PX - 70.0
_ENLARGED_PLANET_PX = (14.0, 40.0)
_ENLARGED_CLEARANCE = 0.4
_ENLARGED_MOON_MIN_PX = 3.0
_TRUE_PLANET_MIN_PX = 2.0
_TRUE_MOON_MIN_PX = 1.5
_SAME_SIZE_ENLARGE = 1.05    # below this the enlarged and the true scenes would look alike, so only one is made


def _moon_scene_scale(planet, moons, orbits, true_scale):
    """
    The size of everything in a moon system scene.

    Returns:
        dict: `px_per_km` (the linear scale of every distance), `enlarge` (the factor the bodies are drawn bigger
        than true, 1.0 at true scale), `planet_px` and `moon_px` (a list, one per moon).
    """
    far_km = max([o["apoapsis_km"] for o in orbits] + [1.0])
    px_per_km = _MOON_SCENE_REACH_PX / far_km
    planet_true = (planet.get("radius_km") or 0.0) * px_per_km
    enlarge = 1.0
    if not true_scale and planet_true > 0.0:
        near_px = min([o["periapsis_km"] * px_per_km for o in orbits if o["periapsis_km"] > 0] or [_MOON_SCENE_REACH_PX])
        wanted = min(max(planet_true, _ENLARGED_PLANET_PX[0]), _ENLARGED_PLANET_PX[1], _ENLARGED_CLEARANCE * near_px)
        enlarge = max(1.0, wanted / planet_true)
    planet_min = _TRUE_PLANET_MIN_PX if true_scale else 3.0
    moon_min = _TRUE_MOON_MIN_PX if true_scale else _ENLARGED_MOON_MIN_PX
    return {
        "px_per_km": px_per_km, "enlarge": enlarge,
        "planet_px": max(planet_true * enlarge, planet_min),
        "moon_px": [max((moon.get("radius_km") or 0.0) * px_per_km * enlarge, moon_min) for moon in moons],
    }


def _orbit_path_px(orbit, px_per_km):
    """The `<path>` of one moon's orbit about the middle, closed, in pixels (+y up in km is up the page)."""
    points = [(_CENTER_PX + x * px_per_km, _CENTER_PX - y * px_per_km) for x, y in orbit["points"]]
    if not points:
        return "", None
    d = "M" + " L".join(f"{x:.1f} {y:.1f}" for x, y in points) + " Z"
    xs, ys = [p[0] for p in points], [p[1] for p in points]
    return f'<path class="sysmap-orbit" d="{d}"></path>', (min(xs), min(ys), max(xs), max(ys))


def _moon_scene_svg(planet, moons, orbits, facilities, true_scale, twin=True, suffix="", title="Moons of", links=(), irregular=False):
    """One moon system scene (`planet-<id>`, or `planet-<id>-true` at true scale) for a planet with moons; `twin` says the
    other size is drawn too, which the scene names so the page can offer the switch. `suffix` ("-irregular") names the scene of the
    planet's irregular moons (GEN.1086), `title` its label, `links` the other scenes of the planet `[(scene id, button words)]` the page
    offers beside the switch, and `irregular` marks its bodies as irregular moons (their own info, no facilities)."""
    scale = _moon_scene_scale(planet, moons, orbits, true_scale)
    px_per_km = scale["px_per_km"]
    scene_id = f'planet-{planet["id"]}{suffix}-true' if true_scale and not suffix else f'planet-{planet["id"]}{suffix}'
    twin_id = f'planet-{planet["id"]}{suffix}' if true_scale else f'planet-{planet["id"]}{suffix}-true'

    orbit_paths = []
    boxes = [_body_box(_CENTER_PX, _CENTER_PX, scale["planet_px"], planet["body_type"], is_self=True)]
    for orbit in orbits:
        path, box = _orbit_path_px(orbit, px_per_km)
        orbit_paths.append(path)
        if box:
            boxes.append(box)
    markers = []
    for moon, r_px in zip(moons, scale["moon_px"]):
        lx, ly = moon.get("position_x_km") or 0.0, moon.get("position_y_km") or 0.0
        if not lx and not ly:
            lx = moon.get("distance_km") or 0.0    # MAP.57: a position lost is drawn due east at the orbit's distance
        cx, cy = _CENTER_PX + lx * px_per_km, _CENTER_PX - ly * px_per_km
        markers.append({"type": "moon", "cx": cx, "cy": cy, "r": r_px, "row": moon})
        boxes.append(_body_box(cx, cy, r_px, moon["body_type"]))
    facility_hosts = {("planet", planet["id"]): (_CENTER_PX, _CENTER_PX, scale["planet_px"], True)}
    for marker in markers:
        facility_hosts[("moon", marker["row"]["id"])] = (marker["cx"], marker["cy"], marker["r"], False)
    facility_orbits, facility_markers, facility_boxes = _facilities_svg(None if irregular else facilities, facility_hosts, px_per_km)
    bounds = _fit_bounds(boxes + facility_boxes)

    center_svg = _body_marker_svg(
        _CENTER_PX, _CENTER_PX, scale["planet_px"], planet["planet_class"], planet["body_type"], planet["name"],
        # The drilled-into planet is this scene's origin: its moons'
        # xkm/ykm are relative to it, so a measurement needs (0, 0) here,
        # not its position around the star.
        "sysmap-planet", dict(_planet_attrs(planet), xkm=0.0, ykm=0.0), is_self=True,
        has_life=bool(planet.get("life_stage")), bounds=bounds,
    )

    placements = _label_sides_2d([(m["cx"], m["cy"], m["r"], m["row"]["name"]) for m in markers], bounds=bounds)
    body_svgs = _body_marker_svgs(
        markers, placements, "sysmap-moon",
        lambda row: _irregular_attrs(row) if irregular else _planet_attrs(row, kind="moon", parent_name=row.get("_parent_name")), bounds)

    if not true_scale and scale["enlarge"] > _SAME_SIZE_ENLARGE:
        note = f"Orbits to scale; the planet and moons are drawn {scale['enlarge']:.0f} times their true size."
    else:
        note = "Everything at its true size and distance."
    # A moon scene starts hidden -- `static/systemmap.js` reveals it on
    # demand. This is a CSS class (`.sysmap-hidden`, toggled by
    # `classList`), not the HTML `hidden` attribute/`.hidden` IDL property:
    # `SVGElement` doesn't reflect that property to the attribute the way
    # `HTMLElement` does, so setting `.hidden` in JS silently only sets a
    # plain, attribute-less expando property on an `<svg>` -- confirmed
    # directly (`hasAttribute('hidden')` stayed false/true opposite of
    # what `.hidden` itself reported) -- leaving both this attribute and
    # any `[hidden]` CSS rule permanently out of sync with it.
    return _scene_svg_pair(
        scene_id, f'{title} {planet["name"]}', True,
        "".join(orbit_paths) + facility_orbits,
        f'{center_svg}{"".join(body_svgs)}{facility_markers}',
        linear_px_per_km=px_per_km, bounds=bounds,
        extra_attrs=(_host_mass_attr(planet.get("mass_kg")) + (f' data-scale-twin="{esc(twin_id)}"' if twin else "")
                     + f' data-scale-true="{"true" if true_scale else "enlarged"}"'
                     f' data-scale-note="{esc(note)}" data-enlarge="{scale["enlarge"]:.3f}"'
                     + (f' data-scene-links="{esc(json.dumps([{"scene": target, "label": words} for target, words in links]))}"' if links else "")),
    )


def moon_scene_target(planet):
    """The scene a click on `planet` opens: its moon system (`planet-<id>`), or, for a planet that keeps only irregular moons (GEN.1086), their scene (`planet-<id>-irregular`); `None` for neither."""
    if planet.get("moons"):
        return f'planet-{planet["id"]}'
    return f'planet-{planet["id"]}-irregular' if planet.get("irregular_moons") else None


def _render_moon_scene(planet, facilities=None):
    """The moon system scenes of `planet`: at an enlarged body size (`planet-<id>`, the default) and at true size
    (`planet-<id>-true`), both with the same orbits at one linear scale (MAP.308); a planet already large against its
    moons' orbits has the one scene, at true size. A planet that also caught irregular moons offers their scene (`_render_irregular_scene`)
    beside the switch; the irregular moons are far out, so they have a scale of their own and the regular moons are not shrunk to a speck by them."""
    moons = planet.get("moons") or []
    for moon in moons:
        moon["_is_moon"] = True
        moon["_parent_name"] = planet["name"]
    links = [(f'planet-{planet["id"]}-irregular', "Irregular moons")] if planet.get("irregular_moons") else ()
    orbits = [moon_orbit(planet, moon) for moon in moons]
    if _moon_scene_scale(planet, moons, orbits, False)["enlarge"] <= _SAME_SIZE_ENLARGE:
        return _moon_scene_svg(planet, moons, orbits, facilities, False, twin=False, links=links)   # already at true size: one scene
    return _moon_scene_svg(planet, moons, orbits, facilities, False, links=links) + _moon_scene_svg(planet, moons, orbits, facilities, True, links=links)


_MOON_MU_KM3_PER_KG_S2 = constants.G * 1.0e-9
"""float: The gravitational constant in km^3 / (kg s^2), for positions in km and speeds in km/s."""
_SECONDS_PER_YEAR = constants.SECONDS_PER_YEAR
"""float: Seconds in a year (`physics.constants`), for an irregular moon's period in years (`_irregular_rows`)."""

_IRREGULAR_WINDOWS = {"gas": "the gas of the planet's disk", "encounter": "a close encounter between giants", "exchange": "an exchange with a binary"}
"""dict: The capture window of an irregular moon in the words its info panel uses."""


def _irregular_rows(planet):
    """
    The irregular moons of `planet` (`planet["irregular_moons"]`, GEN.1086) as moon-like rows the moon scene draws: each at its place on its orbit about the planet at the saved mean anomaly, with the state
    that gives, so `moon_orbit` draws the ellipse the same way it does a moon's. Their size is their radius, so at the scale of their orbits (a few tenths of the planet's Hill radius) they are always
    pinned to the smallest marker.
    """
    mass = planet.get("mass_kg") or 0.0
    rows = []
    for held in planet.get("irregular_moons") or ():
        mu = _MOON_MU_KM3_PER_KG_S2 * (mass + held["mass_kg"])
        a, e = held["distance_km"], held["eccentricity"]
        if not (mu > 0.0 and a > 0.0 and 0.0 <= e < 1.0):
            continue
        true_anomaly, _distance = true_anomaly_and_distance_elliptical(math.radians(held["mean_anomaly_deg"]), e, a)
        position, velocity = state_from_elements(mu, a * (1.0 - e), e, math.radians(held["inclination_deg"]), math.radians(held["ascending_node_deg"]),
                                                 math.radians(held["arg_periapsis_deg"]), true_anomaly)
        rows.append({
            "id": held["rank"], "name": held["designation"] or f'Irregular moon {held["rank"]}', "planet_class": None, "body_type": "r", "radius_km": held["radius_km"], "mass_kg": held["mass_kg"], "distance_km": a,
            "period_years": 2.0 * math.pi * math.sqrt((a * 1000.0) ** 3 / (constants.G * (mass + held["mass_kg"]))) / _SECONDS_PER_YEAR,
            "position_x_km": position[0], "position_y_km": position[1], "position_z_km": position[2],
            "velocity_x_kms": velocity[0], "velocity_y_kms": velocity[1], "velocity_z_kms": velocity[2], "_held": held, "_is_moon": True, "_parent_name": planet["name"],
            "_planet_ref": f'planet:{planet["uid"]}' if planet.get("uid") else None,
        })
    return rows


def _irregular_attrs(row):
    """The info panel's data for one irregular moon marker (kind `irregular`, read by `static/systemmap.js`); `planetref` and `rankhex` fill the page's address template (`data-nav-irregular`, `web/system_pages.body_nav`)."""
    held = row["_held"]
    return {
        "kind": "irregular", "id": held["rank"], "name": row["name"], "bodytype": f"Irregular moon, {'backward' if held['retrograde'] else 'forward'}",
        "radius": to_plain_text(format_body_radius(row["radius_km"])), "mass": to_plain_text(format_mass(row["mass_kg"])),
        "distance": to_plain_text(format_body_distance(row["distance_km"])), "period": format_period(row["period_years"]),
        "caught": _IRREGULAR_WINDOWS.get(held["window"], held["window"]),
        "composition": ", ".join(f"{part} {held[part + '_fraction'] * 100:.3g} percent" for part in ("rock", "metal", "water", "ice") if held[part + "_fraction"] > 0.0),
        "parent": row["_parent_name"], "xkm": row["position_x_km"], "ykm": row["position_y_km"], "radiuskm": row["radius_km"], "masskg": row["mass_kg"],
        "vxkms": row["velocity_x_kms"], "vykms": row["velocity_y_kms"], "planetref": row["_planet_ref"], "rankhex": f'{held["rank"]:04X}',
    }


def _render_irregular_scene(planet):
    """
    The scene of the irregular moons of `planet` (`planet-<id>-irregular`, GEN.1086): the planet in the middle and each irregular moon on the orbit about it that was saved (eccentric, inclined, many of them backward),
    one linear scale for all of them. It is drawn at true size, which is small: the moons are kilometres across on orbits of millions. A planet that also has regular moons offers their scene beside it.
    """
    rows = _irregular_rows(planet)
    if not rows:
        return ""
    orbits = [moon_orbit(planet, row) for row in rows]
    links = [(f'planet-{planet["id"]}', "Moons")] if planet.get("moons") else ()
    return _moon_scene_svg(planet, rows, orbits, None, True, twin=False, suffix="-irregular", title="Irregular moons of", links=links, irregular=True)


# MAP.57: a NaN or infinite number from the database never reaches the
# SVG. Every row is copied with such numbers turned into `None` (which
# every formatter and placement step already treats as "not recorded");
# a planet or moon whose position is lost that way but whose orbit
# distance survives is drawn due east at that distance with a note in its
# info panel, and one with neither is left out.
_POSITION_KEYS = ("position_x_km", "position_y_km", "position_z_km")
_POSITION_NOTE = "Position not recorded: drawn at its orbit distance, due east of what it orbits."


def _is_bad_number(value):
    """Whether `value` is a float that is NaN or infinite."""
    return isinstance(value, float) and not math.isfinite(value)


def finite_row(row):
    """A copy of `row` with every NaN or infinite float set to `None`."""
    return {key: None if _is_bad_number(value) else value for key, value in row.items()}


def _stored_node_names(system, stars):
    """`{node_no: name}` of the nodes of the stored tree (GEN.312, `names.tree_names`): the system's name and the node's path code, with the branch word of each wide split read back
    from the names of the stars under it; empty where the names are not of that shape (a star renamed by hand)."""
    nodes = system.get("orbits") or ()
    if not nodes:
        return {}
    members = [(star.get("parent_node_no"), star.get("slot")) for star in stars]
    words = tree_names.words_from_names(system["name"], nodes, members, [star.get("name") for star in stars], missing="~")
    return {} if words is None else tree_names.name_tree(system["name"], nodes, members, words).nodes


def _node_pair_hosts(system, stars, planets, belts=()):
    """
    GEN.332, slice A: the inner pair nodes of the tree that hold planets or belts (`planets.host_node_id`, `asteroid_belts.host_node_id`, slice C), each as `(host, its planets, its belts)` where `host` is a
    copy of the heaviest star of the node's subtree that stands for the pair as one body, as the generator's proxy does: the pair's name
    (`names.tree_names`, GEN.312), the stars' masses and lights added, the larger radius, the temperature weighted by light, the place of the
    stars' center of mass, `id` and `scene_id` `node-<n>` and `map_role` "Pair". A node whose stars are not among `stars` (a system stored before the tree) is left out and its
    planets and belts stay where they were.
    """
    by_node, belts_of = {}, {}
    for planet in planets:
        if planet.get("host_node_id") is not None:
            by_node.setdefault(planet["host_node_id"], []).append(planet)
    for belt in belts:
        if belt.get("host_node_id") is not None:
            belts_of.setdefault(belt["host_node_id"], []).append(belt)
    if not by_node and not belts_of:
        return []
    children = {}
    for node in system.get("orbits") or ():
        children.setdefault(node.get("parent_node_no"), []).append(node["node_no"])

    def below(node_no):
        """Every star of `stars` under node `node_no` of the stored tree, at any depth."""
        found = [star for star in stars if star.get("parent_node_no") == node_no]
        for sub in children.get(node_no, ()):
            found.extend(below(sub))
        return found

    node_names = _stored_node_names(system, stars)
    hosts = []
    for node_no in sorted(set(by_node) | set(belts_of)):
        bodies = by_node.get(node_no, [])
        leaves = below(node_no)
        light = sum(star["luminosity_w"] or 0.0 for star in leaves)
        mass = sum(star["mass_kg"] or 0.0 for star in leaves)
        if len(leaves) < 2 or not (light > 0.0 and mass > 0.0):
            continue
        lead = max(leaves, key=lambda star: star["mass_kg"] or 0.0)
        host = dict(lead)
        host.update({
            "name": node_names.get(node_no) or f"{system['name']} node {node_no}",
            "mass_kg": mass, "luminosity_w": light, "radius_km": max(star["radius_km"] or 0.0 for star in leaves),
            "temperature_k": sum((star["luminosity_w"] or 0.0) * (star["temperature_k"] or 0.0) for star in leaves) / light,
            "offset_x_au": sum((star["mass_kg"] or 0.0) * (star.get("offset_x_au") or 0.0) for star in leaves) / mass,
            "offset_y_au": sum((star["mass_kg"] or 0.0) * (star.get("offset_y_au") or 0.0) for star in leaves) / mass,
            "id": f"node-{node_no}", "scene_id": f"node-{node_no}", "map_role": "Pair",    # (an id no page answers to: the panel offers no links for it)
        })
        for planet in bodies:
            planet["_star_temperature_k"] = host["temperature_k"]
            planet["_system_age_gyr"] = host.get("age_gy")
            for moon in planet.get("moons") or []:
                moon["_star_temperature_k"] = host["temperature_k"]
                moon["_system_age_gyr"] = host.get("age_gy")
                if planet.get("orbital_speed_kms") is not None:
                    moon["_primary_speed_ms"] = planet["orbital_speed_kms"] * 1000.0
        hosts.append((host, bodies, belts_of.get(node_no, [])))
    return hosts


def put_star_facts(stars, planets, belts=()):
    """MAP.244: each planet and moon row carries `_star_temperature_k`, the effective temperature of the star it orbits (the primary for
    a close pair, whose planets have no `star_id`), which `bodylook.air_colour` needs for the colour of its air, and `_system_age_gyr`, that
    star's age, which `bodylook.put_craters` needs for the impacts the body has had; a moon also carries `_primary_speed_ms`, its planet's speed round the
    star, which the speed of the impacts on it goes by. With `belts` each also carries `_impact_flux_scale`, the flux of impactors its own system's belts and leftovers send it over the generic law's."""
    if not stars:
        return
    scales = impactsources.flux_scales(stars, planets, belts)
    by_id = {star["id"]: star for star in stars}
    for planet in planets:
        star = by_id.get(planet.get("star_id"), stars[0])
        for body in [planet] + list(planet.get("moons") or []):
            body["_star_temperature_k"] = star.get("temperature_k")
            body["_system_age_gyr"] = star.get("age_gy")
            if planet.get("id") in scales:
                body["_impact_flux_scale"] = scales[planet["id"]]
        speed = planet.get("orbital_speed_kms")
        for moon in planet.get("moons") or []:
            if speed is not None:
                moon["_primary_speed_ms"] = speed * 1000.0


def _finite_body(row):
    """`finite_row` for a planet or moon (and its moons), or `None` when
    it has no usable position or distance left to draw it at."""
    lost = any(_is_bad_number(row.get(key)) for key in _POSITION_KEYS)
    body = finite_row(row)
    if lost:
        distance = body.get("distance_km")
        if not distance or distance <= 0:
            return None
        body.update(position_x_km=distance, position_y_km=0.0, position_z_km=0.0, _position_note=_POSITION_NOTE)
    if body.get("moons"):
        body["moons"] = [moon for moon in map(_finite_body, body["moons"]) if moon is not None]
    return body


_NEBULA_WASH_TYPES = ("diffuse", "emission", "reflection", "planetary", "dark")
"""tuple: The nebula types `style.css` gives a wash color
(`.sysmap-nebula-<type>`); any other gets `.sysmap-nebula-other`."""


def _course_in_system_html(course):
    """NAV.22: the legs of a NAV course drawn in the 3D view, listed under it, with the way back to the course."""
    rows = []
    for leg in course["legs"]:
        bend = f"; it goes round {', '.join(esc(name) for name in leg['avoided'])}" if leg["avoided"] else ""
        rows.append(f"<li><strong>{esc(leg['label'])}:</strong> from {esc(leg['from'])} to {esc(leg['to'])}, {leg['length_au']:.3g} AU{bend}.</li>")
    return (
        '<div class="sysview-course" id="sysview3d-course"><p class="hint">The course drawn in the view '
        f'(<a href="{esc(course["navUrl"])}">back to the course</a>). It is the course for a ship leaving at the moment the planets were last placed, '
        "so a planet it is bound for has moved on from where the line ends; the ring marks where it is aimed.</p>"
        f'<ul>{"".join(rows)}</ul></div>')


def render_system_map_panel(system, stars, planets, belts, facilities=None, scene_url=None, nav=None, sky_url=None, sky_star_url=None, sky_help_url=None,
                            course=None):
    """
    Builds the "System Map" panel embedded in the system page (`web/system_pages.py`): TWO sibling
    `<svg>`s per scene (an orbits-only layer plus a body-marker layer --
    see `_scene_svg_pair`'s own docstring for why two, not one), for the
    whole system plus one more pair for every planet with moons (see the
    module docstring for why this doesn't need to recurse any deeper than
    that), and an info side panel that `static/systemmap.js` fills in on
    click and swaps between scenes.

    Args:
        system (dict): The `star_systems` row (and, when it sits inside a
                      nebula, `inside`: `{"type": "nebula", "name",
                      "descriptor"}` -- the map is tinted its color),
                      including
                      `binary_configuration` (`'close'`, `'wide'`, or
                      `None` -- see `schema.sql`'s "v15" note) and
                      `binary_mutual_position_x/y/z_km` (the secondary's
                      position relative to the primary -- see this
                      module's own docstring for how a 'close' vs. 'wide'
                      pair each use it).
        stars (list[dict]): 1 entry (single star) or 2 (primary, then
                            secondary), then each further star (`role`
                            "member", with `offset_x_au`/`offset_y_au`; MAP.290),
                            each with `id`, `mass_kg`,
                            `star_type`, `temperature_k`, `radius_km`,
                            `luminosity_w`.
        planets (list[dict]): Each a `planets` row (including its own
                              `star_id` -- NULL for a 'close' pair, the
                              specific owning star for a single star or a
                              'wide' pair -- and `position_x/y/z_km`) plus
                              a `moons` key (list of `moons` rows, possibly
                              empty).
        belts (list[dict]): `asteroid_belts` rows, including `star_id`.
        facilities (list[dict], optional): `GET /api/systems/<id>/
            facilities` items, drawn at their hosts (`_facilities_svg`).
        nav (dict, optional): The NAV buttons of a body's info panel
            (NAV.50, `system_pages.body_nav`): `take` and `label` while a
            NAV start or destination is being picked, else `start` and
            `end`; each a URL with `{ref}` where the body's object
            reference goes. Handed to `static/systemnav.js` as `data-nav-*`.
        scene_url (str, optional): Where the 3D view fetches the system's
            scene JSON (`GET /api/systems/<id>/scene`, relayed by the
            site). Without it the panel is the diagram only, with no 3D
            switch (MAP.74).
        sky_star_url (str, optional): A charted star's page with `{id}` where its printed ID goes (VIEW.37), as `data-sky-star-url`; the sky's
            picked stars link through it.
        course (dict, optional): NAV.22: the legs of a NAV course that lie in this system (`nav_page.system_course`), drawn by the 3D view as
            a line from where the course crosses the heliopause to the body it is bound for (or from the body to the heliopause), bent
            clear of what it would pass too close to. Handed to `static/systempage3d.js` as `data-course` (JSON) and listed under the view.
        sky_help_url (str, optional): The help page about the sky (VIEW.38); a small "About the sky" link by the sky switch.
        sky_url (str, optional): Where the 3D view fetches the sky the system
            sees (`GET /system/<id>/sky`, VIEW.31); handed to
            `static/systemsky.js` as `data-sky-url`. Without it the 3D view
            keeps its plain background and shows no sky switch (VIEW.35).

    Returns:
        str: A complete `<section class="panel">` block.
    """
    system = finite_row(system)
    stars = [finite_row(star) for star in stars]
    planets = [planet for planet in map(_finite_body, planets) if planet is not None]
    belts = [finite_row(belt) for belt in belts]
    facilities = [finite_row(facility) for facility in facilities] if facilities else facilities
    put_star_facts(stars, planets, belts)
    # MAP.290: a system's stars beyond the pair (`role` "member") are companion markers in the whole-system scene,
    # each with a scene of its own; the pair, its planets and belts make the scene as for any pair.
    members = [(star, [p for p in planets if p.get("star_id") == star["id"]],
                [b for b in belts if b.get("star_id") == star["id"]])
               for star in stars if star.get("role") == "member"]
    member_ids = {star["id"] for star, _, _ in members}
    node_hosts = _node_pair_hosts(system, stars, planets, belts)    # GEN.332, slices A and C: the planets and belts round an inner pair get a marker and a scene of their own, like a member's
    node_planet_ids = {id(p) for _, bodies, _ in node_hosts for p in bodies}
    node_belt_ids = {id(b) for _, _, node_belts in node_hosts for b in node_belts}
    members.extend(node_hosts)
    stars = [star for star in stars if star["id"] not in member_ids]
    pair_planets = [p for p in planets if p.get("star_id") not in member_ids and id(p) not in node_planet_ids]
    pair_belts = [b for b in belts if b.get("star_id") not in member_ids and id(b) not in node_belt_ids]
    is_wide_binary = len(stars) > 1 and system.get("binary_configuration") == "wide"
    if is_wide_binary:
        scenes = _render_wide_binary_scenes(system, stars, pair_planets, pair_belts, facilities, members)
    else:
        scenes = _render_system_scene(system, stars, pair_planets, pair_belts, facilities, members)
    scenes.extend(
        _render_moon_scene(planet, facilities) for planet in planets if planet.get("moons")
    )
    scenes.extend(_render_irregular_scene(planet) for planet in planets if planet.get("irregular_moons"))

    hint = "Click a star, planet, moon, asteroid belt, or facility for details." if planets or belts or stars else "Nothing to show yet."
    info_panel = ('<aside class="starmap-info" id="sysmap-info" data-overlay="sysmap-viewport sysview3d-viewport">'
                  f'<p class="hint">{hint}</p></aside>')

    # One shared WebGL canvas, sized to cover the whole `.sysmap-viewport`
    # and drawn BETWEEN each scene's two sibling `<svg>`s -- below the
    # body-marker layer, above the orbits-only layer (see `style.css`'s
    # `.sysmap-spheres-canvas`/`.sysmap-svg`/`.sysmap-orbits-layer`
    # z-index rules, and `_scene_svg_pair`'s own docstring for why each
    # scene is two `<svg>`s rather than one) -- that `static/systemmap.js`
    # uses to render every visible star/planet/moon marker's own live 3D
    # sphere in place, each scissored to exactly that marker's own
    # `<circle>`, so a sphere now actually occludes the orbit line drawn
    # under it instead of the line always painting on top regardless of
    # the sphere's own footprint. A single `<canvas>`, not one per marker
    # (or an `<svg>`, the one part of the System Map that's genuinely 3D).
    # `stars` (never empty whenever this panel renders at all -- see
    # `render_system_map_panel`'s caller) is this block's presence guard,
    # same reasoning the old single-body preview used `planets` for.
    spheres_html = (
        '<canvas id="sysmap-spheres-canvas" class="sysmap-spheres-canvas" aria-hidden="true"></canvas>'
        if stars else ""
    )

    # "Measure distance" toggle -- lets a visitor click any two bodies in
    # the currently visible scene (two planets, two moons, or a binary's
    # two stars) for the real straight-line distance between them, plus a
    # route-around-the-obstacle distance when that straight line would
    # otherwise pass through the scene's own center body (see
    # `static/systemmap.js`'s own `computeMeasurement`). Gated on `stars`
    # the same way `spheres_html` above is -- a system with no stars at
    # all (shouldn't happen -- see this function's own docstring) has
    # nothing to measure between regardless.
    # MAP.217: the layers of this map (static/maplayers.js) have a Menu like the other maps', made from the
    # registry; the names (MAP.231) are a layer of every system, the facilities of one that has them.
    layers_html = (
        '<details class="galaxy-menu" id="sysmap-menu">'
        '<summary class="starmap-btn" title="More map controls">Menu</summary>'
        '<div class="galaxy-menu-panel" role="group" aria-label="More map controls">'
        '<div class="galaxy-kinds" id="sysmap-layers" role="group" aria-label="Show on the map"></div>'
        "</div></details>"
        if stars else ""
    )
    # every system with stars has the Gravity layer (MAP.169), whose Key line the legend holds, as the facilities' did
    layer_legend_html = (
        '<div class="map-layer-legend" id="sysmap-layer-legend" hidden></div>' if stars else ""
    )
    # UX.61, UX.50: under the map, as on the other maps, beside Map help.
    controls_html = (
        '<div class="starmap-controls" id="sysmap-controls">'
        '<button type="button" class="starmap-btn" id="sysmap-measure-btn" aria-pressed="false">'
        "Measure distance</button>"
        + layers_html +
        '<button type="button" class="starmap-btn" data-dialog-open="sysmap-help" '
        'title="How to read the map">Map help</button></div>'
        + layer_legend_html
        if stars else ""
    )

    view_switch = ""
    view3d_html = ""
    course_attr = f' data-course="{esc(json.dumps(course, separators=(",", ":")))}"' if course and scene_url else ""
    course_html = _course_in_system_html(course) if course and scene_url else ""
    if scene_url and stars:
        sky_attr = f' data-sky-url="{esc(sky_url)}"' if sky_url else ""
        if sky_url and sky_star_url:    # VIEW.37: a charted star of the sky links to its page
            sky_attr += f' data-sky-star-url="{esc(sky_star_url)}"'
        sky_switch = (
            '<label class="sysview-sky"><input type="checkbox" id="sysview3d-sky" checked disabled> Sky background</label>'
            + (f' <a class="sysview-sky-help" href="{esc(sky_help_url)}">About the sky</a>' if sky_help_url else "")
            if sky_url else "")
        sky_note = '<p class="hint sysview-sky-note" id="sysview3d-sky-note" aria-live="polite"></p>' if sky_url else ""
        view_switch = (
            '<div class="sysview-switch" role="group" aria-label="Map view">'
            '<button type="button" class="starmap-btn" id="sysmap-view-diagram" aria-pressed="true">Diagram</button>'
            '<button type="button" class="starmap-btn" id="sysmap-view-3d" aria-pressed="false">3D</button></div>'
        )
        view3d_html = (
            f'<div class="sysview3d" id="sysview3d" data-scene-url="{esc(scene_url)}"{sky_attr}{course_attr} hidden>'
            '<div class="starmap-viewport sysview-viewport" id="sysview3d-viewport">'
            '<canvas id="sysview3d-canvas" class="sysview-canvas" aria-label="3D system view" role="img"></canvas>'
            '<div class="sysview-labels" id="sysview3d-labels" aria-hidden="true"></div>'
            '<div class="map-tooltip" id="sysview3d-tip" hidden></div>'
            '</div>'
            '<div class="starmap-controls sysview-controls" id="sysview3d-controls">'
            '<button type="button" class="starmap-btn" id="sysview3d-play" aria-pressed="true">Pause</button>'
            '<button type="button" class="starmap-btn" id="sysview3d-slower">Slower</button>'
            '<button type="button" class="starmap-btn" id="sysview3d-faster">Faster</button>'
            '<button type="button" class="starmap-btn" id="sysview3d-now">Now</button>'
            '<output class="sysview-rate" id="sysview3d-rate" aria-live="polite"></output>'
            '<label class="sysview-scale">Scale <select id="sysview3d-scale">'
            '<option value="compressed">Compressed</option><option value="true">True scale</option></select></label>'
            '<button type="button" class="starmap-btn" id="sysview3d-recenter" '
            'title="Center the view on the selected body, or the middle (C)">Center</button>'
            '<button type="button" class="starmap-btn" id="sysview3d-reset">Reset view</button>'
            + sky_switch +
            '<button type="button" class="starmap-btn" data-dialog-open="sysview3d-help" '
            'title="How to use the 3D view">Map help</button></div>'
            '<p class="hint sysview-scale-note" id="sysview3d-scale-note"></p>'
            + course_html + sky_note +
            '<details class="sysview-list"><summary>Bodies in this view</summary>'
            '<ul id="sysview3d-list"></ul></details></div>'
        )
        view3d_help = (
            '<sl-dialog id="sysview3d-help" class="map-help-dialog" label="3D system view help"><ul>'
            "<li>Drag to turn, shift-drag, or right-drag to pan, the wheel or a pinch to zoom.</li>"
            "<li>W, A, S, D and the arrow keys fly; C or Center puts the center the view turns about on the selected body; Home or Reset view goes back.</li>"
            "<li>Click a body for details; double-click flies to it. Follow rides along with it.</li>"
            "<li>Pause, Slower and Faster move time; Now returns to the present.</li>"
            "<li>Compressed scale shows everything; True scale shows real sizes and distances.</li></ul>"
            '<sl-button slot="footer" data-dialog-close>Close</sl-button></sl-dialog>'
        )
    else:
        view3d_help = ""

    facility_legend = (
        '<span class="sysmap-legend-facility" aria-hidden="true"></span> marks a facility;' if facilities else ""
    )

    # A system inside a nebula sits in a faint wash of its color (MAP.103):
    # at this scale (AU) the cloud, light-years across, is only the sky.
    inside = system.get("inside")
    in_nebula = bool(inside) and inside.get("type") == "nebula"
    wash_class = ""
    wash_hint = ""
    if in_nebula:
        descriptor = inside.get("descriptor")
        wash_class = " sysmap-in-nebula sysmap-nebula-" + (descriptor if descriptor in _NEBULA_WASH_TYPES else "other")
        wash_hint = f". The tint is the gas of {esc(inside.get('name') or 'a nebula')} around the system"

    nav_attrs = "".join(
        f' data-nav-{key}="{esc(value)}"' for key, value in (nav or {}).items() if value)

    return f"""
<section class="panel">
<div class="panel-header">
  <h2 class="sr-only">System Map</h2>
</div>
<div class="starmap-layout sysmap-layout" id="sysmap-root"{nav_attrs}>
<div class="sysmap-map-col">
{view_switch}
<div class="sysmap-diagram" id="sysmap-diagram">
<div class="starmap-viewport sysmap-viewport{wash_class}" id="sysmap-viewport" data-fit-aspect="1/1">
{spheres_html}
{''.join(scenes)}
{info_panel}
</div>
{controls_html}
</div>
{view3d_html}
</div>
<div class="starmap-side">
<div class="sysmap-crumb" id="sysmap-crumb"></div>
</div>
</div>
<sl-dialog id="sysmap-help" class="map-help-dialog" label="System Map help">
  <ul>
    <li>True top-down positions: the real angle, with distance on a log scale.</li>
    <li>Click a planet with moons to view its moon system.</li>
    <li>Circle size is the body's radius (log scale); color is the planet class;
    <span class="sysmap-legend-life-badge" aria-hidden="true"></span> marks a world that supports life;
    {facility_legend}</li>
    <li>Measure distance, then click two bodies for the real distance between them{wash_hint}.</li>
    <li>Gravity in the Menu colors the view by the pull, well depth, or stretch of the stars, planets, and moons shown here (brighter is more, on this
    view's own scale; the Key gives the range and the unit). Dashed rings are Hill spheres, where a body's own gravity wins over its star's. Diamonds
    are the Lagrange points L1 to L5 of a body and what it orbits: saddle points where the two pulls cancel and a ship could hover.</li>
  </ul>
  <sl-button slot="footer" data-dialog-close>Close</sl-button>
</sl-dialog>
{view3d_help}
</section>
"""
