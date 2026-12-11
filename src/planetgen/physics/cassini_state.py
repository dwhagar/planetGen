# planetgen/physics/cassini_state.py

"""
The tilt of a locked or resonant planet from its real precession constant (GEN.1536)
===================================================================================

A planet that turns once an orbit (locked) or in a resonance such as Mercury's 3:2 has its spin axis in the first **Cassini state**: the axis precesses about the orbit's normal at the
precession constant `V`, the normal precesses about the Laplace plane at `s` (negative: nodal regression), and the axis settles in the plane of the two with an obliquity

    V cos(eps) sin(eps) = |s| sin(eps - i)          (the Cassini relation; `i` is the inclination of the orbit to the Laplace plane)

which for small `i` and `V` over `|s|` is `eps = i |s| / (V - |s|)` (GEN.1981: the axis lies beyond the normal, away from the Laplace pole, so the denominator is the difference; the form of before
this fix had the sum, which is too small by `(V + |s|) / (V - |s|)`). It is 0 where the planet's shape holds the axis to the orbit (`V >> |s|`), grows as `V` falls toward `|s|`, and where `V` is too
small for state 1 to exist (the relation then has no such root, for small `i` below `V = |s|` and by `(sin^(2/3) i + cos^(2/3) i)^(3/2)` for larger ones) the axis is in state 2 on the pole's side,
`eps = i |s| / (|s| - V)`, which is `i` at `V = 0` (`mode_tilt_rad` solves the exact relation). The planet's orbit carries several nodal modes (`obliquity_variation`), each of them drives the axis on its own in this
linear theory, and the tilt is the quadrature sum over the modes `k` of each mode's own, at most a right angle.

**The spin side, `V`.** Peale's form for a body in the p:2 resonance with its orbit (as [R5242] write it: `eps = -c Omega' sin(i) / (c Omega' cos(i) + 2 n C22 (7/2 e - 123/16 e^3) / ... )`), divided
by the body's moment `C`, gives

    V = (n / c) [ J2 (1 - e^2)^(-3/2) + 2 C22 (7/2 e - 123/16 e^3) ]

for the orbital mean motion `n`, `c = C / M R^2`, and the body's **stored figure** `J2` and `C22`. Mercury's MESSENGER figure (`J2` 5.03e-5, `C22` 8.09e-6, `c` 0.346, [R5242]) gives
`V` of 1000 arcsec per year against its nodal regression of 4.7, and with the inclination of 8.6 degrees a tilt of 2.4 arcmin against the 2.04 measured. (For a body locked 1:1 the `C22` term
is taken as 0: its coefficient is of the order of the eccentricity, which a locked body has tidally worn down.)

**The figure.** The first version of GEN.1536's idea took the fluid Darwin-Radau figure `J2 = k_f q / 3`, which gives a Mercury-like body a `V` of 5 arcsec per year and a tilt of 4 to 7
degrees against the real 0.03: the real figure of a body that has despun is not the fluid figure of its present spin. Table 2 of [R5243] sets each body's observed `J2` against the
hydrostatic one it would have (the rotational part `k_f q_omega / 3` and the tidal part `(k_f / 2) q_n (1 - e^2)^(-3/2)`, `q_x = x^2 R^3 / G M`):

| body | observed `J2` / hydrostatic | state |
|---|---|---|
| Io, Europa, Ganymede, Titan, Rhea, Callisto | 0.95 to 1.02 | locked, icy or tidally hot: the figure follows the spin |
| Earth, Mars | 1.0 to 1.07 | free, not despun |
| Moon | 22.7 | locked: a fossil bulge from a much faster spin |
| Venus | 86 | slow, despun: fossil |
| Mercury | 94 | 3:2: fossil |

so a body whose interior can relax (an icy body, or a rocky one heated above `RELAXED_HEAT_FLUX_W_M2`) has the hydrostatic figure, and a cold rocky body that has despun has a figure frozen
in at an earlier, faster spin: `FOSSIL_FACTOR_RANGE` times the hydrostatic `J2` (drawn log-uniform, a stand-in between the Moon and Mercury), with the observed share `FOSSIL_C22_OVER_J2` of it in
`C22` (Mercury 0.161, the Moon 0.110) in place of the hydrostatic 0.3. The figure is derived, not stored in a column: it is a function of the body and one draw from a stream of its own.

**A moon (GEN.1556, GEN.2045).** The node of a moon's orbit regresses about its Laplace plane because its planet's bulge pulls on it and the star pulls on it. Each pull turns the orbit's pole about its own axis (the planet's spin
axis for the bulge, the planet's orbit normal for the star) at a rate that falls with the cosine of the pole's angle to that axis:

    bulge rate  w_J = (3/2) n J2p (Rp / a)^2        star rate  w_s = (3/4) n_p^2 / n

for the moon's mean motion `n` and semi-major axis `a`, the planet's `J2p` (the fluid figure its spin gives it, `k2 q / 3` for a giant: GEN.2032), radius `Rp` and mean motion `n_p`. The Laplace plane is the plane where the two
pulls balance: its pole lies in the plane of the two axes at the angle `theta` from the spin axis with `w_J sin(2 theta) = w_s sin(2 (eps - theta))`, `eps` the planet's obliquity, so `tan(2 theta) = w_s sin(2 eps) / (w_J + w_s cos(2 eps))`:
the planet's equator close in (`w_s` small), the planet's orbit plane far out, and between them across the Laplace radius `r_L^5 = J2p Rp^2 a_p^3 Mp / M*`. A moon's pole that lies a small angle from the Laplace pole circles it at
`|s| = sqrt((w_J cos^2(theta) + w_s cos^2(eps - theta)) (w_J cos(2 theta) + w_s cos(2 (eps - theta))))`, which is `w_J + w_s` for a planet with no obliquity. Source tier T1 (derived from the two torques), tweak level L0.
The moon's tilt is the Cassini relation of that regression with `i` the angle of its orbit's pole from the Laplace pole (GEN.2045: before it, the angle from the planet's equator, wrong for a moon whose star term wins, more than half of the
locked moons of a census and eight of the nine over 10 degrees) and `V` from the moon's own figure (hydrostatic for the icy moons, a tidally hot Io; fossil for a cold rocky moon). Europa comes out at 0.1 degrees and the Moon, whose
`V / |s|` of 0.23 has no state 1, at its state 2 of 6.7 degrees (GEN.1981).

**What it does not do.** How a body gets into state 2 (the Moon's own, reached through a different tidal path: it is put there when state 1 does not exist, not tracked); a body in a resonance above 3:2 uses the 3:2 coefficient; the pull of
the planet's other moons and of the planet's own obliquity wobble on the Laplace plane (the plane is that of the bulge and the star alone).
"""

import math

from planetgen.physics import bulk_draw, constants, kozai_bodies, obliquity_variation, tidal_spin

FOSSIL_FACTOR_RANGE = (22.7, 94.2)
"""tuple: The observed `J2` over the hydrostatic one of a cold rocky body that has despun, drawn log-uniform: the Moon's 203.8e-6 over 8.968e-6 and Mercury's 50.3e-6 over 0.534e-6 (Table 2 of [R5243]; Venus
between, 86). Source tier T3 (three bodies), tweak level L1 (the bracket is the data; the log-uniform spread inside it is the stand-in)."""
FOSSIL_C22_OVER_J2 = 0.133
"""float: `C22 / J2` of a fossil figure: the geometric mean of Mercury's 0.161 and the Moon's 0.110 [R5243: Table 2], against the hydrostatic 3/10. Source tier T2, tweak level L0."""
GIANT_LOVE_NUMBER = 15.0 / math.pi ** 2 - 1.0
"""float: The Love number `k2` of a giant planet taken as an n = 1 polytrope, `15 / pi^2 - 1` = 0.5198 (Jupiter's 0.59 and Saturn's 0.39 are about it): its figure is `J2 = k2 q / 3` with `q` the spin's centrifugal share. The
Darwin-Radau relation that serves the free spinners gave Jupiter 0.0228 against the 0.0147 measured (a 55 percent overstatement of its regression on a moon); this gives 0.0155. Source tier T1 (derived), tweak level L0 (GEN.2032)."""
HYDROSTATIC_C22_OVER_J2 = 0.3
"""float: `C22 / J2` of a synchronously turning hydrostatic body, 3/10 [R5243]. Source tier T1, tweak level L0."""
RELAXED_HEAT_FLUX_W_M2 = 0.5
"""float: The internal heat flux above which a rocky body keeps its interior relaxed, so that its figure follows its spin (Io, 2.5; Venus and Mercury, under 0.1, are fossil). Source tier T3, tweak level L1."""


def hydrostatic_figure(mass_kg, radius_m, moment_factor, spin_rate_rad_s, mean_motion_rad_s, eccentricity):
    """`(J2, C22)` of the fluid figure of a body that turns at `spin_rate_rad_s` about a primary that pulls it with `mean_motion_rad_s`: `k_f q_omega / 3 + (k_f / 2) q_n (1 - e^2)^(-3/2)` for `J2`, and 0.3 of it for `C22`."""
    if not (mass_kg > 0.0 and radius_m > 0.0 and 0.0 <= eccentricity < 1.0):
        raise ValueError("mass and radius must be positive and the eccentricity between 0 and 1")
    k_f = obliquity_variation.fluid_love_number(moment_factor)
    scale = radius_m ** 3 / (constants.G * mass_kg)
    j2 = k_f * (spin_rate_rad_s ** 2 * scale / 3.0 + 0.5 * mean_motion_rad_s ** 2 * scale * (1.0 - eccentricity ** 2) ** -1.5)
    return j2, HYDROSTATIC_C22_OVER_J2 * j2


def frozen_figure(hydrostatic_j2, relaxed, u):
    """
    `(J2, C22)` the body keeps: the hydrostatic one where its interior relaxes (`relaxed`), else the fossil one, `FOSSIL_FACTOR_RANGE` times the hydrostatic `J2` log-uniform for the unit draw `u`,
    with `FOSSIL_C22_OVER_J2` of it in `C22`.
    """
    if relaxed:
        return hydrostatic_j2, HYDROSTATIC_C22_OVER_J2 * hydrostatic_j2
    low, high = FOSSIL_FACTOR_RANGE
    j2 = hydrostatic_j2 * low * (high / low) ** u
    return j2, FOSSIL_C22_OVER_J2 * j2


def precession_rad_yr(j2, c22, moment_factor, mean_motion_rad_s, eccentricity, resonant):
    """`V = (n / c) [J2 (1 - e^2)^(-3/2) + 2 C22 (7/2 e - 123/16 e^3)]`, radians per year; the `C22` term only for a resonant (not a 1:1) body."""
    figure = j2 * (1.0 - eccentricity ** 2) ** -1.5
    if resonant:
        figure += 2.0 * c22 * (3.5 * eccentricity - 123.0 / 16.0 * eccentricity ** 3)
    return max(0.0, mean_motion_rad_s / moment_factor * figure * constants.SECONDS_PER_YEAR)


def mode_tilt_rad(precession, speed, amplitude):
    """
    The obliquity, radians, of a body whose axis is in a Cassini state of one nodal mode (GEN.1981): the root of the Cassini relation `V cos(eps) sin(eps) = |s| sin(eps - i)` for the precession
    constant `V` (`precession`, radians per year), the regression `|s|` of the node (`speed`) and the orbit's inclination `i` (`amplitude`, radians) to the Laplace plane.

    State 1, where the axis stays beside the orbit's normal and `V` holds it (`V` over about `|s|`), is the root nearest 0 on the side of the normal away from the Laplace pole; for small `i` it is
    `eps = |s| i / (V - |s|)`, which grows without a bound as `V` falls to `|s|` and is more than `i` below `V = 2 |s|`. Where `V` is too small for that state (the relation has no such root: the Moon's
    `V / |s|` of 0.23) the body is in state 2, the root between `i` and a right angle, `|s| i / (|s| - V)` for small `i`: 6.7 degrees for the Moon against the 5.14 degrees of its orbit. `V` of 0 gives
    `i` (the axis in the Laplace pole); no regression or no inclination gives 0.
    """
    if not (speed > 0.0 and amplitude > 0.0):
        return 0.0
    if amplitude >= 0.5 * math.pi or precession <= 0.0:
        return amplitude

    def relation(eps):
        return precession * math.cos(eps) * math.sin(eps) - speed * math.sin(eps - amplitude)

    low, high = -0.5 * math.pi, 0.0       # the relation is positive at both ends; state 1 exists when it dips under 0 between them
    for _ in range(_SEARCH_STEPS):
        left, right = low + (high - low) / 3.0, high - (high - low) / 3.0
        if relation(left) < relation(right):
            high = right
        else:
            low = left
    bottom = 0.5 * (low + high)
    if relation(bottom) <= 0.0:
        return -_bisect(relation, bottom, 0.0)
    return _bisect(relation, amplitude, 0.5 * math.pi)


_SEARCH_STEPS = 100
"""int: The steps of the search for the dip of the Cassini relation and of the bisection that finds its root (numerical: the interval falls to under a trillionth of a radian). Source tier T9, tweak level L0."""


def _bisect(relation, start, end):
    """The root of `relation` between `start` and `end`, where it changes sign (the root of state 1 lies between the dip and 0, that of state 2 between `i` and a right angle)."""
    positive = relation(start) > 0.0
    for _ in range(_SEARCH_STEPS):
        middle = 0.5 * (start + end)
        if (relation(middle) > 0.0) == positive:
            start = middle
        else:
            end = middle
    return 0.5 * (start + end)


def tilt_deg(modes, precession):
    """
    The obliquity of a body in the first Cassini state, degrees: the quadrature sum over the nodal modes of `mode_tilt_rad` of each mode with its frequency `s_k` (radians per year) and amplitude
    `i_k` (radians) as `obliquity_variation.Mode` has them, at most a right angle. 0 for a body with no mode (an orbit in the plane).
    """
    total = 0.0
    for mode in modes:
        speed = abs(mode.frequency_rad_yr)
        if speed <= obliquity_variation.MODE_FLOOR_RAD_YR:
            continue
        total += mode_tilt_rad(precession, speed, mode.amplitude_rad) ** 2
    return min(math.degrees(math.sqrt(total)), 90.0)


def moon_pull_rates_rad_yr(moon_mean_motion_rad_s, moon_distance_m, planet_j2, planet_radius_m, planet_mean_motion_rad_s):
    """`(w_J, w_s)`, radians per year: the rates at which the planet's bulge, `(3/2) n J2p (Rp / a)^2`, and the star, `(3/4) n_p^2 / n`, each turn a moon's orbit pole about its own axis."""
    if not (moon_mean_motion_rad_s > 0.0 and moon_distance_m > 0.0):
        raise ValueError("a moon needs a positive mean motion and distance")
    bulge = 1.5 * moon_mean_motion_rad_s * planet_j2 * (planet_radius_m / moon_distance_m) ** 2
    star = 0.75 * planet_mean_motion_rad_s ** 2 / moon_mean_motion_rad_s
    return bulge * constants.SECONDS_PER_YEAR, star * constants.SECONDS_PER_YEAR


def laplace_pole(spin_axis, orbit_normal, bulge_rate, star_rate):
    """
    `(pole, regression)`: the unit pole of the Laplace surface of a moon [R5224], in the frame of the two unit vectors given, `spin_axis` of its planet and `orbit_normal` of its planet's orbit, and the rate (radians per year)
    at which a moon's orbit pole near it circles it, from `bulge_rate` (`w_J`) and `star_rate` (`w_s`). The pole lies in the plane of the two vectors at `theta` from the spin axis, where the two torques balance (the
    solver is `kozai_bodies.laplace_tilt_rad` [R5224], one Laplace plane for the Kozai screen and the tilt): the spin axis where the bulge wins, the orbit normal (the one on the spin axis's side) where the star does.
    """
    cos_eps = max(-1.0, min(1.0, sum(a * b for a, b in zip(spin_axis, orbit_normal))))
    if cos_eps < 0.0:
        orbit_normal = tuple(-c for c in orbit_normal)        # the pole stays on the side of the spin axis, so a moon in it goes round the way its planet turns
        cos_eps = -cos_eps
    eps = math.acos(cos_eps)
    theta = kozai_bodies.laplace_tilt_rad(star_rate / bulge_rate if bulge_rate > 0.0 else 1.0e6, eps)
    if eps < 1.0e-9:
        return tuple(spin_axis), bulge_rate + star_rate
    pole = tuple((math.sin(eps - theta) * s + math.sin(theta) * o) / math.sin(eps) for s, o in zip(spin_axis, orbit_normal))
    a = bulge_rate * math.cos(theta) ** 2 + star_rate * math.cos(eps - theta) ** 2
    b = bulge_rate * math.cos(2.0 * theta) + star_rate * math.cos(2.0 * (eps - theta))
    return pole, math.sqrt(max(a * b, 0.0))


def moon_pull_rates_of(moon, planet, moon_period_yr=None):
    """`(w_J, w_s)` of `moon` about `planet` (`moon_pull_rates_rad_yr`), for its `period` unless `moon_period_yr` is given: the planet's figure is the fluid one of its spin, `k2 q / 3` for a giant (GEN.2032)."""
    n = 2.0 * math.pi / ((moon_period_yr or moon.period) * constants.SECONDS_PER_YEAR)
    n_planet = 2.0 * math.pi / (planet.period * constants.SECONDS_PER_YEAR)
    planet_spin = 2.0 * math.pi / (abs(planet.rotation_period_hours) * 3600.0)
    planet_j2, _ = hydrostatic_figure(planet.mass, planet.radius * 1000.0, tidal_spin.moment_factor(planet), planet_spin, 0.0, 0.0)
    if getattr(planet, "body_type", None) == "g":
        planet_j2 = GIANT_LOVE_NUMBER * planet_spin ** 2 * (planet.radius * 1000.0) ** 3 / (constants.G * planet.mass) / 3.0      # `k2 q / 3` of an n = 1 polytrope (GEN.2032)
    return moon_pull_rates_rad_yr(n, moon.distance * constants.AU_TO_M, planet_j2, planet.radius * 1000.0, n_planet)


def moon_laplace_pole(moon, planet, spin_axis, orbit_normal):
    """GEN.2045: the unit pole of the Laplace plane at the distance of `moon` from its `planet` (`laplace_pole`), for the planet's unit `spin_axis` and `orbit_normal` in one frame."""
    bulge, star = moon_pull_rates_of(moon, planet)
    return laplace_pole(spin_axis, orbit_normal, bulge, star)[0]


def is_relaxed(body, heat_flux_w_m2):
    """Whether the interior of the body keeps the figure of its spin: an icy body, or a rocky one heated above `RELAXED_HEAT_FLUX_W_M2`."""
    return bulk_draw.origin_of(body) == bulk_draw.ICY or heat_flux_w_m2 >= RELAXED_HEAT_FLUX_W_M2


def locked_tilt_deg(body, heat_flux_w_m2, modes, mean_motion_rad_s, turns_per_orbit, u):
    """
    The Cassini-state tilt of a locked or resonant `body` (mass, radius in kilometres, eccentricity), degrees, for the nodal `modes` of its orbit, its mean motion, the spin it turns at
    (`turns_per_orbit` of them each orbit) and the unit draw `u` of the fossil figure.
    """
    moment_factor = tidal_spin.moment_factor(body)
    eccentricity = getattr(body, "eccentricity", 0.0) or 0.0
    spin_rate = turns_per_orbit * mean_motion_rad_s
    j2_hydro, _ = hydrostatic_figure(body.mass, body.radius * 1000.0, moment_factor, spin_rate, mean_motion_rad_s, eccentricity)
    j2, c22 = frozen_figure(j2_hydro, is_relaxed(body, heat_flux_w_m2), u)
    precession = precession_rad_yr(j2, c22, moment_factor, mean_motion_rad_s, eccentricity, turns_per_orbit > 1.0)
    return tilt_deg(modes, precession)       # at most a right angle; no cap at the orbit's inclination, since a state 1 axis lies beyond the normal and a state 2 axis beyond the pole (GEN.1981)


def locked_moon_tilt_deg(moon, planet, heat_flux_w_m2, moon_period_yr, u, planes=None):
    """
    GEN.1556: the Cassini-state tilt of a moon locked to its planet, degrees: the regression of its orbit's pole about the Laplace plane (`laplace_pole`: the planet's bulge and the star) against its own precession constant
    (`locked_tilt_deg`'s figure, 1:1), for the angle of its orbit's pole from that plane's (GEN.2045). `moon_period_yr` is its period round the planet; `u` the unit draw of its fossil figure. `planes` is
    `(spin_axis, orbit_normal, moon_normal)`, the unit vectors of its planet's spin axis, its planet's orbit and its own orbit, in one frame; without it the planet has no obliquity and the moon's `orbital_inclination_deg` is
    taken from its planet's equator, which is then the Laplace plane (GEN.1556).
    """
    moment_factor = tidal_spin.moment_factor(moon)
    eccentricity = getattr(moon, "eccentricity", 0.0) or 0.0
    n = 2.0 * math.pi / (moon_period_yr * constants.SECONDS_PER_YEAR)
    j2_hydro, _ = hydrostatic_figure(moon.mass, moon.radius * 1000.0, moment_factor, n, n, eccentricity)
    j2, c22 = frozen_figure(j2_hydro, is_relaxed(moon, heat_flux_w_m2), u)
    precession = precession_rad_yr(j2, c22, moment_factor, n, eccentricity, False)
    bulge, star = moon_pull_rates_of(moon, planet, moon_period_yr)
    if planes is None:
        inclination = math.radians(abs(getattr(moon, "orbital_inclination_deg", 0.0) or 0.0))
        regression = bulge + star
    else:
        spin_axis, orbit_normal, moon_normal = planes
        pole, regression = laplace_pole(spin_axis, orbit_normal, bulge, star)
        inclination = math.acos(max(-1.0, min(1.0, sum(a * b for a, b in zip(pole, moon_normal)))))
    inclination = min(inclination, math.pi - inclination)
    return tilt_deg([obliquity_variation.Mode(-regression, inclination)], precession)
