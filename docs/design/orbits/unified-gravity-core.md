# Unified gravity core: one code path for orbit, motion, tilt, spin and tides (GEN.2293 to GEN.2308)

**Status (2026-12-26):** design, nothing built. Boss, 6:01 PM EST 12-26: every time the generator works out an orbital path, a vector of motion, an axial tilt, a rotation rate or a tide, it must call the same gravitational code, in the gravity library, the mass object or the orbit type; code for one kind of body may sit on top of it, never beside it. Every point of mass, stars included, carries a rotation rate and an axial tilt. Tilt and spin must be fully gravitational, with tides, for every substance from liquid rock to metallic hydrogen, with no Earth anchoring. This note extends `gravity-library.md` (GEN.2209, GEN.2210) and `tidal-chain.md` (GEN.954 to GEN.960) and does not repeat them.

## 1. The one idea

Everything above is one quantity read five ways: **the tidal tensor `E_ij(t)` of the other masses at a body, along the body's orbit.** `physics/gravity_field.evaluate` already returns it (the `tidal` field of `FieldSample`).

| Wanted | Read from `E(t)` and the body's figure |
|---|---|
| Orbit and vector of motion | the mean of `E` over the body's size is the pull (the monopole of the same sum); `Orbit` and the propagator integrate it |
| Axial tilt, precession | the **conservative torque** `N = 3 eps_ijk E_jl I_lk`... on the body's permanent figure (`I` its inertia tensor), time-averaged |
| Rotation rate | the **dissipative torque**: the part of the response that lags `E`, from the body's complex Love number at each frequency of `E` |
| Tidal heating, circularisation, moon drift | the same lagged response, read as power (`-N . omega`) and as the equal and opposite torque on the orbit |
| Ocean and body tide height | the in-phase response (`k2`, `h2`) to `E` |

So there are **three pieces and no more**: (1) sources and the field at a point (exists: `gravity_field`, `gravity_tree`, GEN.2210 `sources(host, scale)`), (2) the body's state: orbit, spin vector, figure (mass object and Orbit), (3) the body's response: a complex Love number per frequency from its layers (new). Domain code (the air, the interior heat box, habitability) reads results and never rederives them.

## 2. Layering and recursion

```
        sources(host, scale)            GEN.2210: exact members, parent's other members as one point each,
                |                       neighbour systems, cell summaries (DB.155), smooth galaxy
                v
   gravity_field.evaluate / gravity_tree.field          pull, potential, tidal tensor E at a point
                |
                v
   tidal_forcing(body)  [GEN.2295]      E sampled along the body's Orbit over one beat period, in the body's
                |                       own frame, Fourier lines (frequency, tensor amplitude)
                |
        +-------+--------+
        v                v
   body_response     figure + spin state                body_response: complex Love number k(w) of the layer stack
   [GEN.2296/2297]   [MassObject, GEN.2294]             figure: principal moments, J2, C22, frozen or relaxed
        \                /
         v              v
        rotation_dynamics.torque(body, E)  [GEN.2298]   conservative + dissipative torque, power, reaction on orbit
                |
     +----------+-----------+---------------------+
     v          v           v                     v
  spin vector  tilt        heat, circularise,   propagator: the reaction on the orbit
  dL/dt = N    history     ocean tide           (a, e, i drift) enters the same step the galaxy uses
  [GEN.2301]   [GEN.2302]  [GEN.2299/2300]
```

The recursion is the one `gravity-library.md` already fixes. A moon's `sources` are its planet (exact), its planet's other moons (exact, near), the star (one point per level above), and the galaxy (cell summaries and smooth term). A planet's are its star's other planets, companion stars, and so on up. `tidal_forcing` takes `sources(body, scale)` and a body's `Orbit`; the same function serves a moon, a planet, a star in a pair (replacing `star_pair_tides`) and a star in a cluster, because nothing in it names a kind.

Dependencies run one way (the rule of `unified-objects`): Event > System > MassObject, Propagator > Orbit > relations. `tidal_forcing`, `body_response` and `rotation_dynamics` sit with the gravity library (many-body or field functions); `SpinState` and `Figure` sit on `MassObject` (functions of one body); `Orbit` holds the single period, mean motion, Hill and Roche definitions (GEN.2209, bundle B9) that `tidal_forcing` calls. Per-kind code (rocky mantle temperature, ice shell thickness, giant envelope structure) only **builds the layer stack** that `body_response` reads.

## 3. What the audit found (branch claude/project-thread-ekbfd8, 12-26)

**Motion.** Eight movers of a body's place at a time (`MassObject.advance`, `body_state.advance`, `store.advance_orbital_phases`, `store.advance_comet_orbits`, `Comet.update_orbital_state`, `system_tree.node_relative_au`, `body_positions.positions_at`, the JS twin); `MassObject.position_at` and `physics/propagator` (clockwork, secular, Wisdom-Holman, IAS15 class) are the destination and are owned by the engine thread (GEN.2159 to GEN.2163). Duplicates: 15 Hill, 6 Roche limit, 3 Roche lobe, 8 period and 4 periapsis definitions (B9 retires them; this work does not redo it but **calls** them and adds a guard, TEST.983).

**Spin and tilt.**
- `MassObject.spin_axis`, `spin_rate_rad_s`, `axial_tilt_from_state` read `physics.spin`; spin is written in 11 places for the period (`planet`, `star` x2, `comet`, `rogue` x2, `compact_remnant`, `system`, `planets` x2, `venus_spin`) and 17 for the axis, tilt written in 8. No one function owns "set the spin".
- Tilt of a free planet comes from `planets.settle_obliquity`: the secular theory of `obliquity_variation` (linear precession constant `alpha` from the star and the moons, nodal modes from Laplace-Lagrange, a **flag** for resonance overlap, then a draw from the flagged zone). It uses the moons only through `alpha`. It is a screen, not a history: the axis is never integrated, so Earth-without-Moon wanders 17 degrees in the linear estimate against 0 to 85 in the full studies (Laskar, Joutel and Robutel 1993; Lissauer, Barnes and Chambers 2012).
- Tilt of a locked or resonant body comes from `cassini_state` (the Cassini relation with `V` from the stored figure) and is a separate theory from the free one.
- `spin_torques.py:44` passes obliquity 0: the tidal torque on the spin has no obliquity damping, and no line of the tide with `m = 1`. The spin is a **scalar rate**, so the torque cannot turn the axis at all.
- No link from moon formation to tilt: `impact_satellites` and `giant_tilt` each add angular momentum by their own vector sum (`giant_tilt.tilt_deg` has the exact sum of `L_0 + f L`); `impact_spin` draws a scalar rate; none leaves a **vector** and a moon plane the others read. A moon's later outward drift (`moon_orbits`, `moon_history`) changes `alpha` over the age, yet tilt is judged once at the final orbit.
- Stars: `StellarObject` holds `rotation_period_hours` and `SPIN_UNITS` axis fields, set by `spin.star_rotation_period_hours` and, for close pairs, `star_pair_tides.spin_state`. Missing: a star's figure (oblateness, moment of inertia), its response to its **planets** (hot Jupiters spin up or slow their stars), and tilt kept as data for compact remnants beyond the black hole `a*`.
- Small bodies (`SmallBody`, belt members, comets, rogues): period and axis drawn, no figure, no tumbling.

**Tides and rheology.** The Love number is computed in five places: `tidal_rheology` (homogeneous sphere, complex rigidity, Andrade or Maxwell; GEN.954), `icy_tide` (shell on an ocean, membrane limit), `heavy_liquid_tide` and `ocean_tides._love_k2`, `tidal_heating` (fixed `k2` and `Q` for a gas giant), `star_pair_tides`. The tide's source geometry is computed in three: `tide_sources` (`<1/d^3>` and `<1/d^6>` means, no frequency), `tidal_heating.moon_tides_of`, `interior_heat.eccentricity_tide_w`. The torque (`spin_torques`), the heat (`tidal_heating.peale_power_w`, `interior_heat._tide_w`), the moon drift (`moon_orbits`) and the pair-star torque each hold their own copy of the constant-`Q` formula. A giant planet keeps a fixed `k2/Q` whatever the frequency, and a metallic-hydrogen or dilute-core interior has no layer of its own anywhere.

## 4. Design

### 4.1 Spin on every point of mass (GEN.2294)

`MassObject` gains a `SpinState`: the angular velocity vector (unit axis in the shared non-rotating frame and a rate, as `KinematicRecord` has them) and a `Figure`: principal moments `A <= B <= C` over `M R^2` (moment factor), the orientation of the principal axes, `J2` and `C22`, and whether the figure is **relaxed** (hydrostatic at the present spin) or **frozen** (kept from an earlier, faster state; `cassini_state.frozen_figure` already has the rule). The moment factor comes from the layer stack (`body_response`), not a per-kind table (`tidal_spin.moment_factor`). One method, `set_spin(axis, rate)`, is the only writer; the 28 loose writers become calls to it. A guard test (TEST.983) enumerates every `MassObject` subclass and fails if one can be saved without a spin record, and fails on any assignment to `rotation_period_hours`, `spin_axis_*` or `axial_tilt_deg` outside it. `axial_tilt_deg` becomes a derived read (`axial_tilt_from_state`, already there) for display and storage columns.

### 4.2 The tidal tensor along an orbit (GEN.2295)

`tidal_forcing(body, sources, orbit, spin)` samples `E(t)` from `gravity_field` at the body's centre on a grid fine enough for the highest line wanted (default 64 samples per orbit of the fastest source; the grid is the cheapest rule that is exact for the eccentricity, checked against `theta = 0`), rotates it into the body's figure frame with the spin, and takes its discrete Fourier lines. Each line is `(frequency, 3x3 complex amplitude)`; the zero-frequency line is the time mean. This replaces `tide_sources.g3`, `g6`, `rate_rad_s` and `kepler_mean_inverse_cube`: they are the mean of `|E|` and the beat rates of the lines, and the tests check that the old closed forms equal the lines for a circular and an eccentric two-body orbit and for the coplanar two-circle case (`2 E(m) / (pi (a + b) (a - b)^2)`). Nothing here is truncated in eccentricity or inclination: an inclined orbit, a source that moves, and a spin tilted to the orbit are all just a different `E(t)`. Cost: a few hundred field evaluations per body, cached on the orbit-and-spin key.

### 4.3 Response from layers, for every substance (GEN.2296, GEN.2297)

`body_response.love(body_layers, frequency)` returns the complex Love numbers `k2`, `h2`, `l2` of a **stack of layers** `(radius, density, bulk modulus K, complex rigidity mu(omega), viscosity)` with the radial equations of a self-gravitating compressible viscoelastic sphere (the six-variable Takeuchi-Saito system integrated with a propagator matrix; Sabadini and Vermeersen 2004; Tobie et al. 2005; Henning et al. 2009 for the rock side). Every substance is a choice of the layer's `mu(omega)` and `K`, set by what the layer is:

| Layer | `mu(omega)` | Source of the numbers |
|---|---|---|
| Cold rock, ice | elastic or Andrade, `tidal_rheology.rock_response`, `ice_response` | exists (GEN.954, GEN.1755) |
| Partly molten rock, mush | rigidity falling with melt (breakpoints at the rheological transition), viscosity of the melt | exists in `tidal_rheology`; GEN.1937 melt curve |
| Liquid rock, magma ocean | `mu = 0`, `K` from the silicate liquid | `melt_sulfur`, composition |
| Liquid iron, FeS, iron-snow core | `mu = 0`, liquid `K` | `core_heat`, `bulk_structure` |
| Water, ammonia-water ocean | `mu = 0`, liquid `K`; rings and ice shell on top | `water_layer`, `icy_tide` |
| High-pressure ice, ice VII | Andrade at its temperature | `icy_tide`, existing ice rows |
| Molecular H/He envelope | `mu = 0`, `K` from the EOS of `giant_interior` | exists |
| Metallic hydrogen, dilute or fuzzy core | `mu = 0`, `K` from the EOS, density from `giant_interior`; **plus** the dynamical term of 4.3.1 | `giant_interior`, GEN.2297 |
| A star's radiative core and convective envelope | `mu = 0`, polytrope of the star's structure; dynamical term as above | `star_pair_tides`, GEN.2297 |

The homogeneous-sphere formula of `tidal_rheology` is the one-layer limit and must come out of the new code to rounding (a test). The shell-on-ocean membrane of `icy_tide` is the two-layer limit (a test against the existing `h2 / (1 + h2 Lambda)` result). No Earth value is an input: Earth, Moon, Io, Europa, Mars, Jupiter and Saturn are **outputs checked** (TEST.984), as `tidal_rheology` already does for the Moon and Io.

**4.3.1 Fluid bodies and stars.** A body with no solid layer has `k2` set by its structure (the equilibrium tide, `k2` from the density profile; Jupiter near 0.59 from the structure, a polytrope n = 1 gives 0.26) and dissipates only by dynamical tides: inertial waves in the convective envelope, internal gravity waves at a radiative-convective boundary, and where a dilute or fuzzy core exists a resonance locking (Ogilvie and Lin 2004; Ogilvie 2014, a review; Fuller, Luan and Quataert 2016 for the locking). `Q'(omega)` then follows the frequency, not a constant, and low `Q'` appears only where a wave is excited. The first build takes the inertial-wave band from the convective envelope and the Rossby and thermal numbers of the structure and registers the efficiency of the wave excitation as a stand-in (tier educated guess from inferred physics, tweak L1 within the quoted range; the registry row is filed with the slice). It retires the fixed `k2/Q` of a gas giant in `tidal_heating` and the convective-envelope `Q'` of `star_pair_tides`.

### 4.4 One torque (GEN.2298)

For each line `k` of `E` and the body's Love number `k(omega_k)`, the induced quadrupole is `Q_k = (k2 R^5 / 3 G) E_k` and its lag is `arg k`. The three results of one call are:

- the **torque** on the body, `N = 3 sum_k eps . (E_k times the induced quadrupole)` plus the conservative figure torque `N_fig = 3 eps . (E_0 times I)`;
- the **power** dissipated, `P = - sum_k omega_k . ...`, which is the tidal heat of `interior_heat` (the heat box takes it as an input, as it does now);
- the **reaction** on the orbit: `-N` on the orbital angular momentum and `-P` less the spin energy change on the orbital energy, giving `da/dt`, `de/dt`, `di/dt` through the same Gauss equations the propagator's secular tier uses (`secular_rates`).

With a scalar spin and a circular orbit this reduces to `spin_torques.gravitational_torque` and `tidal_heating.peale_power_w` (tests hold the match to rounding) and for a body in a synchronous orbit with an eccentric orbit it reduces to Peale's eccentricity tide. The two things it adds, which the scalar code cannot, are the `m = 1` lines (tilted spin: obliquity damping and the heat of obliquity tides) and the lines of **several sources at once**, so a moon sees its planet's and the star's tide in the same call.

### 4.5 Spin, tilt and chaos (GEN.2301 to GEN.2303)

The state is the unit axis `s` and rate `omega` with `L = I . omega`. Over the age the generator integrates the **orbit-averaged** Euler equation `dL/dt = N_fig(E_0) + N_tide + N_impact`, with the orbit normal `n(t)` and its eccentricity given by the secular modes of the system (`System`, Laplace-Lagrange now in `secular_chain`; Kozai in `secular_rates`). The tiers are the propagator's:

0. **Adiabatic**: the axis precesses about `n` at `alpha cos eps` with `eps` constant (adiabatic invariant) when `alpha` is far from every mode `s_k`; the existing `obliquity_variation.analyse` is the screen (resonance overlap), kept as the flag.
1. **Cassini state**: a locked or resonant body is at the fixed point of the same averaged equation; `cassini_state.mode_tilt_rad` becomes the root of `dL/dt = 0` of this equation, not a second theory. Tidal dissipation drives the approach (the `m = 1` line damps `eps` to the Cassini value).
2. **Integrated**: a flagged (overlapping or chaotic) planet is integrated on the averaged equations with steps of one twentieth of the fastest precession, in a numba kernel; the tilt history is stored as min, max, and the chaotic share (`obliquity_min_deg`, `obliquity_max_deg` exist). This replaces the **draw from the flagged zone** with the zone the integration visits, which is why Earth-without-Moon, Mars and the 0 to 85 degree swings come out of the physics (a test against Laskar et al. 1993 and Lissauer et al. 2012 as validation, no tuning).

`alpha` is **a function of time**: moon formation (the moon-forming impact leaves a moon plane in the planet's equator and a spin vector from the angular-momentum sum, `giant_tilt.tilt_deg` generalised to every impact in GEN.2302), moon recession (`moon_history` per step), capture (irregular moons), loss, and a changing spin. So the Moon's tidal recession passes `alpha` through the resonance that governs Earth's history, and a moonless planet never does. The moons of a planet enter as torquers of the **same** equation, at each epoch of their history, not as the final `alpha` constant.

### 4.6 Multi-axis spin (GEN.2304): the recommendation

A rigid body's spin has three parts: the axis in space, the rate, and, for a body with three different principal moments, the **orientation of the body about that axis**. A body that spins about its major axis, the minimum-energy state, has one axis and one rate; this holds for every planet and moon, where the tide damps any wobble in a time of at most `tau ~ mu Q / (rho K3^2 R^2 omega^3)` (Burns and Safronov 1973). For a small, slow, stiff body this time can exceed the age: such bodies (many asteroids and comets: 1P/Halley, 2060 Chiron-type comets, Hyperion, and the tumbling asteroids 4179 Toutatis and 99942 Apophis) stay in **non-principal-axis rotation**, and their spin vector in space is not constant. Recommendation (decision card, option 1): store the spin vector and the principal moments for every body, and integrate the free rotation (Euler's equations, a quaternion for the orientation) only for bodies whose own damping time, computed from the same `body_response` and size, is longer than their age. No size cutoff is set by hand: the damping time decides. Planets, moons, and stars never tumble, by the same test.

### 4.7 Stars and compact remnants (GEN.2305)

A star is a `MassObject` like the rest: it has a spin, a figure from its structure (moment factor from its polytrope or the stellar model, `J2` from its spin, so its oblateness is physical), and it **receives** the tide of its planets and companions through the same `rotation_dynamics.torque`. Magnetic braking and the gyrochronology draw stay in `spin` (they are not gravity); the tidal part moves from `star_pair_tides` into the core. Compact remnants keep the angular momentum they were born with (neutron stars from the progenitor core, black holes a* as now) as a vector, with the figure of a neutron star or a white dwarf from `neutron_star_structure` and the white dwarf table.

## 5. Migration plan

**Rule:** a slice moves callers onto the core in the same change that adds it, or it does not merge (the repo's wiring-register rule); no old function stays beside the new one (no shims); each slice lists the functions it deletes.

| # | Slice | Items | Output? | Retires |
|---|---|---|---|---|
| 1 | Spin and figure on `MassObject`; one writer; guard test | GEN.2294, TEST.983 | none (same numbers) | 28 loose writers, `tidal_spin.moment_factor` per-kind table |
| 2 | `tidal_forcing` (tensor lines) beside `tide_sources` with equality tests, then `tide_sources` reads it | GEN.2295 | none | `tide_sources` geometry, `kepler_mean_inverse_cube` |
| 3 | `body_response` single layer and two layer limits equal to `tidal_rheology` and `icy_tide`; then solid layers; then liquid layers | GEN.2296 | none, then census | the five Love number sites |
| 4 | Giants and stars: dynamical tide | GEN.2297 | **epoch** | fixed `k2/Q` of giants and stars |
| 5 | `rotation_dynamics.torque` and its reaction on the orbit | GEN.2298 | none (limits) | `spin_torques` constants, `moon_orbits` drift formula, `peale_power_w` |
| 6 | Ports: spin and moon orbits; heat, circularisation, ocean tide; star pairs | GEN.2299, GEN.2300 | **epoch** | `body_spin`, `star_pair_tides` torque, `ocean_tides._love_k2`, `heavy_liquid_tide` k2 |
| 7 | Spin vector dynamics: averaged equation, tiers 0 to 2 | GEN.2301 | **epoch** | `settle_obliquity` draw, `chaotic_tilt` |
| 8 | Tilt history with moon formation, recession, capture; impacts as angular momentum vectors | GEN.2302 | **epoch** | `giant_tilt.tilt_after_merger_deg` private sum, `impact_spin` scalar draw becomes the vector |
| 9 | Cassini states from the same equation | GEN.2303 | **epoch** | `cassini_state` private relation, `settle_moon_tilts` draw |
| 10 | Tumbling | GEN.2304 | **epoch** | none |
| 11 | Stars and remnants | GEN.2305 | **epoch** | `star_pair_tides.spin_state` |
| 12 | Motion callers (the eight movers) onto `position_at` and the propagator; guard test for private period, Hill, Roche | GEN.2306, TEST.983 | owned by GEN.2159 to GEN.2163 | 8 movers |
| 13 | Validation suite | TEST.984 | none | |
| 14 | Paired census and epoch, on Boss's go after the 8.1 build | GEN.2307 | the one run | |
| 15 | Retire dead modules; docs | GEN.2308, DOC.136 | none | |

Slices 1, 2, 3 (solid), 5 and 12 are pure and need no census; slices 4 and 6 to 11 move output and wait for the single paired census and epoch (Boss: not to be run until his word after the 8.1 build). The slices are cut so each can be tested alone against the old code: a result that equals the old code to rounding in the limits where the old code is exact is the merge condition, and a number that moves is logged in the census report with the physical cause.

## 6. Coordination

- **GEN.2209 and GEN.2210 (B9, gravity library; `sources(host, scale)`)**: slice 2 and 5 call them; this work files no second library. Until GEN.2210 lands, `tidal_forcing` takes an explicit source list in the same shape.
- **GEN.2159 to GEN.2163 (engine, propagator, thread 3)**: orbit and motion callers are theirs; the reaction of a tide on the orbit (slice 5) enters their secular tier as a rate source.
- **The air model (physics/air_*.py)**: reads spin, tilt and tide results; the tilt history gives the seasonal range it already reads (`obliquity_min_deg`, `obliquity_max_deg`).
- **Class O molten worlds (PR 8002, GEN.2287 to GEN.2292)**: liquid-rock layers of slice 3 are the layer their tides need; one `body_response` serves both.
- **GEN.2144 cluster ages**: none, except that `sources` at cluster scale is the star case of 4.2.

## 7. Open questions (for Boss, as decision cards)

1. **Multi-axis spin.** Option 1 (recommended): spin vector everywhere, free rotation only where the body's own damping time exceeds its age (4.6). Option 2: vector only, no tumbling. Option 3: full rigid-body state (quaternion plus body-frame rates) for every body.
2. **Dynamical tide first build** (4.3.1). Option 1 (recommended): inertial waves in the convective envelope plus a registered efficiency stand-in, resonance locking later. Option 2: build resonance locking now. Option 3: equilibrium tide only.
