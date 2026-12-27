# planetgen/physics/surface_air.py

"""
The air of a body: the fixed point of its mixture, pressure, greenhouse and temperature (GEN.411, GEN.422;
docs/design/composition/surface-pressure-supply-law.md section "In the generator")
=========================================================================================================

The surface temperature depends on the air through the greenhouse, the air depends on the temperature through the freeze-out of its
condensable gases and the carbonate-silicate cycle, and the pressure depends on both. This module solves them together, in the order
GEN.422 fixes, repeating until the pressure and the temperature stop moving:

1. *Mixture.* The mixture draw (`mixture_draw.draw_mixture`) at the temperature and pressure of the step, over the element budget the
   interior has degassed (`surface_pressure.degassed_share` of each element's inventory) and the late accretion left (`surface_pressure.impact_inventory`, GEN.819: the carbon
   and nitrogen the leftover planetesimals brought and did not erode) less what the sinks take: the sulfate and sulfide sinks of the crust take sulfur
   (`sulfur_balance`, which the ocean then dissolves some of, `mixture_sinks`), and the carbonate cycle takes the carbon that weathering locks up at the
   temperature (`continental_weathering.pco2_bar`), the carbon of the impacts as well as the degassed.
2. *Pressure.* The moles of gas are an air mass, `P = g M_air / (4 pi R^2)`, and the gas that stays is what the light-gas escape
   (`mixture_escape`) leaves. The escape stays out until the fixed point has settled without it; it then takes its loss from the air that stands, the
   one left once the rest has frozen out (GEN.1933), and the fixed point goes on with the loss in it: the loss is worked from the fresh moles of every step, so it
   is never taken twice, and what leaves makes the heavier gases that are left freeze out again (`ESCAPE_FREEZE_PASSES`).
3. *Freeze-out.* What a gas holds above its saturation pressure at the surface temperature is condensate (an ocean, a cap): the
   column loses it, exactly, with the mean molar mass it leaves (`freeze_out`); the retention regime of the recipe (`d`) caps the
   total.
4. *Density and scale height* of what is left (`atmosphere_state.air_state`).
5. *Greenhouse and temperature* of what is left (`atmosphere_state.greenhouse_warming`).

The step is damped, in the logarithm of the pressure and in the temperature, and it stops at `TOLERANCE`. Every draw is made once, at
the start, and the mixture is replayed from the same seed at every step: the regimes of the recipe are drawn again at each step's
temperature (they depend on it), and kept from the `FREEZE_AFTER` th step on so that a regime on the edge of its gate cannot flip the
solution back and forth. A giant, a brown dwarf and an envelope have no surface: their reference level is `REFERENCE_PRESSURE_BAR`,
and the mixture there is drawn from the layer temperature of the body, not from the temperature the step solves, so the pressure is the
reference one at every step; the temperature is a fixed point like a rocky body's, because the haze the step's greenhouse is made under is the haze of
the temperature the step starts from (GEN.1716: one step stored a temperature that depended on where the solve began, 28 K at the median of 59 giants). The vapor over a melt or an ice sets its own pressure.

What it does not do: the magma-ocean epoch, the water the impacts brought (the hydrosphere's draw holds the body's water once, GEN.819), non-thermal escape of the heavy gases (the retention rows stand in), the seafloor
weathering of an ocean world, a tectonic switch of the heat loss, the helium-rain share of a giant's own heat (GEN.810: its temperature at the reference
level radiates the absorbed starlight and the cooling-law heat of `giant_draw.own_flux_w_m2`, GEN.816).
"""

from planetgen.generation.build_record import record_of
import math
from dataclasses import dataclass, field, replace

from scipy.optimize import brentq

from planetgen.physics import (
    ice_species, aerosols, albedo_color, atmosphere, atmosphere_state, clathrate_brine, climate_branches, cloud_albedo, climate_draws, constants, carbonate_buffer, continental_weathering, gas_equilibrium, gases, giant_draw, greenhouse, hydrosphere, impact_history, interior_heat, ionization, mixture_draw, orbits, runaway_history,
    mixture_escape, mixture_giant, mixture_rocky, moist_limit, photochemical_loss,
    melt_sulfur, mixture_sinks, mixture_subject, planet_type, radiation_field, radiogenic, saturation, starlight_aloft, sulfur_balance, surface_pressure, unit_registry, waterworld_carbon,
)
from planetgen import tuning
from planetgen.physics import star_age
from planetgen.generation import abundance_tier
from planetgen.generation.possibility_table import Subject
from planetgen.physics.atmosphere_recipes import RECIPES
from planetgen.physics.mixture_base import bracket
from planetgen.util import alive, draw

_kg_to_mearth = unit_registry.converter("kg", "Mearth")

# --- numerical ----------------------------------------------------------------------------------------------------------------

MAX_STEPS = 60
"""int: The most steps of the fixed point. A body that has not settled by then keeps its last step and says so (`Air.converged`)."""

ESCAPE_FREEZE_PASSES = 3
"""int: The most times the light gases of the standing air are tried again after what leaves has made the rest freeze out again (GEN.1933: a numerical limit; the second pass moves
what leaves by a part in a thousand for the air this was measured on)."""

ESCAPE_MIN_STEPS = 12
"""int: The fewest steps the light-gas escape pass gets after the air has settled without it (GEN.1594: `MAX_STEPS` ended a loop that settled on its last step with the escape never in the air, and the air was called converged)."""

FREEZE_AFTER = 8
"""int: From this step on the recipe draw of the last step is kept (the regimes can no longer flip)."""

DAMPING = 0.6
"""float: The share of each step taken (in ln P and in T) to start with; a variable whose change has the sign opposite to the last
one's (the solution has been overshot) has its share halved, down to `MIN_DAMPING`."""

MIN_DAMPING = 0.05

CREEP_STEPS = 8
"""int: The last steps of the temperature residual read for a creep at the end of the fixed point (`_creeps`; a solver setting, GEN.1718): one sign, each over `TOLERANCE_K`."""

CREEP_EXTENSION = MAX_STEPS
"""int: The steps a fixed point that reaches `MAX_STEPS` still creeping in one direction is given once, with its damping restored to `DAMPING` (a solver setting, GEN.1718). A swing early in the solve
halves the damping to `MIN_DAMPING`; an ice-albedo creep after it (the answers fall and the ice grows, one sign for dozens of steps) then moves 5 percent of the residual a step and had not reached its
snowball in `MAX_STEPS` (key 175 on the first Train 30 head: 236 K to 202 K in 60 steps, not settled). A solve that settles inside `MAX_STEPS` is not touched, nor is one whose root find found no steady state (`jump_found`: the stored air is the one just above the jump)."""

SLIDING_WINDOW = 12
"""int: The last steps of an unsettled fixed point read for a chatter (GEN.1344): twelve steps hold whole cycles of two, three, four and six."""

SLIDING_MIN_SWING_K = 10.0 * 0.1
"""float: The swing of the answers, K, over the window above which an unsettled fixed point is chattering (ten times `TOLERANCE_K`)."""

SLIDING_ITERATE_SHARE = 0.5
"""float: A chatter is an iterate that stays put (its range under this share of the answers' swing) while the answers swing across it."""

MAX_OCEAN_FLIPS = 4
"""int: How many times the ocean may freeze and thaw during the fixed point before the body is taken to cycle between the two. A world
on the edge of its liquid range has no state that is both (an ocean weathers the CO2 away and freezes; the ice leaves the CO2 to
build up and thaws), so it is solved as one that keeps its ocean: the weathering law is continuous in the temperature (Lehmer et al.
2020), and its own temperature dependence takes the weathering away where it is cold."""

ROOT_AFTER = 12
"""int: From this step on, an air whose temperature swings across its iterate (`_swings`) is solved by a root find of the temperature (`seek_root`, GEN.1718) and not by the damped step."""

SWING_STEPS = 8
"""int: The last steps of the temperature residual read for a swing (`_swings`; a solver setting, GEN.1718)."""

SWING_MIN_K = 1.0
"""float: The median size of the residual of a swing, K, above which the temperature is swinging and not settling (ten times `TOLERANCE_K`; a solver setting, GEN.1718)."""

ROOT_EVERY = 3
"""int: A swinging air looks for its bracket every this many steps (a bracket needs two starts the step answered on opposite sides, close together; a solver setting, GEN.1718)."""

ROOT_TRIES = 8
"""int: The most times a solve looks for the root of the temperature (a solver setting, GEN.1718)."""

ROOT_WIDENING_K = (0.5, 2.0, 8.0, 32.0)
"""tuple: The half widths, K, of the brackets tried around the last iterate when the starts the fixed point has seen do not bracket the root (the air has changed since: the escape of the light gases is in it; a solver setting, GEN.1718)."""

ROOT_XTOL_K = 1.0e-4
"""float: How close the root find brackets the temperature, K. The step map is as steep as 400 K per K at a carbon switch (GEN.1718), so a residual of `TOLERANCE_K` wants the iterate to 3e-4 K."""

JUMP_RECHECK_K = 0.01
"""float: The half width, K, of the bracket a root find tries first around the jump the one before it ended on (a numerical setting of the solver, derived: the jump does not move while the air swings across it)."""

ROOT_RESIDUAL_K = 1.0
"""float: The residual, K, the root find accepts at a bracket it has closed to `ROOT_XTOL_K`. The step has steps in it where a threshold of the draw is crossed (a mixture switches, a hydrate holds), sub-K at the largest measured (0.6 K at key 20, GEN.1718);
no temperature is its own answer closer than the step itself, so the root is that temperature. A jump of tens of K, or a pressure that is not its own answer, is not a root."""

ROOT_MAX_ITER = 60
"""int: The most iterations of the root find (each is two steps: the pressure follows the temperature; a solver setting, GEN.1718)."""

MAX_GAIN = 20.0
"""float: The most an extrapolated step may exceed the damped one (`_step`)."""

TOLERANCE_LN_P = 1e-3
"""float: The relative change of the pressure under which the fixed point has settled (the greenhouse solver's own noise, 0.01 K,
moves a carbonate-limited pressure by a few parts in 1e4)."""

TOLERANCE_K = 0.1
"""float: The change of the temperature (K) under which the fixed point has settled. The greenhouse closure's own fixed point stops at
1e-3 K between its steps, and in a wet air near the moist-greenhouse limit its steps contract by 0.98, so its answer is good to about
0.1 K and a tighter outer tolerance only follows its noise."""

AIRLESS_PRESSURE_BAR = 1.0e-12
"""float: The pressure the subject of an airless body's redox is built at (the mixture subject wants a positive one; the redox rows do not
read it)."""

MAX_EQUILIBRIUM_STALLS = 3
"""int: How many times the fixed point may step back after the gas equilibrium fails to converge (see `solve`)."""

VACUUM_PRESSURE_PA = 1.0
"""float: Below this pressure (Pa) the volcanic gas equilibrium does not converge (it is a solver of a dense gas, and a fixed point that
falls this far has no air to equilibrate); a body whose pressure falls here keeps only an exosphere, which is taken as airless. A
planetGen stand-in (tier T5, L0): the exosphere of Mercury or the Moon is 1e-10 Pa and under."""

MIN_ABSORBED_FLUX_W_M2 = 1.0e-30
"""float: A body in the dark absorbs no light, and the greenhouse closure wants a positive flux; its temperature is the background's."""

FIRST_PRESSURE_PA = 1.0e5
"""float: The pressure the first step's mixture is solved at (bar scale of the equilibrium; the fixed point moves it)."""

STORE_MIN_FRACTION = 1e-9
"""float: A gas below this mole fraction of the air is not kept (the pressure is the sum of the gases kept)."""

SATURATION_TOLERANCE = 1e-9
"""float: How far above its saturation pressure a gas may stand before the freeze-out takes it down."""

FREEZE_PASSES = 100
"""int: The most passes of the freeze-out over the condensable gases."""

# --- the design constants -----------------------------------------------------------------------------------------------------

IMPACT_CO2_CAP_BAR = 1.0
"""float: The most CO2 the air of a body with a water reservoir keeps through the late accretion, bar: the rest is held in the ground, the ocean or an ice
cap and is not eroded ([R3872] section 2.3 take 1 bar for the Earth and 3 for Mars). It sets only how much the later impacts erode, not
how much carbon the surface holds. Stand-in, tier 6, tweak level 1; registry row AM85."""

REFERENCE_PRESSURE_BAR = 1.0
"""float: The pressure of the reference level of a body with no surface: the 1 bar level that the radius and the temperature of a giant
refer to (Jupiter's equatorial radius is the 1 bar one). A convention, not a stand-in."""

GY_S = 3.15576e16
"""float: One billion Julian years, s."""

UNKNOWN_OXIDIZED_SHARE = 0.5
"""float: The share of the sulfur taken to be oxidized at the first step, before there is a gas to read it from (`sulfur_balance.oxidized_share_of`
reads the previous step's gas from the second step on). A starting guess of the fixed point, not a stand-in: it changes only the first step."""

LONG_LIVED_FLUX_FRACTION = 0.5
"""float: A body whose interior still carries this share of the heat flow of the Earth twin out of its surface is geologically alive
(the redox of its mantle has moved on to the later upper mantle's: `mixture_rocky.draw_redox`). Stand-in (tier: educated guess from
inferred physics, tweak level L0)."""

RELATIVE_HUMIDITY = 0.77
"""float: The relative humidity of the air over a surface with water (the fixed value of [R2848], 0.77, the Earth's
mean; tier: verified, tweak level L0): the water vapor stands at this share of its saturation pressure while the ocean or ice lasts."""

ICE_VAPOR_FORMULAS = ("CO", "CH4")
"""tuple: The ices of the body's bulk composition whose vapor the air carries (GEN.1675): carbon monoxide and methane, each standing at its saturation pressure over its own ice while the surface is under the ice's triple point
(`ICE_HUMIDITY`). Water's ice and ocean are `RELATIVE_HUMIDITY`'s; the other ices (CO2, NH3, SO2, HCN) stand at pressures under 1e-9 Pa at the temperatures where they are solid, or have no entry in `ice_species.FIELD_OF`'s
curves, and N2 is left to its own item."""

ICE_HUMIDITY = 1.0
"""float: How near its saturation pressure the vapor of a surface ice stands: at it, over the pure ice (tier: inferred physics, tweak level L0). A mixed ice (methane in nitrogen ice) holds its vapor lower by its activity,
which the model does not carry."""

GIANT_FAMILIES = ("giant", "brown-dwarf", "hot-jupiter", "envelope")
"""tuple: The families with a reference level and no surface."""

VAPOR_FAMILIES = ("lava", "frost")
"""tuple: The families whose pressure is the vapor pressure of the surface (`MixtureDraw.pressure_bar`)."""


# --- the result -----------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Setting:
    """
    What the fixed point needs of a body.

    Attributes:
        gravity_m_s2, radius_m (float): The surface gravity and the radius.
        mantle_kg (float): The mass of the mantle that holds the delivered volatiles.
        released_j (float): The heat the interior has carried out (`interior_heat.Heat.released_j`); 0 for a body with no interior.
        heat_flux_w_m2 (float): Its heat flow now (the outgassing flux of the carbonate balance).
        ocean_cover (float): The share of the surface a liquid ocean could cover (`hydrosphere`'s hypsometry), 0 for none.
        water_kg (float): The water at the surface (ocean, ice, the part of the mantle's that the surface holds), the reservoir the water
            vapor of the air stands in contact with.
        absorbed_flux_w_m2 (float): The starlight the surface absorbs, averaged over the sphere (`greenhouse.absorbed_flux_w_m2`).
        internal_flux_w_m2 (float): The body's own heat flux, radiated with the absorbed starlight: a giant's at its reference level
            (`giant_draw.own_flux_w_m2`, GEN.816), and the heat flow of the interior and the tides of a body with a surface (`own_heat_w_m2`,
            GEN.1111 for a body with no star, GEN.1932 for every one).
        age_gy (float): The body's age (its star's, or its own host's when it has no star), Gy: the span the degassed sulfur arrived over. Required: a setting with no age is refused (GEN.1956).
        released_at_seal_j (float): The heat the interior had carried out by `waterworld_carbon.SEAL_TIME_GY` (or the body's age, if younger):
            what has degassed into the closed system of a world whose ocean seals the seafloor.
        mantle_water_kg (float): The water the mantle holds (the bulk water less the surface's); volcanoes bring up at most
            `tuning.MANTLE_OUTGAS_SHARE` of it, and the air draw takes no more hydrogen than that (GEN.837); infinity for a setting that
            does not say.
        bulk_water_fraction (float): The water mass fraction of the whole body (an icy body, from `hydrosphere.ICY_MIN_WATER_FRACTION`,
            holds guest gases in the cages of its ice skin).
        subject_of (callable): `(ts_k, pressure_bar, ocean_present, long_lived_geology) -> Subject` of the mixture draw.
        giant (bool): The body has no surface (a giant).
        haze_draws (HazeDraws or None): The body's haze draws (`aerosols.draw_haze_draws` of `aerosols.haze_stream_of`), `None` for a setting
            whose air makes no haze (the haze takes sunlight aloft, GEN.851).
        star_temperature_k (float or None): The star's effective temperature, whose blackbody the haze's share of the sunlight is weighted by.
        hottest_star_k (float or None): The effective temperature of the hottest star that lights the body (`hottest_star_k`), which the starlight's part of the surface's heat cannot pass
            (`star_limit_k`, GEN.1957); `None` for a body no star lights and a setting built by hand, which have no such limit.
        far_uv (FarUv or None): The far-ultraviolet light the body is under (`aerosols.far_uv_of`), which limits the methane the haze is made of (GEN.982).
        starlight_w_m2 (float): The starlight at the body's orbit (`greenhouse.absorbed_flux_w_m2` takes the albedo off it); used only with `albedo_law`.
        cloud_law (CloudLaw or None): The cloud terms of the albedo of a body with surface water (GEN.974, `cloud_albedo`): added to the ice law's albedo at each step that has a
            liquid ocean. `None` for a body without them (a setting built by hand).
        albedo_law (IceAlbedoLaw or None): The Bond albedo as a function of the surface temperature of a body with surface water (GEN.972,
            `climate_branches`): each step of the fixed point takes its absorbed flux at the albedo of the last step's temperature. `None` holds the
            albedo in `absorbed_flux_w_m2`, as a dry body, a giant and a setting built by hand do.
        late_accreted_percent (float or None): The mass accreted after the last giant impact, percent of the body's mass, when the system's own belts have set it (GEN.1493,
            `generation/late_accretion.py`); `None` takes the law's draw (`impact_history.late_accreted_fraction`).
        orbital_speed_ms (float or None): The speed of the body round its star, m/s, which sets how hard the leftover planetesimals hit
            (`impact_history.impact_speed_ms`); `None` for a body with no star, which takes no late accretion (GEN.819).
        ice_kg (dict or None): The mass of each surface ice of `ICE_VAPOR_FORMULAS` the body holds (formula -> kg, from its `ice_<formula>_mass_fraction`), the reservoirs whose vapor the air carries (GEN.1675); `None` or empty for
            a body with none, a giant and a setting built by hand.
        cycle_share (float): The share of bodies of its kind whose carbon-cycle constants a Class M abundance tier draws from the part of their ranges nearest the Earth's balance (`abundance_tier.cycle_share`, GEN.1720); 0 outside a tier.
        steam_possible (bool): Whether the body can hold its water as steam: its effective flux (the starlight and its own heat) is past the runaway
            greenhouse limit (`orbits.runaway_limit_flux`, GEN.2013, GEN.1329). Under the limit a hot steam air radiates the steam limit of about 280 W/m2, more
            than the body absorbs, and cools, so a body with water is held under the moist limit of its air (`moist_limit.limit_k`, GEN.1579). True for a setting built by hand, as it was before GEN.1329.
    """

    gravity_m_s2: float
    radius_m: float
    mantle_kg: float
    released_j: float
    heat_flux_w_m2: float
    ocean_cover: float
    water_kg: float
    absorbed_flux_w_m2: float
    released_at_seal_j: float
    subject_of: object
    age_gy: float
    mantle_water_kg: float = math.inf
    bulk_water_fraction: float = 0.0
    giant: bool = False
    internal_flux_w_m2: float = 0.0
    haze_draws: object = None
    star_temperature_k: object = None
    hottest_star_k: object = None
    far_uv: object = None
    starlight_w_m2: float = 0.0
    albedo_law: object = None
    orbital_speed_ms: object = None
    cloud_law: object = None
    steam_possible: bool = True
    late_accreted_percent: object = None
    ice_kg: object = None
    cycle_share: float = 0.0

    def albedo_at(self, temperature_k, ocean=True):
        """The Bond albedo of the step at `temperature_k`: the ice law's (GEN.972) plus the cloud's (`cloud_albedo`, GEN.974, nil with no liquid ocean at the step), held under
        `cloud_albedo.MAX_ALBEDO`; `None` for a body that holds the albedo it drew."""
        if self.albedo_law is None:
            return None
        albedo = self.albedo_law.albedo(temperature_k)
        if self.cloud_law is not None:
            albedo = min(albedo + self.cloud_law.shift(temperature_k, ocean), max(albedo, cloud_albedo.MAX_ALBEDO))
        return albedo

    def absorbed_flux_at(self, temperature_k, ocean=True):
        """The starlight the surface absorbs when its mean temperature is `temperature_k`: `absorbed_flux_w_m2` for a held albedo, else the flux at the
        albedo the ice law and the cloud give that temperature (GEN.972, GEN.974), floored as the held one is."""
        if self.albedo_law is None:
            return self.absorbed_flux_w_m2
        return max(greenhouse.absorbed_flux_w_m2(self.starlight_w_m2, self.albedo_at(temperature_k, ocean)), MIN_ABSORBED_FLUX_W_M2)

    @property
    def area_m2(self):
        return 4.0 * math.pi * self.radius_m ** 2

    @property
    def radiated_flux_w_m2(self):
        """What the body radiates in balance: the starlight it absorbs and its own heat flux."""
        return self.absorbed_flux_w_m2 + self.internal_flux_w_m2

    @property
    def effective_temperature_k(self):
        return greenhouse.effective_temperature_k(self.radiated_flux_w_m2)


@dataclass(frozen=True)
class Air:
    """
    The solved air.

    Attributes:
        mixture (MixtureDraw): The last step's mixture draw (`family`, `drawn`, `redox_diw`, the recipe).
        partials_pa (dict): Gas-table formula -> partial pressure at the surface, Pa, after the freeze-out (only the gases kept).
        pressure_pa (float): Their sum.
        temperature_k (float): The surface temperature.
        warming (Warming or None): The greenhouse of the last step (`None` for a body with no air).
        haze (Haze): The haze the last step took sunlight aloft with (`aerosols.NO_HAZE` for none).
        state (AirState or None): The density, mean molar mass and scale height.
        condensed_kg (dict): Formula -> the mass the freeze-out took out of the air, kg (the ocean and the caps).
        steps (int): The steps taken.
        albedo (float or None): The Bond albedo of the last step (GEN.972: the ice law at the temperature before it); `None` for a setting that holds its albedo.
        converged (bool): The pressure and the temperature settled to `TOLERANCE_LN_P` and `TOLERANCE_K`.
        ocean_present (bool): The last step's ocean flag.
        constants (dict): The design constants drawn (the efficiencies, the cycle's draws, the sulfur lifetimes, the skin of ice).
        retention_cap_pa (float or None): The most pressure the retention regime of the recipe (`d6`) lets the air keep, Pa; `None` for no cap. The life stage keeps the
            oxygen it adds inside it (`biogenic_oxygen.apply`, GEN.1340).
        knee (bool): The air did not settle and `temperature_k` is the knee its answers chatter across (`sliding_temperature`, GEN.1344), not the last answer.
        co2_sink (CarbonSink or None): The carbon sink of the last step (GEN.1309 A); `None` for a body whose air had no carbon to weather.
        late (dict): The carbon and nitrogen the late accretion left, atoms per 100 g of mantle (`_late_accretion`); what `generation/late_accretion.py` compares a new late accretion to.
        late_state: The state of the ambient stream where the late accretion's draws began (`late_accretion_moves` draws them again).
        degassed (dict): The carbon and nitrogen the last step's volcanoes gave the surface, atoms per 100 g of mantle: the scale `late` is small or large against.
        ceiling_k (float or None): The hottest surface this air may have, K: the half-ionization temperature of its main gas at its pressure (`ionization.ceiling_k`, GEN.1580); `None` for no air.
        jump (bool): The step map jumps across the iterate (the answers on one side of a temperature are warmer than it, on the other cooler, with nothing between: no steady state, GEN.1718); the air is the one the formation
            branch approaches from, the one just above the jump (the body cooled from its formation), and `temperature_k` is that temperature.
        entry_state: The state of the ambient stream when `solve` began, before it drew the design constants, the seed and the late accretion. Solving again from it with another start temperature (`air_branches.other_branch`, GEN.1646) repeats every draw, so the second climate branch of a world holds the same inventory as the first.
    """

    mixture: object
    partials_pa: dict
    pressure_pa: float
    temperature_k: float
    warming: object
    state: object
    condensed_kg: dict
    steps: int
    converged: bool
    ocean_present: bool
    constants: dict = field(default_factory=dict)
    haze: object = aerosols.NO_HAZE
    albedo: object = None
    retention_cap_pa: object = None
    knee: bool = False
    co2_sink: object = None
    late: dict = field(default_factory=dict)
    degassed: dict = field(default_factory=dict)
    late_state: object = None
    ceiling_k: object = None
    jump: bool = False

    @property
    def at_ceiling(self):
        """Whether the air's own warming asked for more than `ceiling_k` and was held at it (GEN.1580): a mistake of the model to explain, never a state to keep."""
        return self.warming is not None and self.ceiling_k is not None and self.warming.surface_temperature_k > self.ceiling_k
    entry_state: object = None

    @property
    def greenhouse_factor(self):
        """`G = (T_s / T_e)^4 - 1` of the solved air (0 for none)."""
        return 0.0 if self.warming is None else self.warming.factor


# --- freeze-out -----------------------------------------------------------------------------------------------------------------

def saturation_limit_pa(formula, temperature_k):
    """The most `formula` can stand at over a surface of `temperature_k`, Pa: its saturation pressure; infinite above its critical
    point and for a gas with no curve."""
    if not saturation.has(formula):
        return math.inf
    return saturation.pressure_pa(formula, temperature_k)


def _moles_at_partial(limit_pa, a, mass, rest_moles, rest_weight):
    """The moles of a gas (molar mass `mass`) for which its partial pressure in the column is `limit_pa`, the other gases being fixed:
    the positive root of `a M n^2 + (a W - p) n - p N = 0` (`a = g / A`, `W` and `N` the weight and moles of the rest)."""
    b = a * rest_weight - limit_pa
    discriminant = math.sqrt(b * b + 4.0 * a * mass * limit_pa * rest_moles)
    return (discriminant - b) / (2.0 * a * mass) if b <= 0.0 else 2.0 * limit_pa * rest_moles / (discriminant + b)


def _ices_at(ice_moles, temperature_k):
    """The surface ices (formula -> moles) that are solid at `temperature_k`, under their triple point: above it the ice is gone (liquid, or all vapor), and the surface holds no reservoir to stand in contact with (GEN.1675)."""
    return {formula: count for formula, count in ice_moles.items()
            if count > 0.0 and saturation.has(formula) and temperature_k < saturation.triple_point_k(formula)}


def freeze_out(moles, gravity_m_s2, area_m2, temperature_k, reservoirs=None):
    """
    The air that stands over a surface once the gases above their saturation pressure have condensed and the gases in contact with a
    reservoir have come to their vapor pressure.

    A hydrostatic well-mixed column has the pressure `P = g M / A` and a gas the partial pressure `x_i P`. A gas that stands above its
    saturation pressure `p_sat` loses moles until `x_i P = p_sat`, which changes the mean molar mass and so the partial pressures of the
    rest; a gas in contact with a reservoir (the water of an ocean or an ice cap) is brought to `humidity * p_sat` from either side,
    taking moles from the reservoir while it lasts. Each is set in turn by the positive root of the quadratic its condition makes
    (`_moles_at_partial`) until none moves; a gas with no saturation curve, or above its critical temperature, is left alone, and a
    gas in contact with a reservoir there takes the whole reservoir.

    Args:
        moles (dict): Formula -> moles of the gas in the column.
        gravity_m_s2, area_m2 (float): The surface gravity and the area.
        temperature_k (float): The surface temperature.
        reservoirs (dict, optional): Formula -> `(humidity, moles in the reservoir)`.

    Returns:
        tuple: `(moles left, net moles condensed, moles left in the reservoirs)`: the first two by formula (a gas the reservoir fed has a
        negative net), the last a dict by reservoir formula.
    """
    reservoirs = dict(reservoirs or {})
    left = {formula: count for formula, count in moles.items()}
    for formula in reservoirs:
        left.setdefault(formula, 0.0)
    start = dict(left)
    a = gravity_m_s2 / area_m2
    mass = {formula: gases.gas(formula).molar_mass for formula in left}
    limits = {formula: saturation_limit_pa(formula, temperature_k) for formula in left}
    available = {formula: moles_ for formula, (_, moles_) in reservoirs.items()}
    for _ in range(FREEZE_PASSES):
        moved = 0.0
        for formula in sorted(left):
            limit = limits[formula]
            humid = formula in reservoirs
            if limit == math.inf:
                if humid and available[formula] > 0.0:
                    left[formula] += available[formula]
                    available[formula] = 0.0
                    moved = 1.0
                continue
            target = reservoirs[formula][0] * limit if humid else limit
            total = math.fsum(left.values())
            weight = math.fsum(left[f] * mass[f] for f in left)
            if total <= 0.0:
                if humid and available[formula] > 0.0:       # GEN.1675: an empty column over a reservoir (a cold body's ice with no gas yet) fills with its vapor to the target, the reservoir allowing
                    new = min(target / (a * mass[formula]), available[formula])
                    left[formula] = new
                    available[formula] -= new
                    moved = 1.0
                continue
            partial = left[formula] / total * a * weight
            too_much = partial > target * (1.0 + SATURATION_TOLERANCE)
            too_little = humid and available[formula] > 0.0 and partial < target * (1.0 - SATURATION_TOLERANCE)
            if not (too_much or too_little):
                continue
            new = _moles_at_partial(target, a, mass[formula], total - left[formula], weight - left[formula] * mass[formula])
            if new > left[formula]:
                if not humid:
                    continue
                new = left[formula] + min(new - left[formula], available[formula])
                available[formula] -= new - left[formula]
            else:
                if humid:
                    available[formula] += left[formula] - new
            moved = max(moved, abs(new - left[formula]) / max(left[formula], 1.0e-300))
            left[formula] = new
        if moved < 1.0e-12:
            break
    condensed = {formula: start[formula] - left[formula] for formula in left}
    return left, condensed, available


# --- the solution ----------------------------------------------------------------------------------------------------------------

def _level_partials(mole_fractions, temperature_k):
    """
    The partial pressures (Pa) of an air with no surface at its reference level, `REFERENCE_PRESSURE_BAR`, where that level has `temperature_k` (GEN.1938). The mixture of a giant is quoted for a
    thinner and warmer layer than the one that is stored (`mixture_giant.LAYER_PRESSURE_BAR` at the subject's layer temperature), so each gas with a saturation curve is held to what the stored
    level carries (`mixture_giant.held_at_level`) and the gases under their curve fill the rest. The pressures sum to the reference pressure.
    """
    pressure_pa = REFERENCE_PRESSURE_BAR * 1.0e5
    return {formula: share * pressure_pa for formula, share in mixture_giant.held_at_level(mole_fractions, temperature_k, REFERENCE_PRESSURE_BAR).items()}


def _kept(partials_pa, pressure_pa):
    """The partial pressures an air stores: those of at least `STORE_MIN_FRACTION` of `pressure_pa`."""
    floor = pressure_pa * STORE_MIN_FRACTION
    return {formula: partial for formula, partial in partials_pa.items() if partial >= floor and partial > 0.0}


def liquid_ocean(ocean_cover, temperature_k, pressure_pa):
    """Whether a surface with water that could cover `ocean_cover` of it has a liquid ocean: between the freezing point and the critical
    point of water, and under at least its vapor pressure (above the boiling point at the pressure there is none)."""
    if ocean_cover <= 0.0 or not surface_pressure.LIQUID_WATER_K[0] <= temperature_k < surface_pressure.LIQUID_WATER_K[1]:
        return False
    return saturation.pressure_pa("H2O", temperature_k) <= pressure_pa


def _weathers(setting, water_left, temperature_k):
    """Whether silicate weathering takes carbon at this step: the body has surface water that has not all gone to vapor, and its surface is
    under the critical temperature of water. The cold side is not gated: the weathering law falls off exponentially with the temperature
    (`continental_weathering.pco2_bar`), and a hard gate at the freezing point would make the carbon of a frozen world jump to all that
    has been degassed in one step instead of building up until it thaws. The land it works on shrinks with the ice cover instead (`_weathering_land`, GEN.1697)."""
    return (not setting.giant and setting.ocean_cover > 0.0 and water_left > 0.0
            and temperature_k < surface_pressure.LIQUID_WATER_K[1])


def _weathering_land(setting, temperature_k):
    """
    The share of the surface continental weathering works on at `temperature_k` (GEN.1697): the wet land (`surface_pressure.weathering_land_share`, GEN.2099: the sea waters the land and less land is rained on harder, so the share does not follow the land) less what the ice has covered, by the ice share of the body's own
    albedo law (`climate_branches.IceAlbedoLaw.ice_fraction`, the one that sets its albedo at that temperature). Under a global ice sheet there is no rain on bare rock, so the volcanic CO2
    builds up and melts it [R5259]. A body with no ice law keeps its whole land.
    """
    land = surface_pressure.weathering_land_share(1.0 - setting.ocean_cover, setting.ocean_cover)
    if setting.albedo_law is None:
        return land
    return land * (1.0 - setting.albedo_law.ice_fraction(temperature_k))


ICE_CUT_GASES = ("N2",)
"""tuple: The dissolved gases the sea's ice cover cuts off from the air (GEN.1834): nitrogen, which is in every air, is taken only by the open water, the share of the ocean the ice has not
covered at that temperature (`climate_branches.IceAlbedoLaw.ice_fraction`, the law that sets the albedo and the weathering land). A frozen sea holds none of the air's nitrogen and a warm
one the whole of its column, with no step between them for the temperature solve to rest on (a step at 273.15 K left the first air of a seeded body with no steady state). The sulfur
gases (GEN.757) keep the whole column at every temperature."""


def _open_water_share(setting, temperature_k):
    """The share of the ocean the ice has not covered at `temperature_k` (`climate_branches.IceAlbedoLaw.ice_fraction`, the law of the albedo and of `ICE_CUT_GASES`); 1 for a body with no ice law."""
    return 1.0 if setting.albedo_law is None else 1.0 - setting.albedo_law.ice_fraction(temperature_k)


def _stand(moles, setting, temperature_k, reservoirs, ocean):
    """`(left, condensed, remaining)`: the gases of a column that stand once they have frozen out (`freeze_out`) and, over an ocean, once it has dissolved its share (`_dissolve`);
    `condensed` holds what froze or dissolved, `remaining` the moles left in the reservoirs."""
    left, condensed, remaining = freeze_out(moles, setting.gravity_m_s2, setting.area_m2, temperature_k, reservoirs or None)
    if ocean:
        left, dissolved = _dissolve(left, temperature_k, setting)
        for formula, moles_ in dissolved.items():
            condensed[formula] = condensed.get(formula, 0.0) + moles_
    return left, condensed, remaining


def _dissolve(moles, temperature_k, setting):
    """`moles` (formula -> moles in the column) less the gases an ocean of all the surface water dissolves (Henry's law,
    `mixture_sinks.remaining_fraction`: the sulfur gases, GEN.757, and the nitrogen, GEN.1834), and the moles each lost. The nitrogen is taken by the open water only
    (`ICE_CUT_GASES`); a body with no ice law (`setting.albedo_law` None) has an open sea."""
    column_kg_m2 = setting.water_kg / setting.area_m2
    open_share = _open_water_share(setting, temperature_k)
    left, dissolved = dict(moles), {}
    for formula in mixture_sinks.DISSOLVED_GASES:
        if left.get(formula, 0.0) > 0.0:
            column = column_kg_m2 * open_share if formula in ICE_CUT_GASES else column_kg_m2
            air_molar_mass = math.fsum(n * gases.gas(f).molar_mass for f, n in left.items()) / math.fsum(left.values())     # GEN.2012: the air's mean, not the gas's own
            kept = mixture_sinks.remaining_fraction(formula, temperature_k, setting.gravity_m_s2, column, air_molar_mass)
            dissolved[formula] = left[formula] * (1.0 - kept)
            left[formula] *= kept
    return left, dissolved


_STORED_OF = {gases.stored(name).formula: name for name in atmosphere.SPECIES}
"""dict: Gas-table formula -> the stored species name of the ten the planet stores (`atmosphere.SPECIES`)."""


def _hold_in_hydrate(partials_pa, temperature_k, setting, skin_m, standing=()):
    """
    `partials_pa` less what the water cages of an icy cold body's ice skin hold (`clathrate_brine.hydrate_hold_pa`, GEN.762): a body
    with at least `hydrosphere.ICY_MIN_WATER_FRACTION` of its mass in water whose surface is under the ice point holds the guest gases
    that stand above their dissociation pressure, in a skin of `skin_m` metres of ice. A gas that stands over a surface ice of its own (`standing`, GEN.1675: the carbon monoxide and methane of a frost)
    is held at that ice's saturation pressure: the skin's cages fill from the frost and take nothing from the air that stands over it.
    """
    if setting.bulk_water_fraction < hydrosphere.ICY_MIN_WATER_FRACTION or temperature_k >= clathrate_brine.ICE_POINT_K:
        return partials_pa
    listed = {_STORED_OF[formula]: pressure for formula, pressure in partials_pa.items() if formula in _STORED_OF and formula not in standing}
    held = clathrate_brine.hydrate_hold_pa(listed, temperature_k, setting.gravity_m_s2, skin_m)
    return {formula: pressure - held.get(_STORED_OF.get(formula), 0.0) for formula, pressure in partials_pa.items()}


PHOTOCHEMICAL_MIN_K = 230.0
"""float: The surface temperature, K, at the middle of the ramp (`PHOTOCHEMICAL_RAMP_K` wide) from which the star's light takes the ammonia and methane out of a rocky air (GEN.1732). Under it the two are held in ices, hydrates and lakes that resupply the air faster than the light takes them (the methane of Titan's air stands against its photolysis that way), so the air keeps what the equilibrium stored. [Stand-in 6.301 PC5, tier T7, tweak L1.]"""

PHOTOCHEMICAL_RAMP_K = 30.0
"""float: The width, K, of the ramp from no loss to the whole loss, centered on `PHOTOCHEMICAL_MIN_K`. The loss is a blend of the air the light leaves and the air it does not touch, by a share that goes from 0 to 1 over the ramp, so the temperature the fixed point
solves has no step in it (a step at 230 K held the iterate on the edge: the loss on above it warms the air under it, and the air under it, without the loss, warms back, the no-steady-state of GEN.1718). [Stand-in 6.301 PC5, tier T7, tweak L1.]"""


def _photolysed(partials_pa, setting, temperature_k):
    """
    The air of a rocky body after the star's far ultraviolet has worked on its ammonia and methane for the body's age (`photochemical_loss.lose`, GEN.1732): what the equilibrium stored is the inventory the body's volcanoes and comets gave over its age,
    and the light leaves of it what a source of that inventory over the age stands at against the photolysis rate, at most all of it; what is lost leaves nitrogen and carbon dioxide. The air is the blend of the air as it was and the air after the loss, by a share of the loss that rises from 0 to 1 across
    `PHOTOCHEMICAL_RAMP_K` around `PHOTOCHEMICAL_MIN_K`, so each gas moves by a share of what the loss takes and moles are kept. A giant, a body with no star's light (`far_uv` None), an air with no ammonia or methane, and an air under the ramp are returned as they were. The loss is part of the air each step of the fixed
    point, so the greenhouse of the gases it leaves is the one the temperature is solved with.
    """
    if setting.giant or setting.far_uv is None or not setting.age_gy:
        return partials_pa
    share = min(1.0, max(0.0, (temperature_k - PHOTOCHEMICAL_MIN_K) / PHOTOCHEMICAL_RAMP_K + 0.5))
    if share <= 0.0 or not any(partials_pa.get(formula, 0.0) > 0.0 for formula in photochemical_loss.PHOTOLYSED):
        return partials_pa
    after = photochemical_loss.lose(partials_pa, setting.gravity_m_s2, setting.age_gy * GY_S, setting.far_uv, setting.star_temperature_k)
    if share >= 1.0:
        return after
    return {formula: (1.0 - share) * partials_pa.get(formula, 0.0) + share * after.get(formula, 0.0) for formula in dict.fromkeys([*partials_pa, *after])}       # in the order the gases are given: a set would order them by the process's hash seed, and the sums over this air would add in that order


def _damped(damping, residual, previous, tolerance):
    """The damping of one variable after a step: halved (down to `MIN_DAMPING`) when the change has the sign opposite to the last one's
    (the solution was overshot) by more than the tolerance, so noise under the tolerance does not slow the others."""
    if residual * previous < 0.0 and abs(residual) > tolerance:
        return max(MIN_DAMPING, 0.5 * damping)
    return damping


def _step(damping, residual, history):
    """
    The step of one variable: the damped residual, or, when the last three residuals fall by the same ratio each (a creep toward the
    solution, as when the water vapor and the temperature feed each other), the damped step times `1 / (1 - q)` for that ratio `q`,
    the distance of a geometric series to its limit, at most `MAX_GAIN` times. A residual that does not shrink by a steady ratio (a
    swing, noise, a drift away) is never extrapolated.

    Args:
        damping (float): The damping of the variable.
        residual (float): The residual at the variable (`f(value) - value`).
        history (list): The residuals of the steps before, oldest first (the last two are used).
    """
    plain = damping * residual
    if len(history) < 2 or 0.0 in history[-2:] or residual == 0.0:
        return plain
    first, second = history[-2:]
    q_before, q = second / first, residual / second
    if not (0.0 < q_before < 1.0 and 0.0 < q < 1.0):
        return plain
    if not 0.7 <= (1.0 - q_before) / (1.0 - q) <= 1.4:
        return plain
    return plain * min(MAX_GAIN, 1.0 / (1.0 - q))


def _creeps(residuals):
    """Whether the last `CREEP_STEPS` residuals of the temperature all have one sign and are over `TOLERANCE_K` (the iterate runs away from where it began in one direction, not round a fixed point: `_swings` is the other case)."""
    last = residuals[-CREEP_STEPS:]
    return len(last) == CREEP_STEPS and (all(r > TOLERANCE_K for r in last) or all(r < -TOLERANCE_K for r in last))


def _swings(residuals):
    """Whether the last `SWING_STEPS` residuals of the temperature have both signs, each at least twice, and are not small (the iterate goes round the fixed point, whatever the period; a creep has one sign and a settling is small)."""
    last = residuals[-SWING_STEPS:]
    if len(last) < SWING_STEPS:
        return False
    positive = sum(1 for r in last if r > 0.0)
    return 2 <= positive <= len(last) - 2 and sorted(abs(r) for r in last)[len(last) // 2] > SWING_MIN_K


def _copy_state(state):
    """A copy of what the steps leave to the next (`solve`'s `st`), so a step can be run without moving it."""
    return {**state, "sink_record": dict(state["sink_record"])}


class _NoRoot(Exception):
    """The root find of the temperature has nothing to bracket, or a step of it ended the air (airless, or the equilibrium stalled)."""


def sliding_temperature(window, last_k):
    """
    The temperature of an unsettled fixed point (GEN.1344) and whether it is the knee its answers chatter across (else the last answer).

    Where the step from a temperature `x` finds a temperature `f(x)` that jumps down as `x` rises (a haze or an ocean that switches on at a
    temperature: the hotter air is the cooler answer), the map has no fixed point, and the damped iterate stays at the jump while its answers
    swing to either side of it. The state such a system keeps is the time average of the two answers (the Filippov value of a switch), the
    mean of the answers over the last cycles; a last answer would be off by the swing, up to 75 K in the airs traced.

    Args:
        window (list): `(temperature a step started from, temperature it found)` of the last `SLIDING_WINDOW` steps.
        last_k (float): The last step's answer, which stands when the answers do not chatter (a slow creep, noise).
    """
    if len(window) < SLIDING_WINDOW:
        return last_k, False
    started, found = zip(*window)
    swing = max(found) - min(found)
    if swing <= SLIDING_MIN_SWING_K or max(started) - min(started) >= SLIDING_ITERATE_SHARE * swing:
        return last_k, False
    return math.fsum(found) / len(found), True


def long_lived_geology(heat_flux_w_m2):
    """Whether a body's interior is still carrying `LONG_LIVED_FLUX_FRACTION` of the Earth twin's heat flow out."""
    return heat_flux_w_m2 >= LONG_LIVED_FLUX_FRACTION * surface_pressure.HEAT_FLUX_EARTH_W_M2


@dataclass(frozen=True)
class CarbonSink:
    """
    The carbon sink of the air's last step (GEN.1309 A): the CO2 the volcanoes delivered as a pressure (`supply_bar`), the pressure the sink held at the temperature the step
    solved at (`solved_bar`, `solved_temperature_k`) and `kept_at(temperature_k, burial)`, the pressure it holds at another surface temperature (and the biosphere's burial, GEN.1821) (the branch the body took:
    continental weathering, seafloor weathering or the sealed ocean's chemistry). The life stage asks it again after the oxygen has burned the reduced gases and
    the air has found another temperature (`biogenic_oxygen.rebalance_co2`).
    """

    supply_bar: float
    solved_bar: float
    solved_temperature_k: float
    kept_at: object


@dataclass(frozen=True)
class WaterWorld:
    """
    The carbon sink of a body with an ocean (`waterworld_carbon`): which of the three sinks it has and the draws they take.

    Attributes:
        sealed (bool): The seafloor pressure of the ocean reaches the seal pressure (the mantle no longer feeds the air).
        draws (waterworld_carbon.WaterWorldDraws): The seal pressure and the leached crust thickness.
        law (waterworld_carbon.SeafloorLaw): The seafloor weathering law.
    """

    sealed: bool
    draws: object
    law: object


def water_world_of(setting, design):
    """The `WaterWorld` of a body (its draws recorded in `design`): sealed when the pressure of its ocean's column on the seafloor reaches
    the drawn seal pressure."""
    draws = waterworld_carbon.draw_waterworld(design)
    law = waterworld_carbon.draw_seafloor_law(design)
    column = setting.water_kg / setting.area_m2 if setting.ocean_cover > 0.0 else 0.0
    sealed = waterworld_carbon.is_sealed(waterworld_carbon.seafloor_pressure_pa(column, setting.gravity_m_s2), draws.seal_pa)
    return WaterWorld(sealed=sealed, draws=draws, law=law)


def _shares(setting, efficiencies, cycle, sulfur, ocean, weathers, temperature_k, water_world, late, record=None):
    """The `supply` callable of one step: the share of each delivered element that the surface holds at `temperature_k`. `sulfur` is
    `(lifetimes, age_s, oxidized_share)` for the sulfate and sulfide balance (`sulfur_balance`); `late` is the carbon and nitrogen the late accretion
    left (`_late_accretion`), atoms per 100 g of mantle, that the share of an element adds to its degassed share (the gas is at the surface already)."""
    released = setting.released_at_seal_j if water_world.sealed else setting.released_j
    base = surface_pressure.degassed_share(released, setting.mantle_kg)
    moles_per_100_g = setting.mantle_kg / 0.1
    mantle_hydrogen_mol = 2.0 * tuning.MANTLE_OUTGAS_SHARE * setting.mantle_water_kg / gases.gas("H2O").molar_mass
    crust_kg_m2 = sulfur_balance.crust_column_kg_m2(setting.released_j, setting.radius_m)

    def shares(inventory):
        shares_ = {element: base * efficiency for element, efficiency in efficiencies.items()}
        chloride_mol_m2 = inventory.get("Cl", 0.0) * shares_.get("Cl", 0.0) * moles_per_100_g / setting.area_m2       # GEN.1319: the chloride the volcanoes gave the ocean
        sulfate_mol_m2 = 0.0
        if ocean or (weathers and temperature_k < surface_pressure.LIQUID_WATER_K[0]):   # GEN.524 part 2: hydrogen chloride and fluoride are so soluble that an ocean takes all the volcanoes give (the air keeps none); GEN.2026: so does a frozen sea, ice or a brine under 273.15 K (water that is not all vapor, `weathers`), at which the old rule left them in the air as a main gas (53 of 671 solved airs of the default sample held 1 percent or more, up to 71 percent)
            shares_["Cl"] = shares_["F"] = 0.0
        degassed_sulfur = inventory.get("S", 0.0) * shares_.get("S", 0.0) * moles_per_100_g
        if degassed_sulfur > 0.0:
            lifetimes, age_s, oxidized_share = sulfur
            kept = sulfur_balance.balance(degassed_sulfur / setting.area_m2, age_s=age_s, ocean_present=ocean, oxidized_share=oxidized_share,
                                          crust_kg_m2=crust_kg_m2, lifetimes=lifetimes, temperature_k=temperature_k,
                                          water_layer_m=setting.water_kg / (1000.0 * setting.area_m2),
                                          melt_capacity_mol_m2=melt_sulfur.capacity_mol_m2(temperature_k, setting.gravity_m_s2, setting.radius_m))
            shares_["S"] *= kept.air_mol_m2 * setting.area_m2 / degassed_sulfur
            sulfate_mol_m2 = kept.sulfate_mol_m2
        degassed_hydrogen = inventory.get("H", 0.0) * shares_.get("H", 0.0) * moles_per_100_g
        if degassed_hydrogen > mantle_hydrogen_mol:  # GEN.837: volcanoes bring up no more hydrogen than MANTLE_OUTGAS_SHARE of the mantle's water holds
            shares_["H"] *= mantle_hydrogen_mol / degassed_hydrogen
        if record is not None:      # GEN.1493: what the volcanoes gave, to set a new late accretion against
            record["degassed"] = {element: base * efficiencies[element] * inventory.get(element, 0.0) for element in late if element in efficiencies}
        for element, atoms in late.items():
            if inventory.get(element, 0.0) > 0.0:
                shares_[element] = shares_.get(element, 0.0) + atoms / inventory[element]
        carbon = inventory.get("C", 0.0) * shares_.get("C", 0.0) * moles_per_100_g
        if weathers and carbon > 0.0:
            supply_bar = carbon * gases.gas("CO2").molar_mass * setting.gravity_m_s2 / setting.area_m2 / 1.0e5
            kind = waterworld_carbon.sink_kind(water_world.sealed, 1.0 - setting.ocean_cover)
            anion_charge = chloride_mol_m2 + 2.0 * sulfate_mol_m2

            def kept_at(ts_k, burial=0.0):
                """The CO2 pressure, bar, the sink of this step's carbon holds at the surface temperature `ts_k` (GEN.1309 A: the life stage asks it again at the temperature the air ends at), with the
                organic carbon a biosphere of `burial` (`carbon_burial.rate_of`, GEN.1821) buries beside the weathering; the sealed ocean's chemistry has no weathering to share it with and takes none."""
                if kind == waterworld_carbon.CONTINENTAL_WEATHERING:
                    return continental_weathering.pco2_bar(supply_bar, setting.heat_flux_w_m2, _weathering_land(setting, ts_k), ts_k, setting.absorbed_flux_at(ts_k, ocean),
                                                           cycle, water_world.law, burial)
                if kind == waterworld_carbon.SEAFLOOR_WEATHERING:
                    return waterworld_carbon.seafloor_pco2_bar(supply_bar, setting.heat_flux_w_m2, lambda p_bar: ts_k, water_world.law, cycle[1], burial)
                sodium, calcium = waterworld_carbon.leached_cations_mol_m2(water_world.draws.altered_km)
                open_share = _open_water_share(setting, ts_k)       # GEN.1994: only the open water trades carbon with the air, with its share of the leached cations
                if open_share <= 0.0:
                    return supply_bar                                  # a closed ice lid: the air keeps all the carbon the volcanoes gave
                return waterworld_carbon.ocean_pco2(carbon / setting.area_m2, ts_k, open_share * setting.water_kg / setting.area_m2, setting.gravity_m_s2,
                                                    sodium_mol_m2=open_share * sodium, calcium_mol_m2=open_share * calcium, anion_charge_mol_m2=open_share * anion_charge).pco2_bar

            kept_bar = kept_at(temperature_k)
            if record is not None:
                record["sink"] = CarbonSink(supply_bar=supply_bar, solved_bar=kept_bar, solved_temperature_k=temperature_k, kept_at=kept_at)
            shares_["C"] *= min(1.0, kept_bar / supply_bar)
        elif carbon > 0.0 and not weathers and not setting.giant:
            # GEN.1767: a body with a surface that does not weather (it never had an ocean, or its water is all vapor, or it is over the critical temperature of water) holds the CO2 of its air
            # at the pressure of the Urey reaction on its hot dry rock, `carbonate_buffer`, while the crust's calcium lasts and the surface is hot enough to carbonate; the rest of the carbon stays in the air as before.
            supply_bar = carbon * gases.gas("CO2").molar_mass * setting.gravity_m_s2 / setting.area_m2 / 1.0e5
            capacity_bar = carbonate_buffer.capacity_bar(crust_kg_m2, sulfate_mol_m2, setting.gravity_m_s2)

            def kept_at(ts_k, burial=0.0):
                """The CO2 pressure, bar, the dry carbonate buffer of this step's carbon holds at the surface temperature `ts_k` (it takes no burial: a surface that does not weather has no sea for life to bury carbon in)."""
                return carbonate_buffer.kept_bar(supply_bar, ts_k, capacity_bar)

            kept_bar = kept_at(temperature_k)
            if kept_bar < supply_bar:
                if record is not None:
                    record["sink"] = CarbonSink(supply_bar=supply_bar, solved_bar=kept_bar, solved_temperature_k=temperature_k, kept_at=kept_at)
                shares_["C"] *= kept_bar / supply_bar
        return shares_

    return shares


def _late_accretion(setting, design):
    """
    The carbon and nitrogen the late accretion left at the surface of a body, atoms per 100 g of its mantle (GEN.819): the leftover planetesimals
    that hit after the giant impacts brought them and eroded the air that was there (`impact_history.veneer_balance`, the air and the part held in
    the ground, the ocean or an ice cap, `surface_pressure.impact_inventory`). Empty for a giant, a body with no mantle or one with no star, whose
    leftover planetesimals this does not know.

    The water is left out: the body's water is the hydrosphere's one draw (`Setting.water_kg`, `mantle_water_kg`), the delivered bulk water that the
    impactors are part of, and adding the veneer's would count it twice; the impacts still erode the air, the water of it as well. The temperature of
    the accretion is the body's equilibrium temperature, which sets the scale height only.

    Draws from the ambient stream (the accreted mass and the veneer scale, recorded in `design`).
    """
    if setting.giant or setting.orbital_speed_ms is None or setting.mantle_kg <= 0.0:
        return {}
    mass_kg = setting.gravity_m_s2 * setting.radius_m ** 2 / constants.G
    fraction = impact_history.late_accreted_fraction(_kg_to_mearth(mass_kg), design)      # the draw is made either way, so a replay keeps its place in the stream
    if setting.late_accreted_percent is not None:       # GEN.1493: the system's own belts set it
        design["late_accreted_percent"] = setting.late_accreted_percent
        fraction = setting.late_accreted_percent / 100.0
    volatiles = impact_history.veneer_volatiles(design)
    temperature_k = setting.effective_temperature_k
    caps = {}
    if setting.water_kg > 0.0:    # a reservoir holds the excess: an ocean or an ice cap, and the carbonate cycle for the CO2
        caps = {"H2O": saturation_limit_pa("H2O", temperature_k), "CO2": IMPACT_CO2_CAP_BAR * 1.0e5}
        caps = {species: cap for species, cap in caps.items() if cap != math.inf}
    balance = impact_history.veneer_balance(mass_kg, setting.radius_m, temperature_k, fraction, volatiles, setting.orbital_speed_ms, caps_pa=caps)
    held = surface_pressure.impact_inventory(balance, setting.mantle_kg)
    return {element: held[element] for element in ("C", "N")}


def late_accretion_moves(setting, late_state, late, degassed, percent):
    """
    How far a late accretion of `percent` moves what the late accretion left (`_late_accretion`) from `late`, the answer of the air it was made with, as a share of what the volcanoes gave of each
    element (`degassed`, the same units): the largest over the carbon and the nitrogen. The draws are the ones the air made (`late_state`, in a stream of its own), so only the percent differs.
    `inf` when an element the volcanoes gave none of moves.
    """
    stream = draw.Stream(0)
    stream.setstate(late_state)
    with draw.bound(stream):
        new = _late_accretion(replace(setting, late_accreted_percent=percent), {})
    moved = 0.0
    for element in set(new) | set(late):
        change = abs(new.get(element, 0.0) - late.get(element, 0.0))
        scale = degassed.get(element, 0.0)
        moved = max(moved, change / scale if scale > 0.0 else (math.inf if change > 0.0 else 0.0))
    return moved


def _draw_stream(seed):
    return draw.bound(draw.Stream(seed))


def _airless(setting, mixture, steps, design, ocean):
    return Air(mixture=mixture, partials_pa={}, pressure_pa=0.0,
               temperature_k=max(constants.COSMIC_BACKGROUND_TEMPERATURE_K, setting.effective_temperature_k), warming=None,
               state=None, condensed_kg={}, steps=steps, converged=True, ocean_present=ocean, constants=design)


def _column_moles(result, mantle_kg):
    """The moles of each gas in the column of a mixture that has `result.moles` per 100 g of the mantle."""
    if not result.mole_fractions or result.moles is None:      # GEN.1675: an airless mixture over a surface ice has no gas of its own, only what the ice gives off
        return {}
    total = result.moles * mantle_kg / 0.1
    return {formula: fraction * total for formula, fraction in result.mole_fractions.items()}


def solve(setting, start_temperature_k):
    """
    Solves the air of a body (see the module text).

    A body that starts above the critical temperature of its water (the steam start, GEN.1238) began hot and has not condensed an ocean, so it keeps the hot branch while the branch has a steady state.
    Every start over that temperature is the steam start (`tuning.RUNAWAY_START_TEMPERATURE_K`; GEN.1908): a body with two steady states below the critical point is on the one the steam start finds, whatever hot number it was given.
    When its air does not settle (the answers of the hot branch cross the iterate at a jump and `Air.converged` is false: the hot branch has no steady state at this flux), the body has cooled
    through the critical point and the air is solved again from each of `tuning.STEAM_FALL_STARTS_K` in turn, the cool side; the first that settles under the critical temperature is kept (GEN.1864).

    Args:
        setting (Setting): The body.
        start_temperature_k (float): The temperature the first step starts from (the airless one).

    Returns:
        Air: The air. Draws from the ambient stream once (the design constants and the seed of the replay).
    """
    if setting.giant or setting.ocean_cover <= 0.0 or setting.water_kg <= 0.0 or start_temperature_k < surface_pressure.LIQUID_WATER_K[1]:
        return _solve(setting, start_temperature_k)
    # GEN.1908: a start over the critical temperature of water is the steam start, one start for the whole class: a body with two steady states (a steam-rich one under the critical point and a cool one) found the one
    # whose basin the number fell in (keys 213 and 349: 586 K from 1,500 K and 302 K from 1,000 K), and the answer is the body's own, not a number a caller passes (GEN.1716)
    start_temperature_k = max(start_temperature_k, tuning.RUNAWAY_START_TEMPERATURE_K)
    entry_state = draw.getstate()
    hot = _solve(setting, start_temperature_k)
    if hot.converged or not hot.partials_pa:
        return hot
    after_hot = draw.getstate()
    for fall_k in tuning.STEAM_FALL_STARTS_K:
        draw.setstate(entry_state)
        cool = _solve(setting, fall_k)
        if cool.converged and cool.partials_pa and cool.temperature_k < surface_pressure.LIQUID_WATER_K[1]:
            return cool
    draw.setstate(after_hot)
    return hot


def _solve(setting, start_temperature_k):
    """The fixed point of `solve` from one start."""
    entry_state = draw.getstate()
    design = {}
    efficiencies = surface_pressure.draw_efficiencies(design)
    cycle = continental_weathering.draw_cycle(design, setting.cycle_share)
    lifetimes = sulfur_balance.draw_lifetimes(design)
    water_world = water_world_of(setting, design)
    skin_m = bracket(design, "hydrate_skin_m", (*clathrate_brine.HYDRATE_SKIN_RANGE_M, "log"))
    seed = draw.getrandbits(64)
    geology = long_lived_geology(setting.heat_flux_w_m2)
    late_state = draw.getstate()        # GEN.1493: where the late accretion's draws began, for `late_accretion_moves`
    late = _late_accretion(setting, design)

    temperature = max(constants.COSMIC_BACKGROUND_TEMPERATURE_K, start_temperature_k)
    ln_pressure = math.log(REFERENCE_PRESSURE_BAR * 1.0e5 if setting.giant else FIRST_PRESSURE_PA)
    last = None
    water_moles = setting.water_kg / gases.gas("H2O").molar_mass
    ice_moles = {formula: kg / gases.gas(formula).molar_mass for formula, kg in (setting.ice_kg or {}).items()}      # GEN.1675
    damping = [DAMPING, DAMPING]
    previous_residual = (0.0, 0.0)
    history = [[], []]
    stalls = 0
    gave_up = False
    window = []             # (temperature the step started from, temperature it found) of the last steps, for the chatter of an unsettled fixed point (GEN.1344)
    held_cool = water_moles > 0.0 and not setting.steam_possible and not setting.giant        # GEN.1329: no steam under the runaway limit
    ROOT_STEP = MAX_STEPS + ESCAPE_MIN_STEPS + 10        # a step number no step of the loop has (`evaluate` reads 1 and `FREEZE_AFTER` as the first and the freezing step)
    st = {"reservoir_left": water_moles, "flips": 0, "last_ocean": False, "cycling": False, "oxidized_share": UNKNOWN_OXIDIZED_SHARE, "recipe_subject": None,
          "escape_bar": None, "sink_record": {}}
    """dict: What one step leaves to the next besides the temperature and the pressure it ends on (the water left over the ground, the flips of the ocean, the recipe kept from
    `FREEZE_AFTER`, the share of the sulfur that is oxidized, the escape pressure, and the carbon sink of the latest step for the life stage's second balance, GEN.1309 A), so a step can be
    run from a copy of it (GEN.1718)."""
    aloft_memo = starlight_aloft.Reuse() if not setting.giant else starlight_aloft          # GEN.1964: a ground body's deposit is reused between near-identical airs (`starlight_aloft.Reuse`); a giant's is asked every time, as before

    def evaluate(temperature, ln_pressure, step, st, last):
        """One step of the fixed point from `temperature` and `ln_pressure`, with what the steps before left in `st` (which it updates): `("air", air)` when the air ends here (airless),
        `("stalled", None)` when the equilibrium of the gas stalls, and `("stepped", (mixture, partials, pressure, temperature, warming, condensed_kg, ocean, haze, albedo, ceiling_k, subject))`."""
        alive.moving()        # OPS.311: a step is seconds under load, and the unit that runs the solve is told it made one
        pressure = math.exp(ln_pressure)
        under_critical = temperature < surface_pressure.LIQUID_WATER_K[1]        # GEN.1864: over the critical temperature of water no ocean stands, whatever the step before it or the flips of the ocean
        if st['cycling']:
            ocean = under_critical
        else:
            ocean = (not setting.giant) and st['reservoir_left'] > 0.0 and (step == 1 and setting.ocean_cover > 0.0 and under_critical
                                                                       or liquid_ocean(setting.ocean_cover, temperature, pressure))
            st['flips'] += ocean != st['last_ocean'] and step > 1
            st['last_ocean'] = ocean
            st['cycling'] = st['flips'] >= MAX_OCEAN_FLIPS
            ocean = ocean or (st['cycling'] and under_critical)
        weathers = _weathers(setting, st['reservoir_left'], temperature)
        subject = setting.subject_of(temperature, pressure / 1.0e5, ocean, geology)
        sink_record = st['sink_record']
        sink_record.pop("sink", None)        # GEN.1594: the record is the latest step's; a step that does not weather leaves none, not an earlier step's
        shares = _shares(setting, efficiencies, cycle, (lifetimes, setting.age_gy * GY_S, st['oxidized_share']), ocean, weathers, temperature,
                         water_world, late, sink_record)
        try:
            with _draw_stream(seed):
                mixture = mixture_draw.draw_mixture(subject, recipe_subject=st['recipe_subject'], supply=shares, escape=False)
        except gas_equilibrium.EquilibriumError:
            if last is None:
                raise
            if pressure <= VACUUM_PRESSURE_PA:
                return "air", _airless(setting, last[0], step, design, ocean)
            # The equilibrium of the gas can stall at a pressure and temperature the fixed point only passed through: step back to the
            # middle of the way to the last good air and try there, a few times, before calling it a fault.
            return "stalled", None
        if step == FREEZE_AFTER:
            st['recipe_subject'] = subject
        family = mixture.family
        if mixture.mole_fractions:
            st['oxidized_share'] = sulfur_balance.oxidized_share_of(mixture.mole_fractions)
        ices = _ices_at(ice_moles, temperature)       # GEN.1675: the surface ices solid at this temperature stand in contact with the air
        if family == "coma" or ((family == "airless" or not mixture.mole_fractions) and not ices):
            return "air", _airless(setting, mixture, step, design, ocean)

        condensed_kg = {}
        if family in GIANT_FAMILIES:
            new_pressure = REFERENCE_PRESSURE_BAR * 1.0e5
            partials = _level_partials(mixture.mole_fractions, temperature)       # GEN.1938: what the reference level carries at the step's own temperature
        elif family in VAPOR_FAMILIES:
            new_pressure = mixture.pressure_bar * 1.0e5
            partials = {f: x * new_pressure for f, x in mixture.mole_fractions.items()}
        else:
            moles = _column_moles(mixture, setting.mantle_kg)
            reservoirs = {"H2O": (RELATIVE_HUMIDITY, water_moles)} if water_moles > 0.0 else {}
            reservoirs.update({formula: (ICE_HUMIDITY, count) for formula, count in ices.items()})
            left, condensed, remaining = _stand(moles, setting, temperature, reservoirs, ocean)
            if st['escape_bar'] is not None and family in mixture_escape.FAMILIES:
                # GEN.1933: the light gases are tried against the air that STANDS, the one left once the rest has frozen out (a cold body's carbon monoxide that is ice does not
                # carry its hydrogen up or slow it); what leaves is taken out of the column and the rest freezes out again, as the heavier air that is left has a higher mean mass
                # and so higher partial pressures (`freeze_out`). The loss is worked from the fresh moles every step, so it is never taken twice, and at the pressure the air settled at (`escape_bar`), not at the thinner one a step that has lost its share stands at (that would lose the air again at every step).
                for _ in range(ESCAPE_FREEZE_PASSES):
                    kept = mixture_escape.standing_kept(subject, left, st['escape_bar'] * 1.0e5, fed=reservoirs)
                    lost = {f: n * (1.0 - kept[f]) for f, n in left.items() if kept[f] < 1.0}
                    if not lost:
                        break
                    moles = {f: max(0.0, n - lost.get(f, 0.0)) for f, n in moles.items()}
                    left, condensed, remaining = _stand(moles, setting, temperature, reservoirs, ocean)
            st['reservoir_left'] = remaining.get("H2O", 0.0)
            condensed_kg = {f: n * gases.gas(f).molar_mass for f, n in condensed.items() if n > 0.0}
            weight = math.fsum(n * gases.gas(f).molar_mass for f, n in left.items())
            total = math.fsum(left.values())
            new_pressure = surface_pressure.pressure_pa(weight, setting.gravity_m_s2, setting.radius_m)
            partials = {f: n / total * new_pressure for f, n in left.items()} if total > 0.0 else {}
            cap = _retention_cap_pa(mixture, subject)
            if cap is not None and new_pressure > cap:
                partials = {f: p * cap / new_pressure for f, p in partials.items()}
                new_pressure = cap
            partials = _hold_in_hydrate(partials, temperature, setting, skin_m, standing=ices)
            partials = _photolysed(partials, setting, temperature)
            new_pressure = math.fsum(partials.values())
            if new_pressure > tuning.ENVELOPE_START_PA and partials.get("H2O", 0.0) >= tuning.ENVELOPE_WATER_SHARE * new_pressure:
                # GEN.1910: a steam-dominated air of more than 1,000 bar is the top of a supercritical water envelope: over the critical point of water there is no ground to stand an air on and the table is fitted
                # to 1,000 bar, so the stored air is the 1,000 bar level of the same mixture and the water under it is the envelope (the body's hydrosphere keeps all of its water)
                partials = {f: p * tuning.ENVELOPE_START_PA / new_pressure for f, p in partials.items()}
                new_pressure = tuning.ENVELOPE_START_PA
        partials = _kept(partials, new_pressure)
        new_pressure = math.fsum(partials.values())
        if new_pressure <= 0.0:
            return "air", _airless(setting, mixture, step, design, ocean)

        haze = aerosols.NO_HAZE if setting.haze_draws is None else aerosols.haze_of(partials, setting.gravity_m_s2, temperature, setting.haze_draws,
                                                                                  setting.star_temperature_k, setting.far_uv)
        # the haze takes a share of the starlight; the flux the air radiates also holds a giant's own heat, so the share of that flux is smaller
        absorbed_w_m2 = setting.absorbed_flux_at(temperature, ocean)
        albedo_of_step = setting.albedo_at(temperature, ocean)
        radiated_w_m2 = absorbed_w_m2 + setting.internal_flux_w_m2
        aloft_share, aloft_pressure_pa = haze.absorbed_share, haze.pressure_pa
        if (setting.giant or (new_pressure >= starlight_aloft.THICK_AIR_PA and partials.get("H2O", 0.0) < tuning.ENVELOPE_WATER_SHARE * new_pressure)) and absorbed_w_m2 > 0.0:
            # GEN.1964: a body with ground under a thick air (starlight_aloft.THICK_AIR_PA) takes the same share aloft (a steam-dominated air is left out: its table and its steady states are the GEN.1910 and GEN.2099 ones), GEN.1717: a body with no ground has no surface to take the starlight the air's own gases took on the way down (the near-infrared bands of its water, methane and
            # ammonia), so that share is deposited where it was taken, with the haze's
            taken = starlight_aloft.combine(aloft_share, aloft_pressure_pa, aloft_memo.of_air(partials, setting.gravity_m_s2, setting.star_temperature_k, temperature))
            aloft_share, aloft_pressure_pa = taken.share, taken.pressure_pa or aloft_pressure_pa
        aloft_share = aloft_share * absorbed_w_m2 / radiated_w_m2
        warming = atmosphere_state.greenhouse_warming(partials, setting.gravity_m_s2, radiated_w_m2, aloft_share, aloft_pressure_pa)
        # GEN.1580: the surface stops where the air's main gas is half ionized at its pressure (`ionization.ceiling_k`), a limit no generated body should reach
        ceiling_of_step = ionization.ceiling_k(partials, new_pressure)
        new_temperature = min(max(constants.COSMIC_BACKGROUND_TEMPERATURE_K, warming.surface_temperature_k), ceiling_of_step)
        # GEN.1957: the part of a surface's heat that starlight gives cannot pass the temperature of the star that sends it (`star_limit_k`); the warming kept is the one the air asked for
        new_temperature = min(new_temperature, star_limit_k(setting.hottest_star_k, absorbed_w_m2, setting.internal_flux_w_m2, warming.surface_temperature_k))
        if held_cool:       # GEN.1579: the hottest surface a moist state of this air can have, not one number for every air
            new_temperature = min(new_temperature, moist_limit.limit_k(partials, setting.gravity_m_s2))
        return "stepped", (mixture, partials, new_pressure, new_temperature, warming, condensed_kg, ocean, haze, albedo_of_step, ceiling_of_step, subject)

    known_jump = []         # [temperature] of the jump the latest root find of this solve ended on
    seen = {}               # (temperature, state, last air) -> what a run of `seek_root` found there, kept for the later root finds of this solve (a swinging air asks the same temperatures again)

    def seek_root(last, st_start, visited, center):
        """
        The temperature at which the step finds the temperature it started from, with the pressure following the temperature (GEN.1718: the step map is smooth but as steep as 400 K per K at a carbon
        switch, and its pressure is a function of the temperature, so the damped step of two variables swings across the fixed point where one variable and a bracket find it). `brentq` on
        `found - started` between the closest two recent starts that the step answered on opposite sides (`visited`), every candidate run from a copy of the state the steps left (`st_start`).

        Returns:
            tuple or None: `(record, ln pressure the record started from, state, jump, temperature)`; `jump` when the bracket closes with no root (the answers cross the iterate with nothing between),
            or the root has a pressure that is not its own answer (the pressure has two branches there), and then the record and the temperature are those just above the jump, which the formation branch (cooled from the warm or steam start) approaches from. `None` when there is no bracket.
        """
        cache = {}

        state_key = repr(sorted(st_start.items()))
        last_key = last is None        # the step reads the last air only to answer an airless or stalled step

        def run(temperature):
            key = (temperature, state_key, last_key)
            if temperature not in cache and key in seen:
                record, ln_in, state = seen[key]
                cache[temperature] = (record, ln_in, _copy_state(state))        # the map is a function of the temperature and the state the steps left: a root find that asks again gets the answer it got
            if temperature not in cache:
                guess = min(visited, key=lambda point: abs(point[0] - temperature))[3]
                first = _copy_state(st_start)
                if hasattr(aloft_memo, "holding"):
                    aloft_memo.holding = True        # this run is read only for the pressure the step ends on (`record[2]`), which no deposit moves
                try:
                    outcome, record = evaluate(temperature, guess, ROOT_STEP, first, last)
                finally:
                    if hasattr(aloft_memo, "holding"):
                        aloft_memo.holding = False
                if outcome != "stepped":
                    raise _NoRoot()
                ln_in = math.log(record[2])
                state = _copy_state(st_start)
                outcome, record = evaluate(temperature, ln_in, ROOT_STEP, state, last)
                if outcome != "stepped":
                    raise _NoRoot()
                cache[temperature] = (record, ln_in, state)
                seen[key] = (record, ln_in, _copy_state(state))
            return cache[temperature][0][3] - temperature

        try:
            cold = hot = None
            if known_jump:
                cold, hot = known_jump[0] - JUMP_RECHECK_K, known_jump[0] + JUMP_RECHECK_K        # the jump the last root find ended on: a swinging air meets it again, so look there first
                if cold == hot or run(cold) * run(hot) > 0.0:
                    cold = hot = None
            if cold is None:
                recent = visited[-2 * SWING_STEPS:]
                pairs = [(abs(a[0] - b[0]), min(a[0], b[0]), max(a[0], b[0])) for a in recent for b in recent if (a[2] - a[0]) * (b[2] - b[0]) < 0.0]
                if not pairs:
                    return None
                _width, cold, hot = min(pairs)        # the closest two starts of the swing that were answered on opposite sides
            if cold == hot or run(cold) * run(hot) > 0.0:
                for half in ROOT_WIDENING_K:       # the map has moved since (the escape is in the air now): look around the last iterate
                    cold, hot = center - half, center + half
                    if run(cold) * run(hot) <= 0.0:
                        break
                else:
                    return None
            root = brentq(run, cold, hot, xtol=ROOT_XTOL_K, rtol=1.0e-12, maxiter=ROOT_MAX_ITER)
            if abs(run(root)) <= ROOT_RESIDUAL_K:
                record, ln_in, state = cache[root]
                if abs(math.log(record[2]) - ln_in) < TOLERANCE_LN_P:
                    return record, ln_in, state, False, root
            above = root + 10.0 * ROOT_XTOL_K
            known_jump[:] = [root]
            run(above)
            record, ln_in, state = cache[above]
            return record, ln_in, state, True, above
        except (_NoRoot, ValueError, RuntimeError):
            return None

    visited = []            # (temperature a step started from, its ln pressure, temperature it found, ln pressure it found) of the steps made under the frozen recipe, for `seek_root`
    jump_found = None        # (record, ln pressure, state, True, temperature) of a bracket that closes with no steady state (`seek_root`), kept for an air that does not settle
    rooted = False
    rooted_air = False       # a root find settled the air at some step
    root_here = False        # the root find settled the air at this step: its residual is the step's own sub-K steps (`ROOT_RESIDUAL_K`), not `TOLERANCE_K`
    root_tries = 0
    step, step_limit = 0, MAX_STEPS
    creep_extended = False
    while step < step_limit:
        step += 1
        root_here = False
        outcome, record = evaluate(temperature, ln_pressure, step, st, last)
        if outcome == "air":
            return record
        if outcome == "stalled":
            # The equilibrium of the gas can stall at a pressure and temperature the fixed point only passed through: step back to the
            # middle of the way to the last good air and try there, a few times, before calling it a fault.
            stalls += 1
            if stalls > MAX_EQUILIBRIUM_STALLS:
                # GEN.1580: with no 2,000 K cap a runaway steam or carbon dioxide air goes on to 4,000 K and thousands of bar, where the ideal-gas equilibrium stops
                # converging (4 of 62 census systems: 3,900 to 9,300 bar above 3,980 K). The air keeps the last one the equilibrium solved and does not settle.
                gave_up = True
                break
            ln_pressure = 0.5 * (ln_pressure + math.log(last[2]))
            temperature = 0.5 * (temperature + last[3])
            continue
        mixture, partials, new_pressure, new_temperature = record[:4]
        if step >= FREEZE_AFTER:        # an earlier step was made under a recipe that has changed since
            visited.append((temperature, ln_pressure, new_temperature, math.log(new_pressure)))
        if (not setting.giant and not rooted and step >= ROOT_AFTER and step % ROOT_EVERY == 0 and root_tries < ROOT_TRIES
                and _swings(history[1] + [new_temperature - temperature])):
            root_tries += 1
            found = seek_root(last, st, visited, temperature)
            if found is not None and found[3]:
                jump_found = found        # no steady state here: kept, and used only if the damped step does not settle the air by the end
            elif found is not None:
                record, ln_pressure, st, _jump, temperature = found
                mixture, partials, new_pressure, new_temperature = record[:4]
                rooted_air = True
                rooted = True
                root_here = True
        family = mixture.family
        subject = record[10]
        ocean = record[6]
        change_p = abs(math.log(new_pressure) - ln_pressure)
        change_t = abs(new_temperature - temperature)
        window.append((temperature, new_temperature))
        del window[:-SLIDING_WINDOW]
        last = record
        if (change_t < TOLERANCE_K or root_here) and (setting.giant or change_p < TOLERANCE_LN_P):        # GEN.1716: a giant's pressure is the reference one, its temperature settles like a rocky body's
            if setting.giant or st['escape_bar'] is not None or family not in mixture_escape.FAMILIES:
                break
            # The air has settled without the escape. The loss acts on the air that stands, so it is compared to this pressure (the pressure of a step
            # that has lost its share already would lose it again at every step, and the first steps' reducing mixtures, which the settled air does not
            # keep, would take the whole air); the fixed point goes on with the loss in it.
            st['escape_bar'] = new_pressure / 1.0e5
            step_limit = max(step_limit, step + ESCAPE_MIN_STEPS)       # GEN.1594: an air that settles without the escape on its last allowed step still gets the pass that has it in
            ln_pressure, temperature = math.log(new_pressure), new_temperature
            damping, previous_residual, history = [DAMPING, DAMPING], (0.0, 0.0), [[], []]
            if rooted_air:
                # GEN.1718: the fixed point of an air the damped step swings across is unstable under that step, which would leave it at once; the air with the escape in it is found by the root find too
                found = seek_root(last, st, visited, temperature)
                if found is not None and found[3]:
                    jump_found = found
                elif found is not None:
                    record, ln_pressure, st, _jump, temperature = found
                    mixture, partials, new_pressure, new_temperature = record[:4]
                    subject, ocean, last = record[10], record[6], record
                    change_p, change_t = abs(math.log(new_pressure) - ln_pressure), abs(new_temperature - temperature)
                    root_here = True
                    break
            else:
                visited.clear()        # the escape changes the air, so what was seen of the map before it is of another map
                rooted = False
            continue
        residual = (math.log(new_pressure) - ln_pressure, new_temperature - temperature)
        damping = [_damped(d, r, q, tolerance) for d, r, q, tolerance in zip(damping, residual, previous_residual,
                                                                            (TOLERANCE_LN_P, TOLERANCE_K))]
        previous_residual = residual
        step_p = _step(damping[0], residual[0], history[0])
        step_t = _step(damping[1], residual[1], history[1])
        history[0].append(residual[0])
        history[1].append(residual[1])
        if setting.giant or family in VAPOR_FAMILIES:
            ln_pressure = math.log(new_pressure)
        else:
            ln_pressure += step_p
        temperature = max(constants.COSMIC_BACKGROUND_TEMPERATURE_K, temperature + step_t)
        if step >= step_limit and not creep_extended and not setting.giant and jump_found is None and _creeps(history[1]):
            creep_extended = True        # GEN.1718: still creeping at the end: the damping a swing took away is given back, and the steps to reach the end of the creep
            step_limit += CREEP_EXTENSION
            damping = [DAMPING, DAMPING]
    jumped = False
    if jump_found is not None and not gave_up and not setting.giant and not (change_p < TOLERANCE_LN_P and (change_t < TOLERANCE_K or root_here)):
        # GEN.1718: the air does not settle and the answers cross its iterate with no steady state between them. It is stored by a stated rule: the air just above the jump, the side the
        # formation branch (cooled from the warm or steam start) approaches from, and `Air.jump` says so
        last, st, jumped, jump_k = jump_found[0], jump_found[2], True, jump_found[4]
    mixture, partials, pressure, temperature_k, warming, condensed_kg, ocean, haze, albedo_of_step, ceiling_k, subject = last
    if not setting.giant and pressure <= VACUUM_PRESSURE_PA:
        # A settled air under the vacuum floor is an exosphere (a trace of sulfur vapor over a cold body, 1.3 mPa on a 120 K one): the
        # floor the equilibrium stall applies above applies to the air that settles too, so a body never stores an air it calls thin.
        return _airless(setting, mixture, step, design, ocean)
    converged = not gave_up and not jumped and (change_t < TOLERANCE_K or root_here) and (setting.giant or change_p < TOLERANCE_LN_P)
    knee = False
    if jumped:
        temperature_k, knee = jump_k, True
    elif not converged:
        temperature_k, knee = sliding_temperature(window, temperature_k)
    if mixture.family in GIANT_FAMILIES:
        # GEN.1938: the level is stored at `temperature_k`, the answer of the last step, and that step held its ices at the temperature it started from (within `TOLERANCE_K` of the answer for a settled
        # air, where the saturation pressure of methane at 60 K moves by 3 percent). The stored ices are those of the stored temperature, so no body stores a gas over what its own level carries.
        partials = _kept(_level_partials(mixture.mole_fractions, temperature_k), REFERENCE_PRESSURE_BAR * 1.0e5)
        pressure = math.fsum(partials.values())
    state = atmosphere_state.air_state(partials, temperature_k, setting.gravity_m_s2)
    return Air(mixture=mixture, partials_pa=partials, pressure_pa=pressure, temperature_k=temperature_k, warming=warming, state=state,
               condensed_kg=condensed_kg, steps=step, converged=converged, ocean_present=ocean, constants=design, haze=haze, albedo=albedo_of_step,
               retention_cap_pa=None if setting.giant else _retention_cap_pa(mixture, subject), knee=knee, jump=jumped, co2_sink=st['sink_record'].get("sink"), late=late, degassed=st['sink_record'].get("degassed", {}), late_state=late_state, ceiling_k=ceiling_k, entry_state=entry_state)


def star_limit_k(star_k, absorbed_w_m2, own_w_m2, asked_k):
    """
    The hottest a surface that asks for `asked_k` can be under the starlight it absorbs and its own heat, K (GEN.1957, registry row CC19); infinity for a body no star lights.

    The air's warming closes `sigma T^4 = (A + F)(1 + G)`: one blanket `G` over two sources, the starlight absorbed `A` (`absorbed_w_m2`) and the body's own heat `F` (`own_w_m2`), so the heat
    of the surface is a part the starlight gives, `A (1 + G)`, and a part its own heat gives, `F (1 + G)`. Starlight is the radiation of a surface at the star's effective temperature `star_k`,
    thinned by distance, and nothing it lights through a passive air is raised over the temperature of its source (the second law: a surface that hot gives the star's light back as fast as it
    takes it, whatever the air above it does), so the starlight's part is at most `sigma star_k^4`. The own heat comes from inside and has no such bound. With `(1 + G)` the one the air asked
    for, `sigma asked^4 / (A + F)`:

        T^4 = star_k^4 + F / (A + F) * asked^4

    which is the star's temperature for a body with no heat of its own, and above `asked_k` (no limit) for a body with no light. The greenhouse table is a fit of a model that puts the
    starlight at the ground and follows the adiabat under any depth of air (`greenhouse_table._deep_air_rise`, row IR16), so under thousands of bar it can ask for more; where the light
    is really laid down in such an air is GEN.1964.
    """
    if not star_k or absorbed_w_m2 <= 0.0:
        return math.inf
    return (star_k ** 4 + own_w_m2 / (absorbed_w_m2 + own_w_m2) * asked_k ** 4) ** 0.25


def hottest_star_k(star, distance_au):
    """
    The effective temperature of the hottest star that lights a body `distance_au` from its host `star`, K (GEN.1957): the host's own, each star's of a close pair the host stands for and
    each companion's, the sources `radiation_field.sources_of` sums its starlight over. `None` for a body no star lights (a host with no luminosity, a body with no host).
    """
    if star is None or not distance_au or distance_au <= 0.0:
        return None
    found = [leaf.temperature for _member, source, _g in radiation_field.sources_of(star, distance_au) for leaf in (getattr(source, "leaf_stars", None) or (source,))
             if getattr(leaf, "luminosity", None) and getattr(leaf, "temperature", None)]
    return max(found, default=None)


def _retention_cap_pa(mixture, subject):
    """The most pressure the retention regime of the recipe (`d6`) lets the air keep, Pa; `None` for no cap."""
    recipe = mixture.recipe
    if recipe is None or "d" not in recipe.groups:
        return None
    limit = RECIPES.derive("d6", Subject(subject.body_class, {**subject.quantities, "drawn.d": recipe.groups["d"].name}))["p_max_bar"]
    return None if limit is None else limit * 1.0e5


# --- a body ---------------------------------------------------------------------------------------------------------------------

def mantle_redox_diw(body, star_distance_au, water_lost, seed):
    """
    The oxygen fugacity of the mantle of a body whose air is not drawn (airless by its class, or by loss), log10 units above
    iron-wuestite: the recipe's redox rows (`mixture_rocky.draw_redox`) at the body's own mass and age. `None` for a giant.
    The rows are drawn in a stream of their own, from `seed`: how many rows the subject supports follows its temperature and water, and a count taken from the unit's stream moved every body drawn after.
    """
    if not planet_type.has_ground(body):
        return None
    subject = mixture_subject.subject_of_body(body, ts_k=body.surface_temperature, pressure_bar=AIRLESS_PRESSURE_BAR,
                                              ocean_present=False, long_lived_geology=False, water_lost=water_lost,
                                              star_distance_au=star_distance_au)
    with _draw_stream(seed):
        return mixture_rocky.draw_redox(subject, mixture_draw.draw_recipe(subject), {})


def ice_albedo_law(body, albedo, surface_w):
    """
    The Bond albedo as a function of the surface temperature for a body with surface water (GEN.972, `climate_branches`): the albedo drawn is the
    ice-free value (rock, ocean and cloud), the ice-covered one is the stand-in `climate_branches.ICE_COVERED_ALBEDO` scaled to the colour of the body's
    star as the frozen range is (`albedo_color.shifted_range`, GEN.912), never under the ice-free value. `None` for a giant and for a body with no surface water:
    those keep the albedo they drew.
    """
    if not planet_type.has_ground(body) or not surface_w or surface_w * body.mass <= 0.0:
        return None
    star_temperature = getattr(getattr(body, "star", None), "temperature", None)
    covered = albedo_color.shifted_range((climate_branches.ICE_COVERED_ALBEDO,) * 2, "frozen", star_temperature)[0]
    return climate_branches.IceAlbedoLaw(ice_free=albedo, ice_covered=max(covered, albedo))


def cloud_law_of(body, starlight_w_m2, star_distance_au):
    """
    The cloud terms (`cloud_albedo.CloudLaw`, GEN.974) of a body that has the ice law (the caller leaves the others, a giant and a body with no surface water, without). The deck needs the
    body locked 1:1 to its star; the spin is drawn after the air, so the lock is the estimate of `cloud_albedo.tidally_locked` for a planet and true for a moon (a moon's tide is
    its planet's, and nearly every moon is locked; stand-in 6.199 CA5).
    """
    star = getattr(body, "star", None)
    if getattr(body, "is_moon", False):
        locked = True
    else:
        age_s = star_age.of_star(star, "a body's steam limit") * 1.0e9 * 3.15576e7
        locked = bool(star_distance_au and getattr(star, "mass", None)
                      and cloud_albedo.tidally_locked(body.mass, body.radius * 1000.0, star.mass, star_distance_au * constants.AU_M, age_s))
    return cloud_albedo.CloudLaw(starlight_w_m2=starlight_w_m2, locked=locked)


def own_heat_w_m2(body):
    """The heat a body with a surface carries out through it, W/m2: the flow of its interior and of its tides as they stand (`interior_heat.update_heat`, the one
    writer of both), 0 for a body with neither. It is the flux its surface balance takes beside the starlight (`Setting.internal_flux_w_m2`, GEN.1111, GEN.1932)."""
    return (getattr(body, "internal_heat_flux_w_m2", None) or 0.0) + (getattr(body, "tidal_flux_w_m2", None) or 0.0)


def airless_state(law, starlight_w_m2, start_temperature_k, internal_flux_w_m2=0.0):
    """
    The mean surface temperature and the Bond albedo of a body with surface water and no air (GEN.972): the fixed point of the starlight it absorbs at the albedo
    the ice law gives its temperature (`climate_branches.settle`), reached from `start_temperature_k`, so a far icy moon is bright and cold as the ice it keeps
    makes it and a warm one is not. The temperature is the equilibrium one at the albedo returned (greenhouse quantity 0), with the body's own heat
    `internal_flux_w_m2` in it (GEN.1932; left out, an icy body with no star was stored at the 2.725 K floor whatever heat it carried out, GEN.1945).

    Returns:
        tuple: `(temperature_k, albedo)`.
    """
    branch = climate_branches.settle(lambda albedo: climate_draws.equilibrium_temperature_k(albedo, starlight_w_m2, internal_flux_w_m2), law, start_temperature_k)
    # the numbers GEN.412 stores reproduce the temperature exactly
    return climate_draws.equilibrium_temperature_k(branch.albedo, starlight_w_m2, internal_flux_w_m2), branch.albedo


SUN_TEMPERATURE_K = 5772.0
"""float: The temperature the runaway limit is taken at for a body whose star has none (an ejected body): the Sun's (IAU 2015 nominal)."""


def _steam_possible(body, albedo, starlight_w_m2):
    """
    Whether the body can hold its water as steam (GEN.1329): its effective flux, the starlight in the Sun's at the Earth plus its own heat flow (the
    interior's and the tide's) as the starlight that would absorb the same, is past `orbits.runaway_limit_flux` of its star, mass and rotation (`runaway_history.limit_flux_of`, GEN.2013; the limit the
    water-loss history and the steam-branch start already use). A hot steam air radiates about 280 W/m2 [R3236] whatever it
    absorbs, so under the limit it cools and the water returns to the surface; a body with no star (an ejected one) is held to the Sun's limit. No draw.
    """
    own_w_m2 = (getattr(body, "internal_heat_flux_w_m2", None) or 0.0) + (getattr(body, "tidal_flux_w_m2", None) or 0.0)
    star = getattr(body, "star", None)
    temperature = getattr(star, "temperature", None) or SUN_TEMPERATURE_K
    if not body.mass:
        return True
    reference = tuning.RUNAWAY_FLUX_REFERENCE_W_M2
    effective = starlight_w_m2 / reference + 4.0 * own_w_m2 / (reference * max(1.0 - albedo, 0.05))
    return effective > runaway_history.limit_flux_of(body, temperature, _kg_to_mearth(body.mass))


def surface_ice_kg(body):
    """The mass, kg, of each ice of `ICE_VAPOR_FORMULAS` the body holds (`ice_species.FIELD_OF` columns times its mass), a formula with none left out: the reservoirs the air of the body stands in contact with (GEN.1675)."""
    mass = getattr(body, "mass", None) or 0.0
    held = {formula: (getattr(body, ice_species.FIELD_OF[formula], None) or 0.0) * mass for formula in ICE_VAPOR_FORMULAS}
    return {formula: kg for formula, kg in held.items() if kg > 0.0}


class _BodySubject:
    """`Setting.subject_of` of a body: `(ts_k, pressure_bar, ocean_present, long_lived_geology) -> Subject` of the mixture draw. A class and not a closure so that a setting can be pickled
    for a process pool (TEST.805)."""

    def __init__(self, body, water_lost, star_distance_au):
        self.body = body
        self.water_lost = water_lost
        self.star_distance_au = star_distance_au

    def __call__(self, ts_k, pressure_bar, ocean_present, long_lived_geology):
        return mixture_subject.subject_of_body(self.body, ts_k=ts_k, pressure_bar=pressure_bar, ocean_present=ocean_present,
                                               long_lived_geology=long_lived_geology, water_lost=self.water_lost,
                                               star_distance_au=self.star_distance_au)


def setting_with_water(setting, body, surface_w, water_lost):
    """
    `setting` for the same body holding `surface_w` (mass fraction) of surface water and with the water `water_lost` (GEN.1921: the water the body had at an earlier age, before escape stripped part of it): the ocean it covers, the
    water and the mantle's share (the bulk water less the surface's) and the flag the mixture subject reads. A setting with no ground (a giant) is returned as it is.
    """
    subject = setting.subject_of
    if setting.giant or not isinstance(subject, _BodySubject):
        return setting
    return replace(setting, ocean_cover=hydrosphere.ocean_cover(body, surface_w), water_kg=surface_w * body.mass,
                   mantle_water_kg=max(0.0, (body.water_mass_fraction or 0.0) * body.mass - surface_w * body.mass),
                   subject_of=_BodySubject(body, bool(water_lost), subject.star_distance_au))


def setting_of(body, *, albedo, starlight_w_m2, star_distance_au, heat, surface_w, water_lost):
    """
    The `Setting` of a planet or moon whose class has an air: from its mass, radius, gravity and bulk composition, the heat its
    interior has released (`interior_heat.Heat`, `None` for a body with no interior), the surface water (`hydrosphere.draw_surface_water`)
    and the starlight it absorbs.
    """
    giant = not planet_type.has_ground(body)      # GEN.1334: a planet under a deep envelope is solved at the 1 bar level as a giant is
    gravity = body.gravity * constants.EARTH_GRAVITY
    rock = radiogenic.rock_of(body)
    flux = 0.0 if heat is None else heat.flux_w_m2
    star = getattr(body, "star", None)
    age_gy = star_age.of_star(star, "a body's air")
    star_mass_kg = getattr(star, "mass", None)
    orbital_speed = (math.sqrt(constants.G * star_mass_kg / (star_distance_au * constants.AU_M))
                     if star_mass_kg and star_distance_au and star_distance_au > 0.0 else None)

    subject_of = _BodySubject(body, water_lost, star_distance_au)

    ice_law = ice_albedo_law(body, albedo, surface_w)
    return Setting(
        steam_possible=giant or _steam_possible(body, albedo, starlight_w_m2),
        gravity_m_s2=gravity, radius_m=body.radius * 1000.0, mantle_kg=0.0 if giant else rock.silicate * body.mass,
        released_j=0.0 if heat is None else heat.released_j, heat_flux_w_m2=flux,
        ocean_cover=0.0 if giant else hydrosphere.ocean_cover(body, surface_w), water_kg=0.0 if giant else surface_w * body.mass,
        absorbed_flux_w_m2=max(greenhouse.absorbed_flux_w_m2(starlight_w_m2, albedo), MIN_ABSORBED_FLUX_W_M2),
        released_at_seal_j=interior_heat.released_by(body, min(age_gy, waterworld_carbon.SEAL_TIME_GY)),
        mantle_water_kg=0.0 if giant else max(0.0, (body.water_mass_fraction or 0.0) * body.mass - surface_w * body.mass),
        subject_of=subject_of, age_gy=age_gy,
        bulk_water_fraction=0.0 if giant else (body.water_mass_fraction or 0.0), giant=giant,
        internal_flux_w_m2=giant_draw.own_flux_w_m2(body) if giant else own_heat_w_m2(body),      # GEN.1932: the own heat of every body with a surface, not only of one with no star
        haze_draws=aerosols.draw_haze_draws(aerosols.haze_stream_of(body)),
        star_temperature_k=getattr(star, "temperature", None), hottest_star_k=hottest_star_k(star, star_distance_au), orbital_speed_ms=orbital_speed,
        far_uv=aerosols.far_uv_of(star, star_distance_au),
        starlight_w_m2=starlight_w_m2, albedo_law=ice_law,
        cloud_law=None if ice_law is None else cloud_law_of(body, starlight_w_m2, star_distance_au),
        late_accreted_percent=record_of(body).late_accreted_percent,
        ice_kg=None if giant else surface_ice_kg(body), cycle_share=abundance_tier.cycle_share(body))
