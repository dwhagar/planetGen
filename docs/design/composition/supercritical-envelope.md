# The supercritical water envelope (GEN.1910)

Status: built (Lane 02, 11-29). Boss chose it on the GEN.1868 card (1:59 AM EST 11-29): worlds whose steam air reaches 1 to 16 GPa are water worlds with a supercritical water envelope, class X, not an atmosphere on the IR16 row.

## What the generator did before

A body whose water is past its runaway limit holds all of it as steam (`surface_air`, the steam start of GEN.1238). On a 0.3 to 1 Earth-mass body with 5 percent of its mass in water that is a steam air of 1 to 16 GPa (P = M g / 4 pi R^2). The greenhouse table is fitted to 1,000 bar (`greenhouse_table.PRESSURE_MAX_PA`, 1e8 Pa; the radiative model does not converge above it), and above that `greenhouse_table._deep_air_rise` (registry row IR16) carried the temperature up the ideal-gas adiabat. Six of 200 seeded keys sat there at 0.9 to 16 GPa and 930 to 3,500 K, temperatures no model supported.

## What the sources say

* Above its critical point (647.096 K, 22.064 MPa) water has no distinction between its gas and its liquid; the line between "gas" and "supercritical fluid" is only a switch of the equation of state, and a water-rich sub-Neptune has no distinct surface anywhere near its radiating layer [R5383].
* A steam atmosphere is connected to the hydrosphere at 1,000 bar in the interior models of irradiated ocean planets, and the equation of state used there (valid to 10 GPa) is a separate piece from the atmosphere above it [R5384].
* The equations of state for the water below that are collected in [R1754]; the generator does not need them to store a body's air, only to say where the air ends.

## The rule

A body whose steam-dominated air (steam at least `tuning.ENVELOPE_WATER_SHARE`, 0.5 of the moles) would stand over `tuning.ENVELOPE_START_PA` (1e8 Pa, 1,000 bar) is stored at the 1,000 bar level of the same mixture: every partial is scaled to the cap, the composition is unchanged, the temperature is the table's at 1,000 bar, where it is fitted (`surface_air`, the fixed point). The water under that level is the envelope; the body's hydrosphere keeps all of its water (the air was never the water ledger). Registry rows IR22 (the start pressure) and IR23 (the steam share), tier T6, tweak L0.

* **Not every deep steam air is an envelope.** A body whose 1,000 bar level is under the critical temperature of water has no supercritical fluid at the top: the steam condenses and the body settles on the cool air with its ocean, as every other body past the runaway limit does when the hot branch has no steady state (GEN.1864). Key 114 of the seeded scan (3.0 GPa and 1,069 K on the adiabat) is that case: it is a 309 K ocean world now.
* **Class.** `class_domains.water_envelope` reads the stored pressure (1,000 bar), the steam share and the surface temperature (over 647 K): no column of its own. Class X (`planet_class_fit.json`) fits a body by its ammonia-water conditions or by `water_envelope` equals 1 (`FitClass.alternatives`: the way that needs the fewest values moved); the ammonia-water worlds are unchanged. X is named "Water world", and its text says both.
* **What it reads.** An envelope world has no ocean (over the critical temperature none stands), no ground and no habitability; what the other stages read of its air, temperature and albedo is the 1,000 bar level.

## What it does not do

* It does not model the envelope's depth, density or base (no equation of state is evaluated; the radius and bulk density of the body are as before).
* It does not move deep airs of other gases: a CO2 air over 1,000 bar still takes IR16 above the table (none was seen in the scans).
* 1,000 bar is the model's range and the pressure a published interior model connects at, not a measured boundary; the share of 0.5 is a round number. Both are registered stand-ins with the replacement named.

## Census

`/mnt/project-files/reports/gen1910-envelope-census-2026-11-29/` (the seeded scan of keys 0 to 199 before and after, and the generated sample).
