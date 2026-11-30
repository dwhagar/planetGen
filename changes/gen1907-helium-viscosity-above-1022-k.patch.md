**Headline:** A hot helium-rich giant no longer goes round a cycle of 1.5 K and is stored unsettled: the haze's fall through its air read helium's viscosity as 19.6 uPa s from 1,022 K up instead of the 44.8 uPa s it has there.

### Fixed
- **Helium's viscosity jumped from 44.8 to 19.6 uPa s at 1,022 K (GEN.1907).** The Chapman-Enskog viscosity was refused above a reduced temperature of 100, which is 1,022 K for helium, and the haze's fall (`aerosols._viscosity_pa_s`) then took the gas's 300 K value, so a giant of 1 bar with 83 percent hydrogen and 14 percent helium at 1,215 K had a haze that changed by 5 percent between 1,215.36 and 1,215.38 K and its temperature went round a two-state cycle for 60 steps. Above 100 the Neufeld integral is its own power law, so the viscosity now goes on by it (46 uPa s at 1,000 K measured, 45 from the form); that giant settles, and so do the other six of the first fourteen seeds. A helium air above 1,022 K has a different haze than before; no other tabled gas is over 100 below 3,200 K.

### Changed
- **The stand-in registry has the carry-on (HZ6, tier T5, tweak L0).**

generation-affects: fill
