**Headline:** The magnetic answer of a thin or slowly stirred ocean is two thirds of what it was: the shell's own factor is a third, not a half.

### Fixed
- **The thin-shell induction number had a divisor of 2 where the shell gives 3** (GEN.1940, bug). An ocean in a changing field answers as a conducting shell with `|A| = x / sqrt(1 + x^2)`. The field drives a current sheet `K sin(theta)` in the shell, `K = i omega sigma h r (B + B_i) / 2` by Faraday's law round a circle of latitude, and that sheet makes the uniform field `B_i = -(2/3) mu0 K` inside itself, so `x = omega mu0 sigma h r / 3`. `magnetism._ocean_and_core_moment` divided by 2. An ocean many skin depths thick answers with 1 either way (Europa's 100 km ocean: 0.9993 where it read 0.9997, 103 nT at the equator as before); an ocean with `x` under 1, a thin layer, a weak brine, a partial cover or a field that turns slowly, had half again the induced moment it has, and its core, which answers the field the ocean lets through, answered a little less than it does.
- The check is from first principles and uses no formula of the module: a sheet `K sin(theta)` on a sphere is a dipole of `(4 pi / 3) r^3 K`, so 10 cm of sea water on a moon with no lid answers with `(2 pi / 3) omega sigma h r^4 B`.
- In the review's census of 120 systems the induced moment changes on 494 of the 767 bodies that have one, to between two thirds and 1.006 of what it was (median 0.99), and no other stored number changes.

Boss chose "Use the derived factor, one third" on the question card (12-01).

generation-affects: fill
generation-output: changed
