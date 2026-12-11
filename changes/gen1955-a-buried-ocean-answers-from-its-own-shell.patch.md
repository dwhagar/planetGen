**Headline:** The magnetic answer of an ocean under ice is that of the ocean's own shell, not of the whole body: smaller by the cube of the shell's radius over the body's.

### Fixed
- **The induced dipole of a buried ocean was sized by the body's radius** (GEN.1955, bug). A current sheet `K sin(theta)` on a sphere of radius `r` is a dipole of `(4 pi / 3) r^3 K`, and the sheet runs where the ocean is: at the top of the ocean, under its ice. `magnetism._ocean_and_core_moment` worked the answer of the shell at the shell's radius and then cubed the body's radius for the moment, so an ocean under a lid had the dipole of a conductor that reaches the surface, `(R / r)^3` too large: 1.04 under Europa's 20 km, 1.14 under 100 km on a Callisto-size moon, 1.19 under 150 km on a Ganymede-size one, 2.4 under 300 km on a 1,200 km body. At the pole of a thick ocean that dipole was stronger than the field that drives it, which no induced current is.
- The shell's radius is now cubed (`shell_radius_m`, the same number the answer is worked at). Europa under 20 km of ice: 3.77e18 A m2 where it had 3.92e18, 99 nT at its equator where it had 103. Against a perfect conductor of the moon's own size, the measure Galileo's fit of about 0.97 uses, that is 0.96 where the code gave 0.9993. A body whose ocean has no lid (a surface sea) is unchanged, and so is the core's part, which already used the core's radius.
- The check is from first principles and uses no formula of the module: the dipole's field at the pole of the shell is `mu0 m / (2 pi r^3)`, the answer times the driving field, so it comes within 1 percent of that field for a thick ocean and never passes it; the same ocean with no lid on a body of the shell's size has the same dipole; a lid as thick as the body leaves none.
- CENSUS LINE TO COME

generation-affects: fill
generation-output: changed
