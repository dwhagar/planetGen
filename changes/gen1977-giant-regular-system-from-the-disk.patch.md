**Headline:** A giant has a regular moon system when it formed a circumplanetary disk, which its mass against the protoplanetary disk's thermal mass allows, instead of by an even chance.

### Fixed
- GEN.1977 (bug): `Planet._draw_moons` gave every giant an even chance of a regular satellite system whatever its mass and place, a game rate. The chance is now the one that the giant formed a circumplanetary disk (`physics/giant_disk.py`): the planet's mass over the thermal mass of the disk where it formed (`(H/R)^3` of the star's mass, with the passive-nebula temperature of the luminosity the star's disk saw), none at or below 2.1 thermal masses, certain at 7.2 and above, a rise with the logarithm of the ratio between. A giant that formed no disk builds no regular moon and no disk system (`generate_moons(regular=False)`), and still draws its captured moon of planet size (GEN.1157), which needs no disk. The moons a disk makes keep the history the generator had (the room in the Hill sphere, the tide, the evection resonance). Registry rows GCD1 to GCD4 (6.343) and sources R5392 (the survey of circumplanetary disks) and R5397 (moons in planet scattering); named gaps: migration, scattering, an ice giant's impact disk. Tests: `tests/test_giant_disk.py`.

generation-affects: fill
generation-output: changed
