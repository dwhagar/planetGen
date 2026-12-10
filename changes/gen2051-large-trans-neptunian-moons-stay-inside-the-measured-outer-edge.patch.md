**Headline:** The moons of the large bodies of a star's trans-Neptunian belt no longer sit hundreds of host radii out: every orbit is held inside 65 host radii, as far as the measured moons of Pluto, Haumea, Eris and Quaoar go.

### Fixed
- GEN.2051 (bug): after GEN.2050 the first moon of a large trans-Neptunian body is born at 3 to 4 radii and carried out, but the further moons (186 of 624 in 88 systems) kept the old log-uniform draw out to the stable limit (0.4895 of the Hill sphere): median 158 host radii, 128 of 186 past 61, where no measured moon of these bodies is (Pluto's five at 16.5 to 54.5, Haumea's two at about 31 and 61, Eris and Quaoar one each at about 32 and 24; under 0.8 percent of the Hill sphere). `planets.generate_moons` now holds the orbits of a `trans-neptunian-large` host to the lower of the stable limit and `tuning.LARGE_TNO_MOON_OUTER_RADII` (65 host radii). The spacing rule and the log-uniform shape are unchanged; what the six bodies cannot pin (the shape, a size-dependent edge, moons the surveys miss) is in the report. Stand-in row LT7 of section 6.346 of the gap-filling plan. New test in `tests/test_large_tno_moons.py`.

generation-affects: fill
generation-output: changed
