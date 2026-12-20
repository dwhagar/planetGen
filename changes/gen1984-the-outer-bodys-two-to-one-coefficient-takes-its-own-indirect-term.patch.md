**Headline:** The forced eccentricity of the outer planet or moon of a pair near the 2:1 resonance now uses the indirect term of its own disturbing function, so it is right off resonance as well as at it.

### Fixed
- GEN.1984: `resonant_chains.outer_coefficient(2, alpha)` subtracted `2 alpha`, which is the indirect part of the INNER body's term; the outer body's own is `1 / (2 alpha^2)`. The two are equal only at exact resonance (`alpha^3 = 1/4`), so the table value 0.4284 stays, and off resonance the old coefficient was 20 percent low at 5 percent inside and 50 percent high at 5 percent wide (the outer member's forced eccentricity, and the tide's heat that follows from it, was 0.63 to 2.25 times too small or too large at those offsets; 1.2 percent at the captured offset of 0.002). The new values equal the Fourier projection of the exact disturbing function at 5 offsets from -0.05 to +0.05. Test: `tests/test_resonant_chains.py`.

generation-affects: fill
