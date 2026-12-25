**Headline:** The orbit integrators now have conservation, step-halving and eccentric close-pass tests, and the reason the fixed-step leapfrog is not enough is a test.

### Added
- `tests/test_integrator_robustness.py` (TEST.977): energy, angular momentum and the Laplace vector held over 2,000 steps of `kepler.universal_step` up to e = 0.999; one step against two halves and four quarters; a step forward and back through an eccentric periapsis; `state_kernel.step_many` against the universal step at e = 0.99; and a fixed-step leapfrog losing more than 1e-4 of its energy over an e = 0.99 orbit while the GEN.343 pass keeps it under 1e-8.
