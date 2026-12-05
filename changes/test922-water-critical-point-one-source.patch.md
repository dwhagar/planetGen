**Headline:** The cloud model reads water's critical temperature from the gas table again, with no copy of the constant.

### Fixed
- TEST.922: `test_saturation_single_source` was red on main because `WATER_CRITICAL_K` came back in `physics/radiative_convective.py` (PR 7580, GEN.1781: the cloud of a hot water air follows water's density contrast to the critical point). `liquid_contrast` now reads `gases.gas("H2O").critical_temperature_k` where it uses it, as `hydrosphere.water_boiling_k` does, and the module constant is gone; `test_the_cloud_thins_to_nothing_toward_the_critical_point_with_no_step` reads the same value from the gas table.

generation-affects: none
generation-output: unchanged
