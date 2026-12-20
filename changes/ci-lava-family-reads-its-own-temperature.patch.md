**Headline:** A hot-zone body that is not tidally locked and is called a lava world by its mean surface temperature no longer stops the air with "a surface at 334 K is not molten": the vapor is read at the temperature the family was chosen by.

### Fixed
- **The lava vapor was read at the wrong temperature after GEN.1958.** `mixture_draw.family_of` chooses the lava family by `_melting_temperature` (the dayside of a locked body, the mean surface `ts_k` of one that is not), but `_draw_family` still read the vapor at `tp_k`, which is far cooler for such a body, so `mixture_lava.vapor_mixture` refused it as not molten. `vapor_mixture` takes the temperature the caller chose (`temperature_k`) and the draw passes `_melting_temperature`. A test builds that case.

**Generation affects:**
- the air of a hot-zone body that is not tidally locked and whose mean surface is molten (it raised before, so the stored rows and the pinned cases of `tests/test_surface_air.py`, the Earth analog baseline and the deferred-sector tests that hit it change).
