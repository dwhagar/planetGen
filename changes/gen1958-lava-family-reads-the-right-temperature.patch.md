**Headline:** A body that is not tidally locked is in the lava family only when its mean surface is molten, while a locked body keeps it from its dayside.

### Fixed
- GEN.1958 (bug): `mixture_draw.family_of` put a hot-zone body in the lava family when its dayside temperature `tp_k` (the equilibrium temperature times a dayside factor, fixed before the solve) was at or above 1,400 K, though the stored surface temperature is the mean the solve ends at, which came out at 1,117 K for one Earth mass at 0.05 AU of a Sun-like star and 1,401 K at 0.06 AU of an F5 star: a "lava world" under its melting point, with the vapor of a melt. A planet the star's tide has stopped keeps one side under the star, so its dayside is molten and the lava family reads `tp_k` as before. A planet that is not locked (and a moon, which turns its sides to the star by its planet's day) has no lasting day side, so the lava family now reads its mean surface temperature `ts_k`. The subject of a body carries `tidally_locked` (1 for a planet whose despin time, `cloud_albedo.tidally_locked`, is under its star's age) beside its other optional quantities. No generated body of the census base takes the lava family (0 of 1,893) either way.

generation-affects: fill
generation-output: changed
