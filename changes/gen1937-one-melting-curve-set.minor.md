**Headline:** The interior, the tide and the lava surface now read one melting curve: the solidus is the sourced liquidus less the melt range.

### Changed
- `tidal_heating.liquidus_k` is the liquidus of the source ([R2857]: 1,875 K at the surface, 4,721 K at the core-mantle boundary) and `solidus_k` is that less `MELT_RANGE_K` (1,425 K at the surface, 4,271 K at the boundary); the second Simon-Glatzel set (`SOLIDUS_*`) is gone and `interior_heat.liquidus_k` is the same function (GEN.1937, Boss 12-01; registry row TH13). Tide heat, melt fractions and the melt depth of a hot surface move: a paired census and an epoch (cloud).
