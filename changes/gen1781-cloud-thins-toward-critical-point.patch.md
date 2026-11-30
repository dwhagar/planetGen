**Headline:** The radiative-convective model's cloud of a hot water air now thins to nothing toward water's critical point instead of switching off in one step at 640 K.

### Changed

- GEN.1781 (fix A): the share of the infrared that a cloud blocks (`Column.cloud_share`) used to be almost nothing just under 640 K, the top of the water table, and the Earth's whole share at 640 K and above (a surface with no saturation curve was taken as fully humid), a jump of about 46 W/m2 in the balance of a hot steam air that gave the solver a second root. It now follows the liquid-vapor density contrast of water, which goes to nothing at the critical temperature (647.1 K) as the critical scaling (exponent 0.325, stand-in IR22), taken against its value at the Earth's surface (288 K, where the share is fitted): whole at 288 K and under, 0.75 at 500 K, 0.52 at 600 K, nothing at the critical point, with no hand-picked start temperature. The humidity above the table's top is that of its last row instead of 1, so the surface has no step there either. The model is called by tests, fit scripts and measurements only, so no generated body changes until the greenhouse table is refit (Lane 02, GEN.1910).

generation-affects: none
