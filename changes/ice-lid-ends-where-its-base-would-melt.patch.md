**Headline:** A thick ice lid over a cold, low-heat water world is ice only down to the melting pressure of its base; the water under it is stored as high-pressure ice.

### Fixed
- A body whose water is all lid (little internal heat, a lid heavier than the water) kept the whole column as lid under hundreds of megapascals and stored no high-pressure ice, so its base pressure read 660 MPa with `hp_ice_km` empty. The lid now ends at the pressure where its base temperature melts ice (`liquidus_pressure_pa`, about 630 MPa at the melting point) and the rest is stored as high-pressure ice.
