**Headline:** A thick ice lid over a cold, low-heat water world is ice Ih only down to the ice III triple point; the water under it is stored as high-pressure ice.

### Fixed
- A body whose water is all lid (little internal heat, a lid heavier than the water) kept the whole column as ice Ih under hundreds of megapascals and stored no high-pressure ice, so its base pressure read 660 MPa with `hp_ice_km` empty. The column now ends its Ih at the ice III triple point (about 209 MPa) and stores the rest as high-pressure ice.
