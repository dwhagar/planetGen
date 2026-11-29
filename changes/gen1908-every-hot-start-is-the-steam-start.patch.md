**Headline:** A body past its runaway limit with water finds the same air from every start over the critical temperature of water, not the air the number it was given happens to fall into.

### Fixed
- **A body with two steady states found one by its hot start (GEN.1908).** With the fall of GEN.1864 on, a steam-start body whose air has a steam-rich steady state under the critical point and a cool one gave 586 K (7.9 MPa, ocean) from 1,500 K and 302 K (27 kPa) from 1,000 K (a seeded body of key 213), and 391 K (175 kPa, ocean) from 1,500 K and 608 K (10.9 MPa, no ocean) from 1,000 K (key 349). Every start over the critical temperature of water now begins on the steam start (`tuning.RUNAWAY_START_TEMPERATURE_K`, 1,500 K, or hotter when the airless temperature is), so the steam branch has one answer; the cool answer a cold start finds is the other branch, as before. The generator's own starts are already 1,500 K or more for a steam body (32 of 32 hot starts of water bodies over 12 seeds), so no generated air changes; a start of 647 to 1,500 K was reachable only from a test.

generation-affects: none
