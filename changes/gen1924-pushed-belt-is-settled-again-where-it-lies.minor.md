**Headline:** A belt that the spacing step pushes outward is now settled again where it lies, so its mass, largest body, density word and members agree with each other (some belts stored members and a mass of zero).

### Fixed
- GEN.1924: `validation.shift_belt` moved a belt's middle and edges and left the mass, the largest body and the density word it had at its old place, while the members were drawn later from the new place. Past the first push the two disagreed: a belt born at 2.11 AU with 5.2e17 kg had members of 1.7e23 kg once pushed to 2.75 AU, and the member promotion (`belt_planets.promote`, `mass_kg - member`) took the mass to 0, so the belt page showed members with no mass (and divided by it). `AsteroidBelt.shift_by` now moves the belt and settles it again as `implant` and `shorten_to` do (`_resettle`, members drawn again on next use); `shift_belt` calls it. The mass the belt formed with is unchanged; what the star's age of collisions leaves of it is worked out for the new place.
- Reuse: `_resettle`, `_STARS`, the `shorten_to` path. No guard that hides a zero mass: the cause was the stale state.

generation-output: changed
generation-affects: belts
