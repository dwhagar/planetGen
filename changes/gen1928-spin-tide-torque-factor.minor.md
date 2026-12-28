**Headline:** The spin and moon tide torque is half as strong as it was, matching the standard Q the rest of the tide chain uses.

### Fixed
- `spin_torques.GRAVITATIONAL_TORQUE_FACTOR` is 3/2, not 3 (GEN.1928; stand-in TQ1 changed in place): the torque with `b_g = k2/Q` carries 3/2, so spin and moon tides ran twice too fast against the eccentricity tide. Earth and Moon: the lunar torque now gives the measured 2 ms per century. Locked planets and moon orbits change: a paired census and an epoch (cloud).
