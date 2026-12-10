**Headline:** The argon a rock has made is the potassium-40 of the formation mix that has decayed, not today's potassium-40 grown by the age.

### Fixed
- GEN.2027 (bug): `mixture_rocky.rocky_inventory` took the argon as the 40K abundance of today (1.17e-4 of the potassium) times `e^(lambda age) - 1`. That form counts today's 40K as if it were the 40K at formation and grows it: it is right only at the age of the Solar System (4.568 Gyr) and off by `e^(lambda (age - 4.568 Gyr))` elsewhere, 20 times too much at 10 Gyr (seed 30015 stored 99.9 kPa of argon for 8.7 kPa). The inventory now takes the 40K of the formation mix (`radiogenic.formation_mix`, as `isotope_record` does, 1.48e-3 of the potassium) times `1 - e^(-lambda age)`, the share that has decayed, so a rock's argon saturates once its potassium is spent (92 percent of it by 4.568 Gyr). The two constants `K40_ABUNDANCE` and `K40_DECAY_PER_GY` come from `elements` and `radiogenic`, not typed in. At 4.568 Gyr the argon is unchanged to 0.13 percent.

generation-affects: fill
generation-output: changed
