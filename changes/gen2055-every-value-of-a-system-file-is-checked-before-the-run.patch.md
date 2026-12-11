**Headline:** Every value of a system file is checked before anything is generated, so a wrong one is refused by name instead of being read as yes, failing the save or stopping the run.

### Fixed
- GEN.2055: `planetgen system --system-file` set each value of the file on the run as it came, and checked only `star_type`, `num_orbits` and `name` first. A yes or no written as text was read as yes (`"planets": "no"` built a system of planets and stored the request for them, and `"max_planet_flavor": "no"` turned the most flavor on), an age other than young or old failed the save after the whole system was built ("Check constraint 'system_configs_chk_8' is violated"), a flavor chance above 1 was taken, and a flavor chance written as text, a `slots` that is not a list, or a slot condition whose quantity is not text stopped the run with a Python error (a TypeError or AttributeError from the generator's own code). Each value is now held to the rule of its option before anything runs, and a file that breaks one is refused with the key and its value: the yes/no keys and `max_planet_flavor` take true, false or null; `age` takes "young", "old" or null; `flavor_chance_system` and `flavor_chance_planet` are numbers from 0 to 1; each slot is null or an object whose `type` is "planet" (the default) or "asteroid_belt", with `moons` a whole number of 0 or more and its conditions read as before.
- The system form's file box refuses such a file in the same words, where it started a run that failed or ran with the wrong value.
- A system file's name is held to the one rule of `--name` (GEN.2054).
- The example system file in the command-line reference names its slots' conditions; its slots named class letters (`"planet_class"`), which a slot no longer takes, so a run of the example failed.

generation-affects: none
generation-output: unchanged
