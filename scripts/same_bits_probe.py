"""
Prints, or writes, the exact bits of a fixed battery of orbit-kernel results (GEN.2192).

    python scripts/same_bits_probe.py            # print the battery as JSON
    python scripts/same_bits_probe.py --write    # rewrite src/tests/data/same_bits_reference.json

Each case is a closed-form Kepler step (`kepler.universal_step`, the compiled `state_kernel.step_many` that must agree with it, and the Wisdom-Holman map of `physics/wisdom_holman`) on a fixed state; the result is
written with `float.hex` so a single differing last digit shows. `tests/test_same_bits.py` compares the battery run on the machine with the stored reference and names the first differing case.
"""

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np  # noqa: E402

from planetgen.physics import constants, kepler, perturbed_pass, state_kernel, wisdom_holman  # noqa: E402

G = constants.G
SUN = 1.989e30
AU = 1.495978707e11
REFERENCE = os.path.join(os.path.dirname(__file__), "..", "src", "tests", "data", "same_bits_reference.json")


def _hex(values):
    return [float(v).hex() for v in values]


def _state(e, a_au, phase):
    a = a_au * AU
    r = a * (1.0 - e * e) / (1.0 + e * math.cos(phase))
    speed = math.sqrt(G * SUN / (a * (1.0 - e * e)))
    return ((r * math.cos(phase), r * math.sin(phase), 0.1 * r), (-speed * math.sin(phase), speed * (e + math.cos(phase)), 0.01 * speed))


CASES = (("circular", 0.0, 1.0, 0.3, 1.0e7), ("earth", 0.0167, 1.0, 1.0, 3.0e8), ("comet", 0.97, 5.0, 0.2, 5.0e7), ("near_parabolic", 0.9999, 30.0, 0.1, 2.0e9),
         ("hyperbolic", 1.4, 2.0, 0.5, 4.0e8), ("many_orbits", 0.3, 0.1, 2.0, 5.0e9))


def battery():
    """The cases as `{name: {kind: [hex of 6 numbers]}}`."""
    out = {}
    for name, e, a_au, phase, dt in CASES:
        if e >= 1.0:
            position, velocity = _state(0.0, a_au, phase)
            velocity = tuple(1.6 * v for v in velocity)
        else:
            position, velocity = _state(e, a_au, phase)
        closed = kepler.universal_step(position, velocity, G * SUN, dt)
        states = np.array([[*position, *velocity]])
        compiled, _ = state_kernel.step_many(states, np.array([G * SUN]), np.array([dt]))
        out[name] = {"universal_step": _hex([*closed[0], *closed[1]]), "state_kernel": _hex(compiled[0])}
    bodies = [perturbed_pass.Body(1.898e27, 7.0e7, *_state(0.048, 5.2, 0.0)), perturbed_pass.Body(5.683e26, 6.0e7, *_state(0.056, 9.58, 2.0))]
    moved = wisdom_holman.advance(SUN, bodies, 5.0e6, 200)
    out["wisdom_holman"] = {"jupiter": _hex([*moved[0].position_m, *moved[0].velocity_m_s]), "saturn": _hex([*moved[1].position_m, *moved[1].velocity_m_s])}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(battery(), indent=1, sort_keys=True)
    if args.write:
        with open(REFERENCE, "w", encoding="utf-8") as handle:
            handle.write(text + "\n")
    else:
        print(text)


if __name__ == "__main__":
    main()
