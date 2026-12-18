**Headline:** Four small faults from the bug hunt are fixed: a shared capital system goes to the lowest polity id, a plan cannot add a planet inside its star, a companion star's belt member page uses its own belt order, and one stand-in row names a test that exists.

### Fixed
- When two polities have their capital in one system, the system goes to the lowest polity id, as the claim pass already does; the pass read the polities highest id first and the comment said the opposite.
- A plan that adds a planet is refused when the planet's inner edge lies inside the radius its star's history has emptied of planets, the same floor a move keeps.
- The member page of a belt that orbits a companion star asks for the planet at the belt's own place among that star's belts, not at 1.
- Stand-in row TQ6 names `test_one_star_with_constant_q_is_the_closed_form_despinning`, which exists.

generation-affects: none
generation-output: unchanged
