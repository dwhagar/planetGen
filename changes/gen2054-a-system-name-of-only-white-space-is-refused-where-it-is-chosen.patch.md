**Headline:** A system name of only white space is refused where it is chosen, instead of stopping the naming of the whole system.

### Fixed
- GEN.2054: A system's stars are named from the first word of its name, and a name of only spaces, tabs or line breaks has no word, so the naming of the whole system stopped. `planetgen system --name '  '`, or a system file whose name was blank, ended with "list index out of range" and a held run; `planetgen phenomenon --anchor-system --name '  '` ended in a traceback; and `POST /api/systems` with such a name answered 400 "system generation failed: list index out of range". Each now refuses the name before anything is generated, saying it has nothing but white space and that leaving the name out draws one, as renames already refused a blank name. A lone phenomenon (a nebula, or a black hole or neutron star with no system) is refused such a name too, where it was saved blank before.
- A system file's name now follows the rules of `--name`: it must be text (a number in its place stopped the naming the same way) and at most 200 characters.
- An empty name is still no name: a name is drawn, as before. A name with a letter in it is taken as it was.

generation-affects: none
generation-output: unchanged
