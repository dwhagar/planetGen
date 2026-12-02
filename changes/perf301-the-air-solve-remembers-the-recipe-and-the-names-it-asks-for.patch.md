**Headline:** The air solver remembers two things it asked for again at every trial, so a world's air solves faster; no generated number changes.

### Changed
- `mixture_draw.draw_mixture` remembers the recipe draw of a frozen subject from one seed (`RECIPE_MEMORY`, 512 draws): a fixed point draws the same recipe at every trial of its root search, and the draw is a function of the seed and the subject alone, so the later trials read it again. `required_inputs` remembers the names it works out per class and recipe table. Measured on 4 seeds (90 bodies): every stored temperature and pressure is the same to the last digit, and generation takes 8 percent less (182 s to 168 s) (PERF.301).

generation-affects: none
