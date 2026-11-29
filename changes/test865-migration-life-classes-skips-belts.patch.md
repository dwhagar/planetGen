**Headline:** The saved-system life class test looks for a life class on planets only, not on belts.

### Fixed
- **`test_a_saved_system_keeps_the_class_and_the_classes_it_supports` was red on MySQL (TEST.865).** Its seed scan read `p.life_class` on every body of `all_planets`, and a belt (`body_type` "a") has no life class; the rest of the test already skips belts. The scan now skips them the same way. No generator change.

generation-output: unchanged
generation-affects: none
