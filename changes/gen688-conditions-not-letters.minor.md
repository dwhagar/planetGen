**Headline:** A request for a planet names conditions, never a class letter: slots of a system file, the command line, the form and the test sample all take conditions, and the request only raises the odds

### Changed

- GEN.688 slice 1: a request is a list of conditions (`quantity` with `min`, `lt` or `equals`, the shape of the class table), judged on the finished planet and kept by the same odds method as a request for a habitable world: a draw that meets them stands and any other one time in ten, up to forty draws for the place. `generation/condition_request.py` holds the one parser (`parse`), the check (`meets`) and `conditions_of_class(letter)`, which types a class letter as the conditions of its row of the class table.
- A slot of a system file takes `conditions` (a list, or text such as `mass_earth>=1, mass_earth<10`) in place of `planet_class`; a slot that still names `planet_class` is refused in words that name `conditions`. The example system files are written in conditions. `system_config_slots` loses `planet_class` and gains `conditions` (migration 0286, numbered at merge: the train that merges takes the next free number).
- The command line has `--class LETTER` and `--condition TEXT` (both can be given; a planet that meets all of them) in place of `--force-class`, and the system form has "Ask for a class" and "Ask for conditions". The report says which body meets the conditions, or that none does.
- `SystemConfig.FORCE_CLASS` is now `SystemConfig.CONDITIONS`; `class_sample.fill` asks for the conditions of each class.

### Removed

- The class redraw loop of `StarSystem.build_planet`, the log-uniform mass after eight free draws and the every-other-draw late core of a class request (`tuning.CLASS_REQUEST_FREE_ATTEMPTS`, `CLASS_REQUEST_MASS_EARTH`, `CLASS_REQUEST_LATE_CORE_EVERY`, stand-ins PA14 and EC7 and their burn-down lines). A class the disk rarely makes at a place may come out unmet and the system says so.
- Slice 2 (the admin page and the web forms take conditions) follows in its own change.

generation-affects: none
