**Headline:** The equipment line has a seventh category, Any, for gear that answers several domains at once, and the UV wording and the equipment design doc now agree with the code.

### Changed
- **A seventh equipment category, Any.** An equipment item of more than one PHI-6 domain (a pressure suit, which also keeps out the cold and the bad air; a self-contained air supply; a hardened habitat) is now of the category `Any` (`equipment.ANY`, `Item.category`). `GET /api/systems/<id>` gives each item a `category` beside `domain` and `domains` (additive, so the API version stays). The property sheet's equipment rows say "any: pressure and temperature and air" where they said the domains alone, and the habitability page's equipment rule names the category. The hardened habitat now serves the Pressure, Temperature and Air domains as well as Radiation, so it is listed under each of their rows when they are not Blue (it was under Radiation only). An item's domain list no longer holds a domain twice.

### Added
- **A design for equipment-capped colors.** `docs/design/habitability/equipment-limits-and-colors.md` sets out the caps Boss asked for (any pressure or gravity gear is Yellow at best, Blue needs no gear), a low-gravity band with a gravity rig and magnetic boots, and the shared overall kit; nothing in it is built.

### Fixed
- **The ultraviolet gear text named a hardened habitat the equipment line never lists.** The `uv_lethal_index` limit and the radiation description said ultraviolet past 300 times Earth's needs a hardened habitat, and a Yellow ultraviolet world a shielded shelter, while `equipment.py` lists sun-cover clothing from 3 and a full-cover suit from 30 times (a suit stops ultraviolet whole). The text now says that.
- **The survival equipment design doc disagreed with the code in six places.** An armored suit and isolated air start at a breathing-gas density of 10 g/L (recommended from 6 g/L), not at 10,000 kPa; the pressure suit and the first mask limits are 16 kPa (recommended from 20), not 14.3; mixed gas starts at 400 kPa and has no upper edge.

generation-affects: none
generation-output: unchanged
