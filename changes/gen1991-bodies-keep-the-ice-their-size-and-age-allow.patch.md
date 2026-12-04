**Headline:** The primitive and ice-rich belt bodies now keep the water ice their own radius, temperature and age allow, so a small body near the snow line has lost its ice and a large or distant one has not.

### Changed
- **Ice a member keeps** (GEN.1991, `ice_retention`, registry DO11 and DO12). Each belt member's water ice is the share the sublimation of a spherical airless body leaves after the star's age, in closed form (Schorghofer and Hsieh, [R5394]): the drying time `(R^2 / 6 D)(rho_i / rho_s)`, the ice table and the share left `(r_i / R)^3`, at the disk's temperature at the body's lit distance. A hundred-metre body at 3 AU of a Sun-like star holds no ice after 4.6 Gy, a 10 km one at 3.2 AU about 85 percent, and bodies past 5 AU all of it. Only the water ice follows the law; the rock, organics and other ices stay. The belt page's size table uses the belt's median distance.
- `HostRatios` carries the star's age (`age_gy`) and `Dry` carries it to the members; a belt with no star age keeps all its ice.
- Reported, not tuned: the law does not give the comets' refractory-to-ice ratio of 3 to 7 (a formation effect), and the belt's own makeup is still the grains as formed.
- No stored column is added; no migration.
generation-affects: fill
generation-output: changed
