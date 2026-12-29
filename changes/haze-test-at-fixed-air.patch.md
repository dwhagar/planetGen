**Headline:** The haze test compares the ground's heat at one air with and without the haze, not two settled airs that can sit on different branches.

### Fixed
- `test_haze_in_the_air` asked whether the air solved without its haze ends as warm as the air solved with it; a thick carbon dioxide air can settle on a cold branch without the haze and a warm one with it, so the test failed on main since the life and air merges. It now compares the greenhouse of the same gases at the same pressure with the haze's share of the sunlight and without it, where the haze does shield the ground. The two-branch air stays an open item for after the census (GEN.2314).
