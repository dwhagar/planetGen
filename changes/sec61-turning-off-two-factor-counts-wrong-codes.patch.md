**Headline:** Turning two-factor sign-in off now counts wrong codes: three from one address lock it, as at sign-in.

### Security
- SEC.61 (bug): turning two-factor sign-in off (`POST /api/auth/totp/disable`, the account page's button) checked the password first, and a right password cleared the address's and the username's failure counts before the code was checked, so each wrong code was the first one again and no lock ever started: someone holding a signed-in session and the password could guess the code at 10 a minute an address for as long as the session lasted. The right password now leaves the counts as they are, and they clear only once the code is right too, so three wrong codes from one address lock it for 5 minutes, doubling, as at the sign-in's second step. New test: three wrong codes from one address, then the fourth try is refused (429) and two-factor stays on (`tests/test_two_factor.py`).

generation-affects: none
generation-output: unchanged
