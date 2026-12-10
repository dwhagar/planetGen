**Headline:** A sign-in lock now counts every spelling of a name that signs in to the same account; a guesser used to get ten free tries per spelling.

### Security
- SEC.58 (bug): the accounts table compares names blind to case, accents, width and the characters it ignores, so `ädmîñ`, `ＡＤＭＩＮ` and `ad` + a zero-width space + `min` all sign in to `admin`, but the per-name sign-in lock only lowered case and trimmed spaces, so it counted each spelling apart. Someone guessing passwords from many addresses got ten free tries per spelling instead of ten in all. A failed sign-in is now counted under the name of the account the database finds for what was typed, and a name that finds no account is folded the way the table compares names (case, accents, width and the characters it ignores), so every spelling adds to one count and locks the account itself. The Lockouts page and `python3 -m planetgen.cli.lift_lockout --user` lift a lock by any spelling that reaches the account. A browser that holds the account's device cookie still passes its lock when it types the account's own name.

generation-affects: none
generation-output: unchanged
