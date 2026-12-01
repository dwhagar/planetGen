**Headline:** Five small edges no longer raise or misread: a Poisson draw of exactly zero, a duration half a second under a day, a star count in digits Python refuses, a matrix product over nothing, and the data check with the database down.

### Fixed
- OPS.337 (bug): `util/poisson.py`, the rejection method for a mean of 10 or more: a first draw of exactly 0.0 divided by zero (about 1 pair in 9 quadrillion). The pair is rejected, as the reference rejects it, with both of its draws taken, so every other count of a seed is the one it was.
- OPS.337 (bug): `format_duration_seconds` and its browser copy (`unitladder.js`) wrote "24h" for a duration from 86,399.5 s up to a day. It reads "1d".
- OPS.337 (bug): the stars filter of a search (`parse_star_count`) answered a digit Python's `int` refuses (a superscript 2, a circled 1), or a count of over 4,300 digits, with `int`'s own error text. Every refusal now has the filter's words; counts written in another script's decimal digits read as before.
- OPS.337 (bug): `detmath.matmul` raised IndexError for a product over an empty inner index (now the zeros numpy gives), and gave the product of the first columns, with no word, for an array with more columns than the matrix has rows (now a ValueError, as numpy refuses it). No caller in the code passes either.
- OPS.337 (bug): `planetgen datasets status` ended in a Python traceback when the database did not answer (the check's run is rows of the job ledger). It now says in one line that the data check could not run and why, as it does when Redis is down.

generation-affects: none
generation-output: unchanged
