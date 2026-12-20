**Headline:** The full-suite script no longer says it is granting MySQL rights that are already in place.

### Fixed

- `scripts/run-full-suite.sh --production-db`: the check for the site's MySQL rights only looked for the words `ALL PRIVILEGES`, which MySQL 8 does not print for a full grant (it lists every privilege), so it granted again and said so on every run. It now recognises a global grant with `WITH GRANT OPTION` and `CREATE` and `DROP`, and prints "already has the rights the tests need".

generation-affects: none
generation-output: unchanged
