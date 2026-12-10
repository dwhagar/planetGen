**Headline:** A password inside the Redis address is now masked whole in the logs, on the Settings page and in `config get`.

### Security
- SEC.59 (bug): the log mask ended the password of an address such as `redis://:password@host:6379/0` at its first `@` or quote, but the password runs to the last `@` before the host, so the rest of a password holding an `@` reached the log (`redis://:XXXXXXX@longsecret99@host...`), and a password holding a quote was not masked at all. It is now masked whole in Boss's form: the first 4 and last 2 characters with X's between, and all X's under 12 characters. The update and install scripts' own mask, used when Python is not there, ends it at the same place.
- SEC.60 (bug): `redis.url` and `ratelimit.storage_uri` are not secret settings, so the Settings page and `python3 -m planetgen.cli.config get` showed a password inside them whole, while the database password was hidden. They now show it masked the same way, and so do the review of a save, its audit row and what `config set` prints. Such a setting is changed on the server (`python3 -m planetgen.cli.config set`, `config.json` or its environment variable) while it holds a password, because the page's box would hold the masked text and a save would write that over the password; the file still gets the address as it was typed.

generation-affects: none
generation-output: unchanged
