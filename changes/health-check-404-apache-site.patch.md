**Headline:** When the update's health check gets a 404 from Apache, it now says which site answers and the one step that fixes it.

### Changed

- `update.sh`'s `/api/health` check, on an HTTP 404 or 403, lists the enabled Apache sites and says whether any of them mounts the planetGen app; with none it prints the commands to enable the example site, and with one that does not claim the probe's host it says to add a `ServerAlias`, disable `000-default`, or change `api_base_url`.

generation-affects: none
generation-output: unchanged
