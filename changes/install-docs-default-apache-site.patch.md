**Headline:** The install guides now say plainly to disable Apache's default site and let the planetGen site claim `localhost`.

### Changed

- `INSTALL.md`, `docs/deployment/apache.md`, the `install.sh` closing steps and the example Apache site explain that `000-default` answers every unclaimed name with a 404 and must be disabled (or the planetGen site must claim every name used, `ServerAlias localhost` for `api_base_url` at `http://localhost/api`).

generation-affects: none
generation-output: unchanged
