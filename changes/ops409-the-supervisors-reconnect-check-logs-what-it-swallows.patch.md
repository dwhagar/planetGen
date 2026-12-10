**Headline:** The check that every broad error handler logs or re-raises passes on main again.

### Fixed
- OPS.409: PR 7763 (OPS.357) left one broad `except` in the supervisor's `Launches._reconnect` that neither logged nor re-raised: the one that asks the launcher's own control connection whether it still answers. `test_every_broad_except_reraises_or_logs` has failed on main since that merge. When the connection answers with an error of its own, the handler now writes `log.swallowed`'s debug line before it leaves the reconnect, as the method's two other handlers do.

generation-affects: none
generation-output: unchanged
