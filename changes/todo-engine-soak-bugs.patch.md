**Headline:** TODO now carries three job-engine bugs found by the first soak runs (OPS.446, OPS.447, OPS.448).

### Changed
- TODO: filed OPS.446 (a run started just before an engine kill is never taken over), OPS.447 (a Redis stop during a command ends in a raw traceback) and OPS.448 (after a MySQL restart the job hand-out stalls).

generation-affects: none
generation-output: unchanged
