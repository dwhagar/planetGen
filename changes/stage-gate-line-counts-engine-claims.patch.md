**Headline:** The stall line of a stage now counts the units that run, instead of reading 0 claims and 0 cores.

### Fixed
- **A stage's "no unit has finished" line and the Queue page's gate line counted the units the job engine runs as nothing.** The units are held by the supervisor, but the line read only the claims `memorygate.acquire` writes to Redis, so it said `0 claim(s) of the bulk lanes hold 0 B ... use 0 of 7 core(s)` and `no claim is held` while two or three workers held 1.8 GB each. The supervisor now publishes what its duties hold every turn (`memorygate.publish_engine`, expiring a minute after the last turn) and the line counts those claims too (`memorygate.all_holders`), so the memory, the cores and the biggest holders it names are the real ones. Generation-affects: none.
generation-affects: none
