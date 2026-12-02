**Headline:** A job kind's learned memory size no longer shrinks when its unit runs beside other units forked from the same template.

### Fixed
- OPS.366: the size a kind learns (`memorygate.learn`, from a worker's claim at `refresh` and from a light job's `limits`) was the proportional set size, which divides a page the template shares among the sibling units: one unit beside three others learned a fourth of the template, the same unit alone learned all of it, and the next claim was set from whichever it happened to see. It now learns the unit's private cost, `memorygate.private_mb` (the unique set size of each process in the unit's tree plus the pages the tree's own members share among themselves), which reads the same beside none or three siblings. The total the gate sums for the host, `held_mb`, stays the proportional size, so a shared page is still counted once for the host.
- Reuse: `held_mb`'s walk over the process tree and its fallbacks; the fake-host fixtures of `test_memory_gate.py` and `test_scheduler.py` patch the new function with the old one's figures. The new test (`test_private_memory.py`) forks one and then four units from a template that holds 120 MB and shows the private size equal in both (it differs by less than 8 MB) while the proportional size falls by more than 20 MB.

generation-affects: none
generation-output: unchanged
