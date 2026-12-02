**Headline:** The memory gate now counts the part of a running job's claim that the job has not yet taken, so units admitted in consecutive turns cannot together pass what is free.

### Fixed
- The launcher's and the light jobs' held claims reported the claim itself as what the job held (`held_mb = claim.mb`), so the gate's "claimed and not yet taken" term (claim minus held) was 0 for every running job. Units admitted in consecutive turns before any of them had grown could together pass the free memory. Each holder now reports what its processes hold (`memorygate.held_mb`) and the most they held (OPS.339).

generation-affects: none
generation-output: unchanged
