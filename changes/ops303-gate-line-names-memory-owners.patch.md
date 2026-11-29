**Headline:** The memory gate's line in a stage log counts the claims of every lane and names who holds the memory: the biggest claims by job, and the biggest processes outside the claims.

### Fixed
- **The gate line read "0 claim(s) of the bulk lanes" through a 120 second drop of the host's memory and did not say who held it (OPS.303, job-20261123-233807-f58a).** `memorygate.gate_words` counted only the bulk and maintenance lanes, so a host whose memory was held by the short lanes' claims (a visitor's search, the long jobs) or by a process that no claim covers (the database server, a browser, another run) read as empty. The line now adds the claims of the short lanes and what they hold, names the three claims that hold the most (`unit:scatter (job-..., bulk) 2.5 GB`), and names the three processes outside every claim that hold 256 MB or more, with their process numbers (`outside the claims mysqld (pid 206) holds 2.4 GB`), or says that none holds that much, or that the processes could not be read.

generation-affects: none
generation-output: unchanged
