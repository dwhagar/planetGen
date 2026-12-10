**Headline:** The galaxy's cluster field file is made again whenever any code its numbers come from changes.

### Fixed
- GEN.2053: The cluster field is kept as a file named by the stored clusters and a hash of the code that works out its numbers (`galaxy/field_job.py`, PERF.225). That hash read 8 of the 34 modules the numbers run through: the mean system mass goes on through the white dwarf, lifetime, companion and mass function code and the isochrone datasets, and the field through the King profiles. A change to any of the other 26 kept the file's name, so the site and every generation run (which read the field through the galaxy's shape) went on reading a field worked out by the old code until the cluster rows changed. The hash now reads all 34, and a test traces every module a fresh process runs while it works out the means and a field of each kind of component, and fails on one the hash does not read, so a module that joins the chain later is caught too.
- Every field file a server keeps is made again once, at the next warm-up (its cluster field stage, 20 to 60 seconds of small parts on a galaxy of tens of thousands of clusters), or by the next generation run, which makes it before its workers start. Until then a visitor's page that needs the field of a big galaxy is refused for a moment, as on a new galaxy.

generation-affects: none
generation-output: unchanged
