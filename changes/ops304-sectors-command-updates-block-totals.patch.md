**Headline:** A `sectors` run, and a job that saves sectors and scatters after them, now brings the map's block totals up to the sectors it saved, so the block lights the scatter makes have the totals they need.

### Fixed
- OPS.304: `planetgen sectors` ended after the sectors it saved, with no stage to bring the Galaxy Map's block totals up to them (`refresh-run-blocks`), and `refresh-block-lights` needs those totals; a plan that saved sectors and scattered after them (a job of `sectors` then `scatter`) reached the block lights without them. A `sectors` run now ends with the stage "Update the map's block totals" (the one a `galaxy` run already had before its block lights); in a job it follows the sectors, and the job's stage count and the New galaxy page's stage list count it (24 stages, was 23).

generation-affects: none
generation-output: unchanged
