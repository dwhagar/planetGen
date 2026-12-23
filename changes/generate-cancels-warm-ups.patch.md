**Headline:** Generate now always cancels a running cache warm-up instead of waiting on it (OPS.425).

### Changed

- A generation run now always cancels every cache warm-up: when a run is live or asking for the machine (a Generate job, an API job, a one-sector regenerate) the supervisor cancels each live or held warm-up through the normal cancel path (queued units end at once, running ones stop between two pieces and give their memory claim back) and says how many units it canceled and how many were done and kept. The warm-up does not start again while a generation run is live or waiting (one started by hand is refused), and the generation's own end warms the new galaxy; the changes a canceled automatic warm-up had taken are put back so none is forgotten.
