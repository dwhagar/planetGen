**Headline:** The three per-worker warm-up hooks that nothing has called since the old queue went are removed; the one thing the flag did, making the cluster field a file before a stage is cut, stays and is named for it.

### Fixed
- OPS.369: `CommandSpec.warm`, `commands.warm_function`, `units.warm_shape`, `run_plan.scatter_shells_warm` (with `_unit_skeleton`) and `warmup.keep_app` were called by nothing but tests since the supervisor's templates replaced the queue worker, yet `wrapper.py` read `spec.warm is not None` as the flag that makes the cluster field a file before the stage is cut (`_ensure_cluster_field`). That flag is now `CommandSpec.needs_cluster_field`, set on the same 14 commands, and the hooks are gone with their tests.
- What a lost hook costs, measured on a 4,699-component galaxy: `warm_shape` saved nothing (a unit reads the shape in 0.03 s once the file exists, 4.4 s without it; the file is made before the cut in 0.8 s); `keep_app` is done by the maintenance template's warm set (6.8 s to 0.07 s). `warmup.app_for()` builds its app on the first ask and keeps it for the process, as the hook did. The pass tables `scatter_shells_warm` built (2 to 19 s per unit that lacks them) are not lost, only paid per unit: that is OPS.370.
- Reuse: `wrapper._ensure_cluster_field` and `warmup.build_app` unchanged; the tests' registry walks.

generation-affects: none
generation-output: unchanged
