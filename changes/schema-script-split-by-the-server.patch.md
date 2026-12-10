**Headline:** A semicolon in a schema comment can no longer cut a table in half: the database server splits the schema script, not a hand-written split on every semicolon.

### Fixed
- DB.139: `Connection.executescript` (loading `schema.sql`, `control_schema.sql` and the old schemas of the tests) cut the script at every `;`, so a semicolon inside a column's trailing comment broke Train 73's `CREATE TABLE planets` and no database test could start. The script is now sent whole and the server reads it, so a semicolon in a comment, a quoted default or a full-line comment is not a split. It goes over a connection of its own that takes several statements, opened and closed inside `executescript`; the pooled connections every query uses never take several statements at once. A failing statement still stops the script and raises its own error.
- TEST.918: the pre-gate's schema step cut the schema files with `store.split_script`, which nothing loads a database with any more, so it would have checked a splitter no database uses. `store.split_script` is removed and the step loads `schema.sql` and `control_schema.sql` into a scratch database with the store's own code (the way every real database gets them), drops it, and names the server's own error when a script does not load. A machine with no database skips the load and says so.

generation-affects: none
