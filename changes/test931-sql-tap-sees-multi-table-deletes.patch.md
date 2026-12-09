**Headline:** The independence harness's SQL tap now sees the six multi-table deletes, parameter locks and table lists it was blind to.

### Fixed
- TEST.931: the SQL tap of the independence harness (`queue/sqltap.py`) read the six `DELETE alias FROM table alias JOIN ...` statements of the code as reads, so `test_command_touches` could not catch a command that declares a table read only and deletes from it that way. It now counts each alias between `DELETE` and `FROM` as a write of the table it stands for, records a `GET_LOCK(%s, ...)` as a lock of the name it is given (every one of the code passes the name as a parameter, so none was recorded), reads a whole list of tables (`FROM a x, b y`, `DROP TABLE a, b`, `RENAME TABLE a TO b, c TO d`) and reads `STRAIGHT_JOIN` as a join.
- With the fixed tap `date-civilizations` is found to write `polities` (it dissolves the polity of a species that is no longer spacefaring); its declaration in `queue/touches.py` now says so.

generation-affects: none
generation-output: unchanged
