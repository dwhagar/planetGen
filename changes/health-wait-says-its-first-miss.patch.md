**Headline:** The update's health wait always says what its first probe saw, even when its time has already run out.

### Fixed
- TEST.942: the wait for the site to answer after a reload checked its deadline before it printed its "no good answer yet" line, so a wait that ran out on its first probe (a refused connection, curl exit 7, with the clock second ticking over at that moment) ended with the final warning and no line of its own, and `test_every_retry_line_says_what_curl_saw` failed now and then. The line is printed first and the deadline checked after.

generation-affects: none
