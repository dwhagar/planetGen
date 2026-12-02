**Headline:** The browser table tests answer the sector page's cluster list, so `/sector/5` loads again in them.

### Fixed
- TEST.898: four tests of `tests/test_web_browser_tables.py` got 404 for `/sector/5` (`test_the_sector_page_runs_its_map_and_its_table_together`, `test_a_sectors_contents_scroll_filter_and_keep_their_map_buttons`, `test_a_systems_row_opens_onto_its_tree_and_keeps_it_across_scrolling`, `test_every_filtered_table_keeps_its_apply_button`). The cause is not a row number against a printed ID: `/sector/5` is a valid printed-ID shape. The sector page asks the API for the globular clusters its map reaches (`galaxy_views._cluster_labels` through `apiclient.get_containers`), and the fixture's fake API, which stands in for every other call the page makes, has no answer for it, so the call goes to the real in-process API, finds no database named `planetgen_table_fixture`, and the `NotFoundError` (which `_cluster_labels` does not catch; it catches `ApiError`) turns the page into a 404. I did not trace why the same call did not fail the test before. The fixture now fakes `get_containers` with no clusters. The route is unchanged, and the whole file passes alone (27 passed).

generation-affects: none
generation-output: unchanged
