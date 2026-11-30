**Headline:** The big-galaxy budget now measures the Sectors pages the way the product serves them, from the stored counts, and all three sector sorts are inside their budget.

### Fixed
- **The three Sectors page cases of the big-galaxy budget no longer fail by measuring a path the product does not take (PERF.298).** The tests turn the stored counts (`page_cache.stored_counts`, on by default) off so a count is exact, and the sector pages ask for a refresh of `sector_system_counts` and of the uncharted-row count first, so each case read the whole 2,000,000-system table (about 2.6 million rows) before its 50 rows. The sorts themselves already read by key: with the stored counts on, a page by name reads 118 rows, by systems 120 and by density 119 on the 2,000,000-system galaxy. These cases now run with the stored counts on, after the one request that starts them, with the budget unchanged at 5,000 rows, and carry no `known_over` mark.

generation-output: unchanged
generation-affects: none
