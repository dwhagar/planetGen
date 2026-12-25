**Headline:** The CI jobs try the NLTK word list download again when its host answers 503, instead of failing the job.

### Fixed
- **Two shards of the full run (12-25) died at their first step**: the NLTK download answered 503 and the downloader's own "Retry?" question met an empty input. It is now tried up to 9 times with a longer wait each time.

**Generation affects:**
- nothing (CI workflow only).
