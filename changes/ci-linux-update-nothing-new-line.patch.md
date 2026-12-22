**Headline:** The linux-update job looks for the sentence the update really prints when nothing is new.

### Fixed
- **linux-update stopped at its last check of "update.sh with nothing new".** The update now runs through (the API address and the root environment are right), but the job looked for "Done. Nothing new was pulled."; the script says "Nothing new was pulled." (`update.sh`, a notice line). No change to the script.

**Generation affects:**
- nothing (CI workflow only).
