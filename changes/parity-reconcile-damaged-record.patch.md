**Headline:** After a parity file is put back from a backup, a group record that fails its checksum is written again from the sectors' rows instead of being counted as made again and left damaged.

### Fixed
- DB.145: `parity.reconcile` counted a record that fails its CRC as "recomputed" and left it damaged, because `protect_sector` answered "current" from the index entry (the sector's checksum matched what the entry said) and wrote nothing, and `ParityStore.remake` could not read the damaged record it was meant to replace. `protect_sector` now makes the group's parity again from its members' rows when the record fails its CRC (the index entry still names the members), and says "unprotectable", so the reconcile reports it as damaged, when a member's rows do not verify. `remake` takes the members from the index entry when the record cannot be read.

generation-affects: none
