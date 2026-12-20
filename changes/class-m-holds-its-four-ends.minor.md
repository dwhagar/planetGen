**Headline:** Classes H, O, P and R are retired into Class M, so every world with an Earth-like air (oxygen, nitrogen, little carbon dioxide) is one class, and habitability scoring says which of them people can live on.

### Changed
generation-affects: derived

- **Class M holds the cold, dry, wet and hot ends of the oxygen-water family (GEN.2084).** The glaciated world (P), the desert world (H), the ocean world (O) and the hothouse world (R) shared M's air and gravity limits and differed only in temperature and water cover, so they are now alternatives inside M's own conditions (`or` lists of `planet_class_fit.json`, with their edges unchanged) and no longer classes. A body that fits none of them fully takes the way that fits in the smallest cap tier, then needs the fewest values moved. The letters H, O, P and R are free again (`RESERVE`), leave the core list, the class colors, the nearest and limited families, the class search facets and the map reasons; the class-M meter and the census count M alone. Stored classes of H, O, P and R bodies are refilled as M by the derived-values job (no regeneration).
