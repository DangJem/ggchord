This flagship multi-ring circular case compares **six real circular laboratory plasmids** from `flagship_circular_example` across three concentric engineering tiers — from the compact founding cloning vector `pUC19` (inner ring) through classic *E. coli* cloning backbones `pBR322` and `pBluescript II SK(+)` (middle ring) to modern bacterial and mammalian expression vectors `pET-28a(+)`, `pETDuet-1`, and `pcDNA3.1(+)` (outer ring).

## Detect shared functional cassettes across adjacent rings {#inputs}

Instead of forcing all sequences onto one flat ring, `layout_sequences(group_by = seq_groups(...))` assigns each plasmid to its concentric tier while `layout_ring()` sets each ring's radius, start angle, and angular gap. Exact 19-mer synteny runs from `find_kmer_matches()` are intersected with curated functional cassettes (`AmpR`, `ori`, `f1 ori`, and `rop`) to separate **forward synteny** (warm gold) from **inverted cassette rearrangements** (deep slate-teal). Display orientation flips on `pBluescript II SK(+)` and `pET-28a(+)` align homologous elements radially across the inter-ring corridors without modifying a single source coordinate.

{{step:case-circular-rings:source}}

## Complete code and figure {#complete}

The outer ring adds a dedicated 180 bp sliding-window GC% track (`layout_track(..., rings = "Expression")`), curated jewel-tone plasmid element arrows (`position_lanes()`), and repelled elbow landmark labels, while `geom_seq_label_circle_center()` anchors the lineage summary cleanly inside the inner `pUC19` ring.

{{example:case-circular-rings}}

> **Further reading:** Review ring allocation and crossing diagnostics in [Multi-ring circular maps](circular-rings.md), display-orientation rules in [Sequence layout, windows and groups](multi-sequence-layout.md), and scoped scales in [Scale scope](scale-scope.md).
