**Plotting in practice** collects complete, reproducible scientific figures drawn with ggchord from public sequence records, open-source package datasets, and published research studies. Each case documents its original source, coordinate unit and interval convention, data preparation steps, runnable R code, and reproduction level (`R1` original runnable input, `R2` same biological target with recomputed or updated public records, or `R3` design study or explicitly labelled simulated data).

## Flagship figures {#flagships}

These ten migrated flagship figures demonstrate ggchord across all seven coordinate systems (`coord_chord()`, `coord_collinear()`, `coord_spokes()`, `coord_sankey()`, `coord_circular()`, `coord_dotplot()`, and `coord_grid()`) and multi-panel `ggchord_fusion()` compositions. Each page carries the complete dataset summary, step-by-step layer construction, and standalone code.

{{case-gallery}}

## Plasmid map cases {#plasmid-maps}

Circular plasmid maps cover thirteen widely used bacterial, mammalian, plant, and CRISPR vectors—from compact cloning backbones such as `pSB1C3`, `pUC19`, and `pBR322` to dense multi-cassette expression plasmids such as `pETDuet-1`, `pTRIPZ`, and `pSpCas9(BB)-2A-GFP (PX458)`. Open the [plasmid map catalogue](plasmid-catalog.md) to compare all thirteen vectors side by side.

## Scientific workflow standards {#workflow-standards}

Every new case added to **Plotting in practice** follows four rules:

- **Traceable open inputs**: Original public accessions, package datasets, or publication tables are cited explicitly with their coordinate system (`bp`, `aa`, alignment column, or window coordinate) and licensing terms.
- **Separation of analysis and plotting**: ggchord consumes pre-computed alignments, intervals, signals, and annotations rather than running sequence aligners or statistical inference inside plotting layers.
- **Explicit reproduction grades**: Cases state clearly whether they reproduce an original input (`R1`), use updated or recomputed open records for the same biological target (`R2`), or adapt a visual design on synthetic teaching data (`R3`).
- **Independent execution**: Every figure can be regenerated directly from its standalone R script without manual post-editing.
