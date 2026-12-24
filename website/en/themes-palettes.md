A genomic figure communicates fastest when typography, canvas warmth, and colour encodings stay consistent across panels. `ggchord` provides five complete `ggplot2` themes tailored to different publication contexts alongside dedicated colour palettes (`pal_*()`) and matching scales (`scale_*()`) for sequences, biological strands, feature types, plasmid elements, homology identity percentages, quantitative signals, and nucleotide/amino-acid residues.

## Compare all five built-in themes {#themes}

Every theme adjusts canvas surfaces, grid rules, axis typography, and legend spacing without mutating any biological coordinates:

- **`theme_ggchord()`** — balanced default styling for exploratory work and reports.
- **`theme_ggchord_minimal()`** — stripped-back light styling with minimal chrome.
- **`theme_ggchord_publication()`** — crisp editorial hierarchy suited for journal figures and multi-panel Fusion layouts.
- **`theme_ggchord_plasmid()`** — clean borderless canvas tuned for dense circular plasmid maps.
- **`theme_ggchord_dark()`** — high-contrast dark background for slide decks and screen dashboards.

{{example:themes-gallery}}

## Visual atlas of built-in scientific palettes and role scales {#palettes}

Instead of hand-picking hex codes for every layer, choose the palette family (`pal_*()`) or matching `ggplot2` scale (`scale_fill_*()`, `scale_colour_*()`) that matches your biological variable — or inspect all default role mappings at once with **`scales_ggchord()`**.

{{example:palettes-atlas}}

| Biological variable | Palette helper | Matching ggplot2 scales |
| --- | --- | --- |
| General discrete categories | `pal_ggchord()` | `scale_fill_ggchord()`, `scale_colour_ggchord()` |
| Reference sequences | `pal_sequence()` | `scale_fill_sequence()`, `scale_colour_sequence()` |
| Biological strand (`+`, `-`, `.`) | `pal_strand()` | `scale_fill_strand()`, `scale_colour_strand()` |
| Genomic feature types | `pal_feature_type()` | `scale_fill_feature_type()`, `scale_colour_feature_type()` |
| Curated plasmid elements | `pal_plasmid()` | `scale_fill_plasmid()`, `scale_colour_plasmid()` |
| Pairwise identity (%) | `pal_identity_pct_continuous()`, `pal_identity_pct_binned()` | `scale_fill_identity_pct()`, `scale_colour_identity_pct()` |
| Quantitative signals | `pal_signal()` | `scale_fill_signal()`, `scale_colour_signal()` |
| DNA / RNA / AA residues | `pal_residue()` | `scale_fill_residue()`, `scale_colour_residue()` |

> **Related guides:** Combine multiple fill or colour scales cleanly across layers and tracks in [Scale scope](scale-scope.md), and control legend participation and key shapes in [Legends and guides](legends.md).
