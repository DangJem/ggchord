Consistent typography, clean canvas margins, and biologically meaningful colour scales keep multi-panel figures readable at journal print sizes. `ggchord` ships five complete `ggplot2` themes plus dedicated palettes (`pal_*()`) and matching scales (`scale_*()`) for sequences, strands, feature types, plasmid elements, percent identity, quantitative signals, and nucleotide/amino-acid residues.

## Compare all five built-in themes {#themes}

Each theme styles surfaces, rules, axes, and legends without touching biological geometry:

- **`theme_ggchord()`** — balanced default for exploratory plots and reports.
- **`theme_ggchord_minimal()`** — lightweight chrome with generous white space.
- **`theme_ggchord_publication()`** — crisp editorial typography tuned for manuscripts and Fusion panels.
- **`theme_ggchord_plasmid()`** — borderless circular canvas suited to dense plasmid callouts.
- **`theme_ggchord_dark()`** — high-contrast dark canvas for presentations and dashboards.

{{example:themes-gallery}}

## Built-in palettes and role scales {#palettes}

Pick the palette (`pal_*()`) or matching `ggplot2` scale (`scale_fill_*()`, `scale_colour_*()`) designed for each biological variable — or inspect every default role mapping with **`scales_ggchord()`**.

{{example:palettes-atlas}}

| Biological variable | Palette helper | Matching ggplot2 scales |
| --- | --- | --- |
| Discrete categories | `pal_ggchord()` | `scale_fill_ggchord()`, `scale_colour_ggchord()` |
| Reference sequences | `pal_sequence()` | `scale_fill_sequence()`, `scale_colour_sequence()` |
| Biological strand (`+`, `-`, `.`) | `pal_strand()` | `scale_fill_strand()`, `scale_colour_strand()` |
| Genomic feature types | `pal_feature_type()` | `scale_fill_feature_type()`, `scale_colour_feature_type()` |
| Curated plasmid elements | `pal_plasmid()` | `scale_fill_plasmid()`, `scale_colour_plasmid()` |
| Pairwise identity (%) | `pal_identity_pct_continuous()`, `pal_identity_pct_binned()` | `scale_fill_identity_pct()`, `scale_colour_identity_pct()` |
| Quantitative signals | `pal_signal()` | `scale_fill_signal()`, `scale_colour_signal()` |
| DNA / RNA / AA residues | `pal_residue()` | `scale_fill_residue()`, `scale_colour_residue()` |

> **Related guides:** Combine multiple scales per plot in [Scale scope](scale-scope.md) and control keys in [Legends and guides](legends.md).
