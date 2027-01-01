How does a four-genome comparison look when every reference becomes a straight ruler radiating from a shared hub—preserving undistorted tick spacing while keeping all 20 coding sequences legible? This flagship study plots the exact same **12 BLAST HSPs and 20 CDS annotations** as the [four-genome chord flagship](case-chord.md), switching only the projection from `coord_chord()` to `coord_spokes()`.

{{figure:case-radial}}

**Quick reading route:** Start at the outer accession labels (`MT108731.1`, `MT118296.1`, `OQ646790.1`, `OR222515.1`), tucked diagonally along `45°` corners via `start_angle = -45`. Follow each coloured spoke arrow to spot display orientation (`orientation = comparison$orientation`). Notice **solid borders** (`neighbour`) connect adjacent spokes around the circle, whereas **dashed borders** (`across`) span non-adjacent pairs—and every ribbon fill encodes nucleotide identity independently (`Identity (%)`).

## Load the shared dataset and stable CDS keys {#inputs}

The script loads `flagship_comparison_example$radial`, builds a deterministic `feature_id` key (`seq_id/start/end/strand`) for every coding sequence, and wraps long product descriptions cleanly (`15` characters wide on `OQ646790.1`, `19` elsewhere) so callout boxes stay compact inside the diagonal wedges.

{{snippet:case-radial:inputs}}

## Classify spoke routes independently of identity {#layers}

Before drawing ribbons, the script computes index distance around the four-spoke circle. A distance of `1` **or** `3` (`length(spokes) - 1L`) connects **neighbours** (because the fourth spoke meets the first around the hub); distance `2` connects opposite **`across`** pairs.

{{snippet:case-radial:routes}}

Inspect how many of the 12 HSPs travel along each route class:

{{step:case-radial:routes-count}}

## Separate ribbon aesthetics, backbones, and scoped CDS fills {#drawing}

Inside the drawing chain, **three visual rules stay completely decoupled**: ribbon fill reads `identity_pct` (`scale_fill_identity_pct()`), ribbon border `linetype` reads `route_class` (`solid` vs. `dashed`, legend hidden so colour remains primary), and `geom_gene(id = "genes")` isolates its discrete `Strand` fill palette via `scale_for(..., layers = "genes")`. Setting `avoid = "smooth"` carves clean collars around coding arrows wherever bands approach a spoke.

{{snippet:case-radial:drawing}}

## Design choices & how to adapt this figure {#adapt}

| Design element | Implementation in `case-radial.R` | Why it works & how to adapt |
| --- | --- | --- |
| Diagonal corners | `coord_spokes(start_angle = -45, inner_radius = 0.27, fit = "labels", clip = "off")` | Tucks four long names neatly into square corners instead of 3/9 o'clock edges |
| Adjacent vs. opposite | `route_class` mapped to `linetype` (`solid` / `dashed`) | Visually distinguishes neighbouring wedges from hub-crossing links |
| Scoped gene labels | Per-CDS `label_layout_fixed()` offsets tuned for `12 × 10.5 in` | For routine drafts, replace the manual table with one `geom_gene_label(..., label_layout = label_layout_repel())` call |
| Shared legend bar | `guide_coloursteps(direction = "horizontal", even.steps = FALSE, show.limits = TRUE)` | Gives crisp non-uniform `50/80/90/95/100` identity breaks along the bottom margin |

## Complete runnable code {#map}

Run the full script in a clean R session with `ggchord` v0.50.0-beta.3. The rendered figure at the top of this page uses a `12 × 10.5 in` canvas at `144 dpi`.

{{example:case-radial}}
