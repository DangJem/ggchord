How do four complete bacteriophage genomes read when every genome appears twice—once as a **query** on the left column and once as a **subject** on the right—so all 10 retained alignments flow cleanly left-to-right while 16 full CDS descriptions sit calmly outside both flanks? This flagship study plots `flagship_comparison_example$sankey` (seven adjacent-row and three cross-row HSPs retained from the [linear comparison](case-collinear.md)) using `coord_sankey()`.

{{figure:case-sankey}}

**Quick reading route:** Pick an accession in the left query column (`MT108731.1`, `MT118296.1`, `OQ646790.1`, `OR222515.1`), follow one ribbon smoothly across the `145 mm` central corridor, and read the landing ticks on the matching subject column on the right. Identical backbone colours denote the two mirrored copies of one molecule, ribbon fill encodes nucleotide identity (`Identity (%)`), and outward-facing gene labels stay clear of the corridor on both opposite flanks.

## 1. Load shared records and separate adjacent vs. cross-row links {#inputs}

The script reads `flagship_comparison_example$sankey`, creates a stable `feature_id` key (`seq_id/start/end/strand`) for all 16 coding sequences, and retains two explicit link tables (`adjacent_links` and `cross_links`) so both subsets share one identity colour scale while carrying distinct opacity and outline weight.

{{snippet:case-sankey:inputs}}

Inspect the exact row counts entering each ribbon layer:

{{step:case-sankey:routes-count}}

## 2. Draw dual ribbon layers, backbones, and scoped CDS fills {#drawing}

Both ribbon layers flow strictly from query (left) to subject (right) with `avoid = "smooth"` carving crisp collars around CDS arrows. Keeping `adjacent_links` (`alpha = 0.50`) separate from `cross_links` (`alpha = 0.33`, subtle `#547568` outline) lets overlapping bands stay distinguishable without altering a single source endpoint. `geom_gene(id = "genes")` isolates its discrete `Strand` fill palette via `scale_for(..., layers = "genes")` so it never collides with `scale_fill_identity_pct()`.

{{snippet:case-sankey:drawing}}

## 3. Attach outer-flank labels to each mirrored instance {#layers}

Because every CDS appears on both mirrored banks, the label loop builds explicit **`instance_id`** strings (`"left:<seq_id>"` and `"right:<seq_id>"`). Left-bank descriptions point outward left (`side = "negative", hjust = 1`); right-bank descriptions point outward right (`side = "positive", hjust = 0`), wrapping long names neatly (`fit = "wrap", wrap = 22, max_lines = 3`) so the `145 mm` corridor remains completely open for ribbons.

{{snippet:case-sankey:labels}}

## 4. Design choices & how to adapt this figure {#adapt}

| Design element | Implementation in `case-sankey.R` | Why it works & how to adapt |
| --- | --- | --- |
| Wide central corridor | `coord_sankey(column_gap = 145, fit = "labels", clip = "off")` | Separates 10 crossing flows cleanly on a `12 × 16 in` canvas; reduce to `45–60 mm` on `8 in` figures |
| Mirrored outer labels | `instance_id = paste(column, seq_id, sep = ":")` | Keeps `left:` and `right:` text pointing away from ribbons using `side = "negative"` / `"positive"` |
| Wrapped descriptions | `label_repel(fit = "wrap", wrap = 22, max_lines = 3)` | Fits full enzyme names cleanly at `3.25 pt` equivalent size without manual XY tuning |
| Shared bottom legends | `guide_coloursteps(direction = "horizontal", even.steps = FALSE)` | Displays non-uniform `50/80/90/95/100` identity breaks cleanly beneath `Strand` and `Sequence` |

## Complete runnable code {#map}

Run the full script in a clean R session with `ggchord` v0.50.0-beta.2. The rendered figure at the top of this page uses a `12 × 16 in` canvas at `144 dpi`.

{{example:case-sankey}}
