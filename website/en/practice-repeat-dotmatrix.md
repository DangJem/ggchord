How do you visualize tandem and inverted sequence repeat arrays as a continuous window-by-window similarity heatmap rather than discrete exact-match dots or alignment segments? This **R2** practice case computes a 100-bp canonical 7-mer Jaccard similarity matrix derived from the bundled real `pUC19` sequence (`inst/extdata/tutorial/pUC19.fna`) and projects every dual-interval cell directly with `geom_dotplot_rect()` on `coord_dotplot()` (in the style of `ModDotPlot` and `StainedGlass`).

{{figure:practice-repeat-dotmatrix}}

## Window-by-window k-mer similarity matrix {#inputs}

Starting from the verbatim `pUC19` sequence (`1..400 bp`), the script constructs a `2,400-bp` test locus containing three direct tandem copies (`0%`, `4%`, and `10%` point divergence) followed by one `5%`-diverged inverted copy flanked by unique `pUC19` segments. Non-overlapping `100-bp` windows are scored pairwise by strand-agnostic canonical 7-mer Jaccard similarity (`0–100%`).

{{step:practice-repeat-dotmatrix:inputs}}

## Dual-interval rectangle projection on `coord_dotplot()` {#plot}

`geom_dotplot_rect()` consumes `(seq_id, start, end)` on the query axis and `(seq_id2, start2, end2)` on the subject axis, projecting seamless filled rectangles without requiring strand or HSP direction columns. Direct tandem repeats emerge as off-diagonal bands parallel to the main diagonal, while the inverted repeat (`1,601–2,000 bp`) stands out as an orthogonal anti-diagonal band.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R2` (real `pUC19` sequence fragments from `inst/extdata/tutorial/pUC19.fna` assembled into a controlled tandem + inverted repeat benchmark; adapts `ModDotPlot` / `StainedGlass` matrix semantics).
- **Coordinate domain**: 1-based closed `bp` (`100-bp` non-overlapping windows).
- **Related guides**: [Alignment dot plots](dotplot.md), [Dotplot evidence](dotplot-evidence.md), and [Dotplot matrix](dotplot-matrix.md).

## Complete code and figure {#complete}

{{example:practice-repeat-dotmatrix}}
