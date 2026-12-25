{{figure:case-fusion}}

This six-panel composition tracks one homologous locus across four complete bacteriophage genomes and three distinct orders of magnitude — from four genome-wide overviews (**A** chord, **B** horizontal Sankey, **C** spokes, **D** collinear rows) down into a two-locus gene cluster (**E**) and finally into **60 individual nucleotides** (**F**) of a single coding sequence. Every connection across panels **A–B–C–D–E–F** anchors strictly to verified biological source coordinates.

## Choose the six views and inputs {#inputs}

The four overviews display the exact same six observed matches (HSPs), one closest to 4,000 bp for each pair of genomes. A coding sequence (CDS) is drawn when its source annotation carries a product name other than `hypothetical protein`, or when it overlaps either endpoint of a displayed HSP or either zoom window — contributing 5, 24, 41, and 30 CDS across `MT108731.1`, `MT118296.1`, `OQ646790.1`, and `OR222515.1`, respectively. Each outlined window in **D** contains six of those CDS arrows, so **E** displays the visible portion of all twelve, labelling the longest visible CDS on each row plus the specific CDS enlarged in **F**.

{{snippet:case-fusion:inputs}}

In **B** (`coord_sankey()`), the upper bank holds query copies and the lower bank holds subject copies, joined by translucent bands matching HSP identity. In **D** (`coord_collinear()`), each genome appears once on a full-length straight ruler so readers can spot the two zoom windows immediately.

{{snippet:case-fusion:sankey}}

{{snippet:case-fusion:drawing}}

## Distinguish biological links from magnification bridges {#layers}

Three cross-panel `geom_link_ribbon()` sets connect **A–B**, **A–C**, and **C–D**. Each endpoint names its panel path explicitly; because **B** shows every accession twice across its two Sankey banks, `instance_id2` selects the `"right:"` subject copy (keeping that internal prefix even when the Sankey lays its banks horizontally). By contrast, **D→E** and **E→F** use `fusion_magnify_manual()` so they render with translucent highlight frames and crisp magnification leaders instead of match ribbons.

{{snippet:case-fusion:connections}}

Read one row per connected pair of panel names below to confirm exactly how many biological interval links or zoom windows tie the six views together:

{{step:case-fusion:panel-pairs}}

## Read the multi-scale zoom from genome to bases {#reading}

Locate `MT118296.1` and `OQ646790.1` in **D**. Panel **E** enlarges `7,122–11,192 bp` on `MT118296.1` and `10,615–14,691 bp` on `OQ646790.1` (leaving 800 bp of flanking context beyond the `11,415–13,891 bp` HSP on `OQ646790.1`). Inside that lower row, follow the highlighted CDS `WGH15551.1` into **F** to read its first 60 bases (`11,006–11,065 bp`) inside `coord_grid()`. Alignment columns drive tile placement while the x scale maps those column ticks directly back to true source coordinates (`11,006` at left, `11,065` at right).

## Design choices worth adapting {#design-notes}

- **Per-panel breathing room**: **A** claims generous width via `layout_fusion()`, **B** labels outward from its horizontal banks, **C** pushes sequence names clear of outer arcs with `offset_along`, and **D** opens row gaps so zoom highlights remain unmistakable.
- **Fixed legend typography**: Each overview applies `render_policy(mode = "fixed")` so the shared `Identity` bar retains readable tick numbers alongside the two-row `Sequence` and `Strand` legends.
- **Shared visual scales**: `scale_for()` locks one `Strand` fill domain across the gene layers (`id = "genes"`) so forward (`+`) and reverse (`-`) arrows keep identical hues in **A**, **B**, **C**, **D**, and **E**.

## Complete reproducible script {#map}

Run the complete script below in a fresh R session to reproduce the full figure on a `16 × 14 in` canvas at `120 dpi`.

{{example:case-fusion}}
