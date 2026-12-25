Because every sequence in a Sankey plot appears twice—once on the query bank and once on the subject bank—clean **backbone silhouettes** and restrained **axis tick formatting** matter twice as much as in single-copy views. Drawing thick, dark ticks on all four sides of a cluttered mirrored layout adds visual static fast; pairing the right `geom_seq(shape = ...)` profile with selective `guide_seq_axis(sequences = ...)` and tangent-aware tick rotation produces textbook-grade clarity.

## Compare four backbone silhouettes across mirrored banks {#shapes}

`ggchord` renders all four standard backbone profiles identically on both query and subject columns without losing linear `1..L` coordinate alignment. Compare **`shape = "line"`**, **`shape = "band"`**, **`shape = "double"`**, and **`geom_seq_arrow(..., marker_count = 3)`** across the same two-sequence layout:

{{example:sankey-backbone-shapes}}

Match each silhouette to its communication role:

- **`shape = "line"` (top left):** A slim single-stroke spine keeping maximum clean space for homology corridors, strand lanes, and outer tracks—the best quiet choice for dense multi-genome figures.
- **`shape = "band"` (top right):** A filled physical bar of width `thickness` (`mm`) accepting `fill` mapping plus an independent border `colour`. Ideal when encoding chromosome class, genome identity, or focal emphasis directly inside the spine itself.
- **`shape = "double"` (bottom left):** Renders paired parallel strokes to symbolize double-stranded DNA explicitly (`thickness = 2.6 mm` keeps both strands cleanly resolved on both banks).
- **`geom_seq_arrow(..., marker_count = 3)` (bottom right):** Places three repeating directional chevrons along each column so readers recognize `1 → L` polarity immediately—even when middle sections sit beneath dense ribbons or annotations.

Keep aesthetic ownership crystal clear: **one-dimensional strokes (`"line"`, `"double"`, `geom_seq_arrow()`) consume `colour`, whereas filled polygons (`"band"`) consume `fill`** (with `colour` governing only the outer border). Passing `fill = seq_id` to `shape = "line"` leaves every spine unchanged.

## Highlight one focal axis with `guide_seq_axis(sequences = ...)` {#subset}

In a query-versus-reference Sankey figure comparing **`Focal`** against **`Partner`**, printing equally bold tick rulers on every sequence doubles ink without adding insight. Passing **`guide_seq_axis(sequences = "Focal", side = "negative", theme = ...)`** inside `scale_seq_continuous()` highlights ticks **exclusively** on `Focal` in warm terracotta while silencing background ticks on `Partner`:

{{example:sankey-axis-subset}}

Remember one strict validation contract enforced by `guide_seq_axis()`: **its local `theme = theme(...)` accepts only standard ggplot2 axis elements—`axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, and `axis.title`** (never `ggchord.axis.*`). Setting `side = "negative"` on vertical `axis = "y"` places the highlighted focal ruler safely along the flank away from dense ribbons crossing the central corridor (note that on a mirrored pair, both copies of `Focal` receive the crisp highlighted ticks consistently).

## Compare `"horizontal"`, `"parallel"`, and `"perpendicular"` tick labels on curved rails {#orientation}

One subtle engineering highlight inside `R/coord-sankey.R` is **`ggchord_sankey_bent_ticks()`**: when `curvature != 0`, automatic tick labels automatically recompute the rail normal in physical units and follow the visible curve tangent—including at the endpoints! Compare **`orientation = "horizontal"`**, **`"parallel"`**, and **`"perpendicular"`** on curved `48,000 bp` / `36,000 bp` rails:

{{example:sankey-axis-orientation}}

Read all three panels closely to pick the crispest style for your figure:

- **`orientation = "horizontal"` (left):** Keeps every number upright on the page regardless of rail bend. Comma-formatted strings (`40,000`) read naturally like standard y-axis labels—just allow sufficient vertical span so adjacent values never stack on short sequences.
- **`orientation = "parallel"` (middle):** Rotates numbers straight along the visible curved tangent (kept right-side up automatically). Because labels hug the rail closely, `"parallel"` excels when rails are tall, curved, or surrounded by narrow outer margins.
- **`orientation = "perpendicular"` (right):** Stands every tick number straight out along the rail normal. Crisp for short values (`1`, `50`, `100`), though wide comma-formatted genomic coordinates (`48,000`) protrude farther laterally toward neighbouring ribbons or labels.

Whenever genome sizes exceed `10,000 bp`, compact labels via `scale_seq_continuous(labels = scales::label_number(scale = 1e-3, suffix = " kb"))` shorten `48,000` into `48 kb`, cutting horizontal protrusion nearly in half across every orientation!

## Placing ticks cleanly away from ribbons and outer tracks {#side}

Every vertical sequence spine (`axis = "y"`) exposes two local flanks: **`side = "negative"`** (left flank on vertical rails) and **`side = "positive"`** (right flank on vertical rails). Because ribbons exit the left column rightward (`positive` face) and land on the right column leftward (`negative` face), pay careful attention to tick placement:

1. **Choose `guide_seq_axis(side = "negative")` or `"positive"` deliberately:** On dense comparisons where outer flanks hold long gene descriptions (`case-sankey.R`), placing subtle muted ticks along the inner side or reducing break density (`breaks = pretty_breaks(4)`) prevents label collisions with gene arrows.
2. **Silence redundant ticks on pure topology diagrams:** When illustrating clade structure, `column_gap`, or ribbon routing (`sankey-column-gap`, `sankey-groups-gap`), calling `scale_seq_continuous(guide = "none")` removes distracting numbers while keeping exact base-pair coordinates active underneath every ribbon.

## Summary table of Sankey backbone and axis controls {#axis-table}

| Control | Function | Key values / units | Visual result |
| --- | --- | --- | --- |
| `shape` | `geom_seq()` | `"line"`, `"band"`, `"double"` | Silhouette of both mirrored rails |
| `thickness` | `geom_seq()` | `mm` (scalar or named `seq_id`) | Width of `"band"` or spacing of `"double"` |
| `marker_count` | `geom_seq_arrow()` | Positive integer (e.g., `3`) | Repeating direction chevrons along each column |
| `sequences` | `guide_seq_axis()` | Character vector of `seq_id` | Renders ticks only on selected sequences |
| `side` | `guide_seq_axis()` | `"positive"`, `"negative"`, `"auto"` | Selects which flank carries ticks |
| `orientation` | `guide_seq_axis()` | `"horizontal"`, `"parallel"`, `"perpendicular"` | Controls tick text rotation along straight or curved rails |
| `theme` | `guide_seq_axis()` | `axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, `axis.title` | Restyles selected axis locally |

## Diagnosing common backbone and tick pitfalls {#axis-troubleshoot}

- **Unsupported element name inside `guide_seq_axis(theme = ...)`:** Use only standard ggplot2 axis names (`axis.line`, `axis.ticks`, `axis.ticks.length`, `axis.text`, `axis.title`), never `ggchord.axis.*`.
- **`fill = seq_id` has no visible effect on `geom_seq(shape = "line")`:** Strokes read `colour`; switch to `shape = "band"` whenever you want a filled backbone rectangle.
- **Arrow direction disappears beneath dense homology bands:** Increase `marker_count = 3` on `geom_seq_arrow()` and place the backbone layer *after* `geom_link_ribbon()` so arrows render cleanly on top.
- **Wide tick labels crowd outer gene descriptions:** Format labels in kilobases (`scales::label_number(scale = 1e-3, suffix = " kb")`) or pass fewer `breaks` inside `scale_seq_continuous()`.
- **Curved rail ticks tilt awkwardly at `|curvature| > 0.30`:** Dial back `curvature` to `0.10–0.20` and inspect `orientation = "horizontal"` or `"parallel"` so endpoint numbers remain comfortable to read.

## Using `shape = "band"` to turn mirrored rails into semantic legends {#band-semantics}

In multi-species comparisons where sequences belong to distinct **taxonomic classes, host genera, or plasmid replicon types**, replacing thin lines with **`geom_seq(shape = "band", thickness = 3.2, colour = "grey25")`** converts the mirrored rails themselves into unmistakable visual bars. Because both query and subject columns share identical `fill` hues across the corridor, readers immediately distinguish intra-group matches (same-colour ends) from inter-group transfers (mismatched-colour ends)—even from the back row of a conference room. Just remember that adding `fill` onto `geom_seq()` means isolating ribbon `fill = identity_pct` with `scale_for(..., layers = "hits")` so the backbone's discrete palette never collides with the ribbon's continuous identity gradient!

## Formatting clean endpoint breaks on genomic coordinates {#endpoint-breaks}

One subtle polish difference separates an amateur ruler from a journal-ready ruler: by default, `scale_seq_continuous()` picks round interior breaks (`20,000`, `40,000`, `60,000`), leaving readers guessing whether a phage ends at `60,000 bp` or `64,323 bp`. Passing explicit `labels = scales::label_comma()` and checking both endpoints (`1` and `L`) ensures every reader sees true sequence bounds immediately across both mirrored columns. When a focal rail runs slightly short beside a dense gene cluster, lowering break count or switching `orientation = "parallel"` keeps the endpoint numbers crisp without encroaching on flanking CDS arrows.

## Why `geom_seq_arrow()` draw order protects orientation cues {#arrow-order}

Always keep `geom_seq_arrow()` positioned **after** `geom_link_ribbon()` and `geom_seq_region()` in your `+` layer stack. If a semi-transparent yellow ribbon renders *over* the spine arrow, the tip at `pos = L` loses contrast and readers can miss a crucial `orientation = -1` reversal on one genome. When thick ribbons meet dense genomes, bumping `marker_count = 3` guarantees repeated directional chevrons remain unmistakably visible inside every unobstructed gap along the column.

## Using `marker_count` and `linewidth` to balance long vs. short rails {#marker-balance}

When pairing a `64 kb` phage next to a `32 kb` phage, applying identical `marker_count = 3` places directional chevrons more closely together on the shorter rail than on the longer one. For uniform visual rhythm across unequal molecules, keep `geom_seq_arrow()` slim (`linewidth = 1.0–1.2`) and rely on **one crisp terminal arrowhead** (`marker_count = 1`, the default) on shorter sequences while reserving `marker_count = 3` for long curved rails or densely overlaid loci where the tip arrow might vanish behind neighbouring features.

## Checking tick contrast across printed and screen themes {#tick-contrast}

Always inspect `axis.line` and `axis.text` contrast whenever switching from `theme_ggchord_publication()` to `theme_ggchord_dark()`: dark charcoal backgrounds swallow default dark-grey ticks instantly unless you lighten the axis elements inside `guide_seq_axis(theme = ...)` (for example `axis.line = element_line(colour = "grey75")`, `axis.text = element_text(colour = "grey85")`). Keeping those theme tweaks strictly inside `guide_seq_axis()` preserves clean global styling across every remaining layer.

Remember also to match `geom_seq(shape = "double")` thickness carefully (`2.4–2.8 mm`): narrower settings merge both parallel DNA strokes visually inside small PDF thumbnails.
