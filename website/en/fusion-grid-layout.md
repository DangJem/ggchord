Most multi-panel scientific figures follow a structured row-and-column blueprint: an overview spanning two stacked detail tracks on the right, a wide banner above two narrow inset plots, or a balanced matrix with measured gutters separating adjacent axes. `layout_fusion_grid()` expresses those blueprints directly without manually calculating `[0, 1]` bounding boxes. It validates every matrix cell, weight vector, grid dimension, and physical gap before rendering starts, ensuring that every registered panel occupies a valid rectangle inside the composition canvas.

## Understand the `design` character matrix {#design-matrix}

Unlike string-based patchwork specs such as `"AB\nAC"`, `layout_fusion_grid()` expects `design` to be a **nonempty R character matrix** whose non-missing entries match the exact panel IDs registered in `ggchord_fusion()`. Use `NA_character_` to leave a grid cell intentionally empty. Every unique panel ID must appear in a **single connected rectangle** — L-shaped or split allocations fail immediately with an explicit error because plot viewports cannot occupy non-rectangular masks.

In the example below, the chord overview `"ov"` spans both rows of the left column while `"top"` and `"bot"` stack neatly in the right column. Setting `byrow = TRUE` lets the matrix declaration read visually left-to-right, top-to-bottom just like the rendered figure.

{{example:fusion-grid-design}}

Because `layout_fusion_grid()` validates `setequal(ids, design[!is.na(design)])`, forgetting to place a panel from `panels`, misspelling a panel name, or referencing an unknown ID stops immediately and reports the exact `missing` and `unknown` sets. When `design` is supplied together with `nrow` or `ncol`, both dimensions must agree with `nrow(design)` and `ncol(design)`. Empty string `""` cells are rejected; always represent blank space explicitly with `NA_character_`.

## Weight rows and columns with `widths` and `heights` {#weights}

Equal columns often waste horizontal space on square circular overviews while starving linear collinear tracks that need wide horizontal rulers. `widths` and `heights` accept positive finite numeric weight vectors whose lengths are either `1` (recycled evenly across every column or row) or equal to `ncol(design)` / `nrow(design)`. Internally, `ggchord_fusion_grid_areas()` normalizes the vector by its sum after subtracting physical inter-cell gaps, so `widths = c(2, 1)` and `widths = c(4, 2)` allocate the exact same column proportions.

Adding `gap = 6` inserts an absolute physical clearance of 6 mm between adjacent rows and columns (you can pass either a plain numeric value in millimetres or an absolute `grid::unit()` such as `unit(6, "mm")`). Notice how `NA_character_` keeps the bottom-right slot open in the next figure while `"a"` receives twice the horizontal space of `"b"`, and `"c"` receives 1.4 times the vertical height of the top row. Subtle translucent panel backgrounds make the exact cell boundaries immediately visible for inspection.

{{example:fusion-grid-weights-gap}}

Because `gap` is measured in physical millimetres rather than relative canvas fractions, saving the same plot at 12 inches wide keeps the exact 6 mm gutter instead of ballooning the whitespace. Conversely, specifying a gap so large that `(n - 1) * gap` exceeds the available canvas triggers a clear error (`gaps exceed the available canvas`) rather than collapsing panels to negative widths.

## Automatic placement with `nrow` and `ncol` {#auto-grid}

When every panel deserves an equal slot, omit `design` and pass either `nrow`, `ncol`, or neither:

| Call | Behaviour for 3 panels (`a`, `b`, `c`) |
| --- | --- |
| `layout_fusion_grid()` | Chooses `ncol = ceiling(sqrt(n))` (`2 × 2` grid; bottom-right cell stays `NA_character_`) |
| `layout_fusion_grid(ncol = 3)` | Single horizontal strip (`1 × 3`) |
| `layout_fusion_grid(nrow = 3)` | Single vertical stack (`3 × 1`) |
| `layout_fusion_grid(ncol = 2, widths = c(1.2, 1))` | Two columns with unequal widths; third panel starts row 2 left |

Automatic mode fills cells row-by-row in the exact list order passed to `ggchord_fusion()`. Supplying both `nrow` and `ncol` whose product is smaller than the number of views fails immediately with `the grid has fewer cells than views`.

## Replace an existing layout cleanly with `+` {#replace}

`ggchord_fusion()` creates a default automatic grid when `layout = NULL`. Passing a layout directly via `ggchord_fusion(panels, layout = ...)` or adding one later with `+ layout_fusion_grid(...)` produces the exact same result, and adding a second layout replaces the first rather than nesting two grids. That makes it easy to store a base multi-panel object in a variable and compare `ncol = 1` stacked views against `ncol = 2` side-by-side arrangements during exploratory analysis without rebuilding child plots.

## Tune gaps and panel aspect ratios for cross-panel bridges {#gutter-tuning}

When `geom_link_ribbon()` or `fusion_magnify_manual()` spans two neighbouring grid cells, `gap` controls the physical corridor available for smooth Bezier handles and dashed magnification leaders. Too tight a gutter (`gap = 0` or `1 mm`) forces curved ribbons to bend sharply across tick labels and panel titles; widening `gap` to `6–10 mm` gives bridges breathing room while keeping the panels visually grouped. For circular views (`coord_chord()`, `coord_circular()`, `coord_spokes()`), keep the cell close to square by balancing `widths` / `heights` against the figure's overall export dimensions (`width` and `height` in `ggsave()`). If a grid cell still looks slightly oversized compared with the sequence geometry inside, adjust `panel.margin` or `plot.margin` inside the child plot rather than distorting the global canvas ratio.

## Parameter reference and common validation errors {#reference}

Every argument of `layout_fusion_grid()` is validated strictly when declared:

| Argument | Default | Rule |
| --- | --- | --- |
| `design` | `NULL` | Nonempty character matrix; `NA_character_` marks blank cells; each ID must form one rectangle |
| `widths` | `1` | Positive finite vector of length `1` or `ncol` |
| `heights` | `1` | Positive finite vector of length `1` or `nrow` |
| `nrow`, `ncol` | `NULL` | Positive integer scalar; must agree with `design` if provided |
| `gap` | `0` | Single non-negative absolute distance in mm or absolute `grid::unit()` |

Two mistakes account for most early errors: passing a patchwork-style multiline string like `"ab\nc#"` instead of `matrix(c("a", "b", "c", NA_character_), nrow = 2, byrow = TRUE)`, and passing relative units like `unit(0.05, "npc")` to `gap` instead of an absolute distance in millimetres. Fix both at the declaration site and switch to `layout_fusion()` whenever you need arbitrary coordinates, physical `mm`/`in` bounds, or intentionally overlapping inset panels.


## How canvas space is reserved before grid allocation {#budget}

A common surprise for newcomers is noticing that `widths = c(2, 1)` applies to the **inner content canvas**, not necessarily to the entire saved PNG width. Before `ggchord_fusion_grid_areas()` computes a single rectangle, `ggchord_build_fusion_core()` runs two reservations in strict physical millimetres:

1. **Root plot decorations (`ggchord_fusion_decoration()`)**: any root `labs(title = ..., subtitle = ..., caption = ..., tag = ...)` and `theme(plot.margin = ...)` claim their exact native gtable height and width from the outer edges of the device.
2. **Outside guide budget (`ggchord_fusion_guide_budget()`)**: every active collected guide box (`left`, `right`, `top`, `bottom`) subtracts its measured width or height plus a `4 mm` breathing buffer (`widths <- ifelse(sizes > 0, sizes + 4, 0)`).

Only the remaining rectangle (`area`) enters `ggchord_fusion_grid_areas()` to be divided by `gap`, `widths`, and `heights`. That order guarantees collected legends and root titles never crush or overlap a grid column — yet it also explains why placing an excessively tall vertical legend on a short landscape figure can shrink the remaining grid height until panels look cramped. Moving a wide legend to `legend.position = "bottom"` (with `guide_legend(nrow = 1)` or `nrow = 2`) often restores generous height to circular overviews and collinear gene tracks simultaneously.

## Worked grid blueprints for common genomics figures {#blueprints}

Reusing a few proven `design` matrices speeds up publication layout assembly considerably:

| Figure archetype | Recommended `design` (`byrow = TRUE`) | Suggested weights & `gap` |
| --- | --- | --- |
| Overview + stacked gene/GC tracks | `matrix(c("ov", "genes", "ov", "gc"), nrow = 2, byrow = TRUE)` | `widths = c(1.1, 1.4)`, `heights = c(1.2, 0.8)`, `gap = 6` |
| Wide banner genome + 2 zoomed loci | `matrix(c("full", "full", "z1", "z2"), nrow = 2, byrow = TRUE)` | `widths = c(1, 1)`, `heights = c(0.9, 1.1)`, `gap = 6` |
| Dotplot + top & right marginal tracks | `matrix(c("top", NA_character_, "dot", "right"), nrow = 2, byrow = TRUE)` | `widths = c(3, 1)`, `heights = c(1, 3)`, `gap = 2` |
| Three-view overview bar + wide detail | `matrix(c("chord", "sankey", "spokes", "detail", "detail", "detail"), nrow = 2, byrow = TRUE)` | `widths = c(1, 1.15, 1)`, `heights = c(1, 1.1)`, `gap = 6` |

## Diagnosing grid geometry errors quickly {#grid-errors}

Every validation message from `layout_fusion_grid()` pinpoints the exact mismatch:
- **`design must be a nonempty character matrix`**: replace any patchwork-style string (`"AB\nCD"`) with `matrix(c("A", "B", "C", "D"), nrow = 2, byrow = TRUE)`.
- **`panel 'x' must occupy a rectangle`**: make sure every occurrence of `"x"` fills a complete rectangular block with no missing interior cells or L-shaped arms.
- **`weights must match the grid dimensions`**: verify `length(widths)` is `1` or `ncol(design)`, and `length(heights)` is `1` or `nrow(design)`.
- **`design must allocate exactly the registered views`**: check the printed `missing:` and `unknown:` sets against `names(panels)` in `ggchord_fusion()`.
- **`gaps exceed the available canvas`**: either reduce `gap` (in mm) or increase `width` / `height` on the graphics device before retrying.

Finally, remember that `ggchord_fusion_grid_areas()` converts every validated matrix slot directly into a normalized `[0, 1]` `layout_fusion()` specification under the hood. That means there is zero performance difference between building a regular grid with `layout_fusion_grid()` and computing the same rectangles manually — use `layout_fusion_grid()` whenever your figure follows rows and columns, and reserve `layout_fusion()` for asymmetric overlaps or fixed `mm`/`in` print coordinates.


## Checking grid balance on different export aspect ratios {#aspect-balance}

A `design` matrix that looks balanced inside an `8 × 6 in` interactive window often stretches linear rows too tall or squashes circular chord panels into ovals when exported to a wide `16 × 7 in` slide deck. When moving a grid composition between aspect ratios, prefer adjusting `widths`, `heights`, and `gap` directly rather than hard-coding dummy whitespace inside child plots, because `ggchord_fusion_grid_areas()` recalculates every rectangular viewport proportionally against the new canvas dimensions. For hybrid figures mixing square circular plots with flat collinear tracks, inspect the rendered PNG alongside the final PDF to confirm that circular arcs remain centred and axis titles clear the surrounding panel borders comfortably.
