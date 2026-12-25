Complex publication figures rarely behave like a single flat grid. Often the upper half groups two related overview diagrams under a shared local legend, while the lower half holds a full-width collinear comparison or a zoomed alignment panel. Because `ggchord_fusion()` accepts nested `ggchord_fusion()` objects inside its `panels` list, you can build modular multi-level panel trees instead of wrestling with one giant coordinate matrix.

## Build a nested composition tree {#tree}

Creating a nested layout is identical to creating a flat one: assemble a child composition first (`upper`), verify it visually on its own, and then place it inside an outer `ggchord_fusion()` alongside sibling leaves (`lower`). In the example below, `upper` combines `"arc"` (`coord_chord()`) and `"spoke"` (`coord_spokes()`) with `guides = "keep"`, locking its local guide boundary so those legends stay beside their own panels. The outer composition stacks `upper` above `"lower"` (`coord_collinear()`) and draws a red root ribbon straight from `c("upper", "arc")` down to `"lower"`.

{{example:fusion-nested-tree}}

Look closely at the **list-column** `panel_path = list(c("upper", "arc"))` in `tibble()`. Inside `ggchord_fusion()`, a path is a character vector of panel IDs from root to leaf. Passing `"upper/arc"` as a single string does **not** split on `"/"` — instead, `/` is reserved for internal URL-encoding (`%2F`, and `%` as `%25`) so legitimate panel IDs containing slashes never collide with nested path separators! Always pass multi-level paths as character vectors inside a list-column when mapping `panel_path` / `panel_path2` or querying `export_ggchord_layout()`.

## How legend boundaries propagate down the tree {#guides-tree}

Nested compositions make the difference between `guides = "auto"` and `guides = "keep"` concrete:

| Child `guides` setting | What the outer parent Fusion does | Visual result |
| --- | --- | --- |
| `"auto"` | Walks inside the child tree and collects eligible leaf legends up to the outer parent | Legends unify at the top canvas edge |
| `"keep"` | Stops recursion at the child boundary (`reason = "nested_keep"`) | Child keeps its own local legends; outer parent collects only siblings |
| `"collect"` | Behaves like `"auto"` once nested inside a parent (the parent becomes the collecting boundary) | Outer parent absorbs eligible guides unless the child specifies `"keep"` |

In the figure above, setting `guides = "keep"` on `upper` prevents the outer root from stripping the two legends beside `"arc"` and `"spoke"`. Switch `upper` to `guides = "auto"` and the outer root with `guides = "collect"` would gather them into a single top-level legend box.

## Cross-level bridges and `fusion_magnify_manual()` {#cross-level}

Root-level `geom_link_ribbon()` and `geom_link_line()` layers can connect **any two leaf views** anywhere in the tree — two siblings inside different subtrees (`c("left", "chord")` → `c("right", "sankey")`), a root leaf to a nested leaf (`"lower"` → `c("upper", "arc")`), or a nested leaf to a multi-ring panel. A link may never target an intermediate `ggchord_fusion()` container itself, because only leaf plots register biological source coordinates.

For `fusion_magnify_auto()`, the rules are stricter by design: `from` must be a **direct** unfaceted sequence-path leaf or registered character leaf (`length(from) == 1L`), and `to` must be a new direct child ID in the same composition. Whenever your overview lives inside a nested subtree, use `fusion_magnify_manual(from = c("upper", "arc"), to = "detail", region = ...)` instead, supplying the prepared detail leaf explicitly.

## Layer scoping and export paths in nested trees {#scoping}

Nested compositions also preserve unambiguous addressing for cross-panel `scale_for()` and layout export. Build a target table with list-column `panel_path` containing exact paths such as `list(c("upper", "arc"), "lower")` paired with `layer_id`. Every nested child retains its own `render_events`, `composition_background`, and paper fill, which the parent flattens in exact z-order below root-level bridges so cross-level ribbons glide cleanly across child borders without disappearing underneath a child's ivory background.

If an error occurs inside a nested child during `diagnose_ggchord()` or `export_ggchord_layout()`, the failure record reports the full path vector (e.g. `c("upper", "arc")`) alongside the offending `layer_id`, while healthy siblings still complete and export their stage tables intact.

## Practical guidelines for organizing deep trees {#guidelines}

Keep nesting shallow — usually **two levels** (an outer page frame holding one or two grouped sub-compositions). Deeper trees make relative panel sizing harder to balance because every nested `gap` and `plot.margin` subtracts from its own sub-canvas before leaf plots measure their text. Always name subtrees semantically (`"overviews"`, `"cluster_row"`, `"sequence_zoom"`) rather than leaving auto-generated `"view-1"` labels, and test each subtree standalone at roughly its final physical dimensions (e.g. `width = 8, height = 3.5` inches) before plugging it into the outer composition.


## How panel backgrounds and z-order work during flattening {#flattening}

When a parent composition renders a nested `ggchord_fusion()` child, it does not simply paste a flattened bitmap image inside the child slot. Instead, `ggchord_build_fusion_core()` calls `ggchord_build_fusion(spec$plot, child_error, nested = TRUE)`, which returns structured `render_events`, `connection_grobs`, and `overlay_grobs` measured against the child viewport's exact millimetre rectangle. The parent then translates every exported bound by the child's `(offset_x, offset_y)` displacement, checks for path collisions (`nested panel path collision`), and stacks all layers across the whole figure in three strict strata:

1. **Composition & child backgrounds** (`composition_background = TRUE` ivory paper fillers and panel backgrounds), placed lowest so no child frame ever obscures a parent bridge.
2. **Child panel foregrounds** (sequences, gene arrows, axes, labels, and nested intra-group bridges).
3. **Root-level cross-panel bridges and magnification overlays**, drawn cleanly on top across child borders.

Because every child keeps its exact vector primitives inside the final PDF or SVG output, text and arrows stay razor-sharp regardless of nesting depth.

## Special characters in panel IDs and path escaping {#escaping}

Because internal flat keys join nested path segments with `"/"`, `ggchord_fusion_path_key()` automatically escapes literal `"%"` to `"%25"` and literal `"/"` to `"%2F"`, and `ggchord_fusion_path_ids()` decodes them cleanly with `utils::URLdecode()`. You rarely need to touch those encoded keys directly — always pass plain R character vectors such as `c("group_A", "strain/1")` inside list-columns (`panel_path = list(c("group_A", "strain/1"))`). Even accession-derived names containing slashes work safely without confusing the tree hierarchy.

## When to nest vs. when to use a flat `layout_fusion_grid()` {#nest-vs-flat}

Nesting solves real grouping problems, yet flattening is simpler whenever possible:

| Need | Prefer nested `ggchord_fusion()` | Prefer flat `layout_fusion_grid()` |
| --- | --- | --- |
| A sub-group of 2 panels needs its **own** local `guides = "keep"` boundary | Yes — nesting creates a clean scope | No — root `guides` applies uniformly |
| Reusing a finished 2-panel comparison module inside several manuscript figures | Yes — plug the object straight into `panels` | Awkward — requires merging all panels & re-indexing matrix |
| Connecting two panels inside one flat row-and-column blueprint | Unnecessary extra layer | Yes — simpler `panel_path = "a"` strings and fewer nested margins |
| Running `fusion_magnify_auto()` from an overview panel | Avoid nesting the overview (`from` must be a direct leaf) | Yes — direct leaf works seamlessly |

Keep that last row top of mind: plan which panel needs `fusion_magnify_auto()` before wrapping it inside a child `ggchord_fusion()`, or use `fusion_magnify_manual()` when linking across subtree levels.


## Designing modular R helper functions for nested panels {#modular-helpers}

As multi-panel scripts grow beyond three or four views, packaging each subtree inside a clean helper function prevents duplicated theme code and keeps panel names consistent across figures. Return each child `ggchord_fusion()` with an explicit `guides` policy and meaningful `layout_fusion_grid()` proportions, test the helper standalone with `view_ggchord()`, and assemble the final page in one readable top-level block that wires only root-level cross-panel bridges and outer titles. That modular structure also makes manuscript revisions effortless: when a reviewer asks to swap a chord overview for a spokes diagram, you edit one subtree helper without breaking any unrelated panels or scale definitions.

For reproducible research scripts, document every nested `panel_path` list right beside the bridge table it feeds so future readers can trace every connection from source table to leaf panel at a glance. Keeping a single named list of canonical colours and sequence orders at the top of the script guarantees that nested subtrees stay visually synchronized even across multi-figure supplementary sets.
