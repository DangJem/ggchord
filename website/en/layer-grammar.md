`ggchord` follows standard `ggplot2` separation of concerns: fixed appearance parameters set directly on a `geom_*()` apply uniformly to that layer, whereas data-driven differences belong inside `aes()` and are governed by `scale_*()`. Comparing both on the same three intervals on a 100 bp sequence R makes the boundary concrete.

## Fixed styling outside `aes()` {#layers}

Passing `fill = ...` outside `aes()` colours all three intervals identically without creating a legend.

{{example:fixed-features}}

## Data-driven mapping inside `aes()` {#scales}

Moving `fill = type` inside `aes()` ties colour directly to the biological category column (`gene` vs. `repeat`), and `scale_fill_manual()` assigns colours and builds the legend automatically. Adding a fourth repeat row later inherits the repeat colour automatically; editing the palette updates every repeat together.

{{example:category-fill}}

## Which component owns each change {#roles}

| What you want to change | Owning component | Quick verification |
| --- | --- | --- |
| Summarize coverage or bundle dense hits | `stat_*()` | Inspect computed counts before styling |
| Separate overlapping shapes or anchor text | `position_*()` & `label_*()` | Confirm source coordinates stay unchanged |
| Reorder, flip, group, or change projection | `layout_*()` & `coord_*()` | Trace one endpoint across both views |
| Change colour palettes, axes, or typography | `scale_*()`, `guide_*()`, `theme_*()` | Check keys against mapped data values |

By default, visual scales train across every participating layer for that aesthetic; use `scale_for()` to scope scales to individual layers or tracks. See [Legends and keys](legends.md), [Scale scope](scale-scope.md), and [Provenance and diagnostics](diagnostics.md).
