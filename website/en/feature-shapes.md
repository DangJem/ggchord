Feature tables declare *where* an observation sits; `shape_spec()` controls *what outline* `geom_feature()` draws there. Changing a preset or styling individual arrow parts never modifies the underlying biological coordinates.

## Built-in shape presets {#feature-shape-presets}

Use `shape_spec("arrow_block")` for a shouldered directional arrow, or pick any preset from the [preset catalogue](../../man/shape_spec.Rd) suited to your final print size:

| Preset | Outline | Supported locations |
| --- | --- | --- |
| `block` | Flat-ended interval or anchored square | Interval, site, cut |
| `arrow_block` | Rectangular shaft with shouldered triangular tip | Interval |
| `arrow_flush` | Rectangular shaft with flush triangular tip | Interval |
| `triangle` | Full-span triangle | Interval |
| `arrow` | Line shaft with triangular tip | Interval, site, cut |
| `chevron` | Pointed head with notched tail | Interval |
| `capped_line` | Narrow stroke with end caps | Interval |
| `circle`, `diamond` | Centred circle or diamond | Interval, site, cut |
| `lollipop` | Stem with circular head | Interval, site, cut |
| `tick` | Perpendicular stroke across the backbone | Interval, site, cut |

## Customize head, body and tail dimensions {#parts}

Use `shape_spec("prototype")` when you need separate control over `body_shape`, `head_shape`, and `tail_shape` in millimetres (`head_length` along the sequence, `head_width` perpendicular to it). When an interval is shorter than the requested arrowhead, `short_span = "shrink"`, `"block"`, or `"error"` sets the fallback rule explicitly.

## Share presets across intervals, sites and cuts {#locations}

Intervals carry `start..end`, sites carry a single residue `pos`, and cuts carry an interbase boundary (`0..L`). Shapes such as `block`, `circle`, `diamond`, `lollipop`, and `tick` apply consistently across all three location types (see [Positions and labels](annotations.md)).

## Style parts independently with `shape_part()` and `geom_seq_region()` {#shape-gallery}

Pass **`shape_part()`** to `head` and `body` inside `shape_spec()` to colour an arrow's shaft and tip independently — useful for highlighting catalytic tips or promoter orientations. Pair features with **`geom_seq_region()`** to place soft locus highlight bands directly behind the backbone.

{{example:feature-shapes-parts}}

## Map discrete categories to shapes {#mapping}

Map a categorical column in `aes(shape = kind)` and assign presets with `scale_shape_manual()`. A fixed `shape = ...` set outside `aes()` overrides the mapping, matching standard `ggplot2` precedence.

```r
library(ggplot2)
library(ggchord)

reference <- data.frame(seq_id = "A", length = 100, domain_type = "cell")
features <- data.frame(
  seq_id = "A", start = c(15, 62), end = c(45, 81),
  strand = c("+", "."), kind = c("Coding", "Region")
)

ggchord(reference) +
  geom_seq(aes(seq_id = seq_id, length = length)) +
  geom_feature(
    aes(seq_id = seq_id, start = start, end = end, strand = strand, shape = kind, fill = kind),
    data = features
  ) +
  scale_shape_manual(values = c(Coding = "arrow_block", Region = "block")) +
  coord_collinear()
```

The same `shape_spec()` syntax works identically on `geom_gene()`, `geom_primer()`, and `geom_site()`.
