A feature table supplies a source location. `geom_feature()` interprets that location and draws an annotation. `shape_feature()` describes the outline. Changing the shape leaves the recorded coordinates intact.

## Choose a preset {#feature-shape-presets}

Use `shape_feature("arrow")` for a directional interval with a visible shaft and shoulders. The [preset catalogue](../../man/shape_feature.Rd) lists the interval outlines and the presets shared with point and cut layers. Choose a body or end that is legible at the final output size.

| Preset | Outline | Locations |
| --- | --- | --- |
| `block` | Flat-ended interval or anchored square | Interval, site, cut |
| `arrow` | Shaft and shouldered triangular head | Interval |
| `arrow_flush` | Triangle as wide as the body | Interval |
| `arrow_triangle` | Triangle occupying the full span | Interval |
| `arrow_arc` | Narrow body with a triangular head | Interval |
| `chevron` | Triangular head and notched tail | Interval |
| `capped_line` | Narrow path with caps at both ends | Interval |
| `point`, `diamond` | Centred circle or diamond | Interval, site, cut |
| `lollipop` | Stem and circular head | Interval, site, cut |
| `tick` | Normal stroke | Interval, site, cut |
| `cut` | Separate stroke for each recorded strand boundary | Cut |

## Set the head, body and tail {#parts}

Start from `shape_feature("prototype")` when you need independent control of the three parts. Dimensions use millimetres. The length of a visible arrowhead can be constrained by a short interval. To show a very short interval by its midpoint, choose the point preset and keep both source endpoints in the data.

For an arrow, `head_length` runs along the reference and `head_width` runs across it. For a prototype with a notched tail, set `body_shape = "block"`, `head_shape = "triangle"` and `tail_shape = "notch"`. A preset only accepts options for parts it has. Use `short_feature = "shrink"`, `"block"` or `"error"` for a profile with adjustable end lengths.

## Use a shape with different locations {#locations}

An interval has a start and an end. A site has one residue position. A cut is an interbase boundary on a specified strand. Point, block and diamond are examples of shapes that can be assigned to more than one location. For positions and strand conventions, see [features and sites](annotations.md).

## Map categories to shapes {#mapping}

Here a short illustrative reference holds a directional feature and a region. Map the category in `aes(shape = kind)` and give each category its outline with `scale_shape_manual()`. An explicit fixed shape on the layer takes precedence over this mapping.

```r
library(ggchord)
library(ggplot2)

reference <- data.frame(accver = "A", length = 100, sequence_unit = "bp")
features <- data.frame(
  accver = "A", start = c(15, 62), end = c(45, 81),
  strand = c("+", "."), kind = c("Coding", "Region")
)

ggchord(reference) +
  geom_seq() +
  geom_feature(aes(shape = kind, fill = kind), data = features) +
  scale_shape_manual(values = c(Coding = "arrow", Region = "block")) +
  coord_collinear()
```

Use the same shape specification with `geom_gene()` or `geom_primer()` when their positional conventions match the data. Use `geom_site()` to position a point symbol independently of any surrounding interval.
