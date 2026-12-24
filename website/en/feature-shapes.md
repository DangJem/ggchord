A feature table supplies a source location. `geom_feature()` interprets that location and draws an annotation. `shape_spec()` describes the outline. Changing the shape leaves the recorded coordinates intact.

## Choose a preset {#feature-shape-presets}

Use `shape_spec("arrow_block")` for a directional interval with a visible shaft and shoulders. The [preset catalogue](../../man/shape_spec.Rd) lists the interval outlines and the presets shared with point and cut layers. Choose a body or end that is legible at the final output size.

| Preset | Outline | Locations |
| --- | --- | --- |
| `block` | Flat-ended interval or anchored square | Interval, site, cut |
| `arrow_block` | Rectangular shaft and shouldered triangular head | Interval |
| `arrow_flush` | Rectangular shaft with a head flush to the body width | Interval |
| `triangle` | Triangle occupying the full span | Interval |
| `arrow` | Line shaft with a triangular head | Interval, site, cut |
| `chevron` | Triangular head and notched tail | Interval |
| `capped_line` | Narrow path with caps at both ends | Interval |
| `circle`, `diamond` | Centred circle or diamond | Interval, site, cut |
| `lollipop` | Stem and circular head | Interval, site, cut |
| `tick` | Normal stroke perpendicular to the backbone | Interval, site, cut |

## Set the head, body and tail {#parts}

Start from `shape_spec("prototype")` when you need independent control of the three parts. Dimensions use millimetres. The length of a visible arrowhead can be constrained by a short interval. To show a very short interval by its midpoint, choose the `circle` preset and keep both source endpoints in the data.

For an arrow, `head_length` runs along the reference and `head_width` runs across it. For a prototype with a notched tail, set `body_shape = "block"`, `head_shape = "triangle"` and `tail_shape = "notch"`. A preset only accepts options for parts it has. Use `short_span = "shrink"`, `"block"` or `"error"` for a profile with adjustable end lengths.

## Use a shape with different locations {#locations}

An interval has a start and an end. A site has one residue position. A cut is an interbase boundary on a specified strand. Point, block and diamond are examples of shapes that can be assigned to more than one location. For positions and strand conventions, see [features and sites](annotations.md).

## Compare built-in presets, `shape_part()` styling and `geom_seq_region()` {#shape-gallery}

When a single solid fill is not enough, pass **`shape_part()`** objects to the `head` and `body` arguments of `shape_spec()` to colour a feature's shaft and directional tip independently — for example, highlighting catalytic domains or promoter arrowheads. Pair features with **`geom_seq_region()`** to lay soft translucent locus highlights behind the sequence backbone itself.

{{example:feature-shapes-parts}}

## Map categories to shapes {#mapping}

Here a short illustrative reference holds a directional feature and a region. Map the category in `aes(shape = kind)` and give each category its outline with `scale_shape_manual()`. An explicit fixed shape on the layer takes precedence over this mapping.

```r
library(ggplot2)
library(ggchord)

reference <- data.frame(seq_id = "A", length = 100, seq_unit = "bp")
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

Use the same shape specification with `geom_gene()` or `geom_primer()` when their positional conventions match the data. Use `geom_site()` to position a point symbol independently of any surrounding interval.
