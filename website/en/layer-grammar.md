The quickest way to choose a component is to say what should change in the picture. Use the same pUC19 annotations below. First look at where they are, then use their recorded types to explain the colours.

## Supply the observations and draw their extent {#layers}

The reference table supplies the complete circular sequence. A feature layer supplies its own intervals. The example gives all intervals one fixed fill; the positions and lengths come from the table. If a layer inherits plot data it receives the table passed to `ggchord()`. A backbone layer can declare a coordinate reference on an empty plot, and an observation layer can still bring its own table.

{{example:fixed-features}}

## Change a mapping and read its legend {#scales}

Map `fill` to the observed `type` column, then use a named palette. The shape and location of a given interval stay the same while the legend identifies its category. A fixed colour belongs directly on the geometry. Map a column inside `aes()` when the variation is part of the data.

{{example:category-fill}}

## Choose which component owns an adjustment {#roles}

| Intended change | Component | One check in the output |
| --- | --- | --- |
| Count how many distinct bases are covered in a window | Stat | Inspect the count and denominator before styling the bars. |
| Separate nearby feature bodies or anchor their labels | Position and label layout | Compare the source anchor with the placed body and text. |
| Arrange sequence rows or put them on arcs | Sequence layout and Coord | Reuse the same observations and follow the endpoints in both views. |
| Change how a value reads, or how the frame looks | Scale, guide and theme | Check which values map to the colours, how the key explains them, and how labels are styled. |

Ordinary visual scales train across participating layers for their aesthetic. `scale_for()` can select particular layers or tracks. For inputs and exact defaults, use the [API reference](reference.md). [Inspect the stages of a layer](diagnostics.md) when you need to see the data after a statistic or position adjustment.
