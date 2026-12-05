Draw the same three intervals twice on a 100 bp reference R. First give them one fixed fill. Then map the category of each interval to its fill and read the resulting legend.

## Supply the observations and draw their extent {#layers}

The layer receives intervals 10–25, 40–55 and 70–85 on R. Their endpoints determine the feature widths. A single fill supplied outside `aes()` applies to all three.

{{example:fixed-features}}

## Change a mapping and read its legend {#scales}

Map `fill` to `type`. The first and third intervals are genes and get the same colour. The middle interval is a repeat and gets the other colour. A named palette links each category to its legend entry.

{{example:category-fill}}

Imagine adding another repeat elsewhere on R. With the category mapping it will pick up the existing repeat colour. If you change the palette, both repeats change together. If you move an endpoint in its row, only that feature changes extent. This gives you a way to decide whether a requested edit belongs in the data, the mapping or the scale.

## Choose which component owns an adjustment {#roles}

| Intended change | Component | One check in the output |
| --- | --- | --- |
| Count how many distinct bases are covered in a window | Stat | Inspect the count and denominator before styling the bars. |
| Separate nearby feature bodies or anchor their labels | Position and label layout | Compare the source anchor with the placed body and text. |
| Arrange sequence rows or put them on arcs | Sequence layout and Coord | Reuse the same observations and follow the endpoints in both views. |
| Change how a value reads, or how the frame looks | Scale, guide and theme | Check which values map to the colours, how the key explains them, and how labels are styled. |

Ordinary visual scales train across participating layers for their aesthetic. `scale_for()` can select particular layers or tracks. See [Legends and keys](legends.md) for layer participation, combined keys and colour bars. For inputs and exact defaults, use the [API reference](reference.md). [Inspect the stages of a layer](diagnostics.md) when you need to see the data after a statistic or position adjustment.
