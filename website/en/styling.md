Suppose you see a green shape in a figure. Does it identify the class of a feature, or the strength of a match? First draw one layer twice so you can tell what the colour represents. Then add a second kind of observation and give each layer its own legend.

## Read one colour rule {#categories}

Start with three intervals on a reference called R. All three belong to the same feature layer. The first plot gives every interval a fixed fill, so colour alone cannot tell you which interval is a gene.

{{example:fixed-features}}

In the next plot the positions stay the same. Now the fill is mapped to the `type` column. The two genes share a colour and the repeat has another. The legend lets a reader recover the category by looking at the mark.

{{example:category-fill}}

## Label two kinds of observations and read their keys {#styles}

Return to two sequences, A and B. The gene arrows carry a biological strand, while the ribbons carry a percentage identity, here 95% or 80%. Look at a gene name first. Its feature ID, `g1` or `g2`, links the name to a particular arrow. Now read the arrow's fill against the strand key. For a ribbon, use the identity key instead.

First give just the ribbons their own fill scale. Read the two identity values against the key. The reference backbones establish where the matches lie.

{{step:chord-scoped-colours:ribbons}}

Next add the gene layer to the stored plot. Match its fill to strand and attach the names to its arrows. The full example lets you compare the new categorical key with the existing continuous one.

{{example:chord-scoped-colours}}

The code names the gene and ribbon layers. Each `scale_for()` points at one named layer, so strand categories can have two distinct colours and identity can vary along a continuous scale. The same reader can now recover both types of observation from the same figure.

Next, change [sequence order and display direction](multi-sequence-layout.md) while retaining these data meanings.
