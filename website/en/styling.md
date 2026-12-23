Use fill for two readings of the same sequence comparison. Gene arrows show strand and ribbons show percentage identity. Give each layer a scale suited to its data so each mark can be read against its own key.

## Read one colour rule {#categories}

First decide what the fill should tell the reader. [Compare a fixed fill with a category mapping](layer-grammar.md#scales), then see [how layers enter a legend](legends.md#participation).

## Label two kinds of observations and read their keys {#styles}

The example uses two sequences, A and B. The gene arrows carry a biological strand, while the ribbons carry a percentage identity, here 95% or 80%. Look at a gene name first. Its feature ID, `g1` or `g2`, links the name to a particular arrow. Read an arrow's fill against the strand key and a ribbon's fill against the identity bar.

First give the ribbons their own fill scale. Follow the backbones to locate each match, then use the bar to identify the interval for its fill colour.

{{step:chord-scoped-colours:ribbons}}

Next add the gene layer to the stored plot. Match its fill to strand and attach the names to its arrows. Compare the two strand keys with the stepped identity bar.

{{example:chord-scoped-colours}}

The code names the gene and ribbon layers. Each `scale_for()` points at one named layer. The gene scale assigns a colour to each strand. The ribbon scale groups the recorded percentage values into intervals, so a ribbon's fill tells you which interval contains its percentage identity.

For track axes and multi-panel scale scoping, continue to [Track and visual scale scope](scale-scope.md). To change sequence order and orientation while keeping these data meanings, see [Arrange and orient sequence backbones](multi-sequence-layout.md).
