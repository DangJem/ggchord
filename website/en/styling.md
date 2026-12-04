Two gene rows specify opposite strands. Two schematic matches have identity values of 95% and 80%. Colour can encode either quantity on the layer that draws it.

## Label the selected observations {#styles}

The gene rows contain their labels, `g1` and `g2`, as feature IDs. Naming the coding layer lets the label layer find the exact arrow for each ID. Follow each label to the corresponding gene.

{{example:chord-scoped-colours}}

## Give each fill its own meaning {#categories}

Here `scale_for()` gives the gene layer a two-strand key and the ribbon layer a continuous identity key. Compare the two arrow fills with their strand symbols and the two ribbon fills with their percentages.

To see what a colour mapping itself changes, set aside the two-sequence comparison and draw three intervals on a single reference R. All three now share one feature layer. The first plot gives all three one fixed fill. The second maps their types, gene and repeat, to a named palette. Their positions stay the same.

{{example:fixed-features}}

{{example:category-fill}}

Next, change [sequence order and display direction](multi-sequence-layout.md) while retaining these data meanings.
