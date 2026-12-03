An arrow can use its fill to identify a strand while a ribbon uses fill to encode percentage identity. Decide what the reader should learn from each key before choosing colours.

## Label the selected observations {#styles}

The following plot retains every selected gene. It labels the first CDS on each reference by its start coordinate. A stable layer ID connects the labels to the coding layer. Check the labelled arrow on each backbone, then follow one ribbon between them.

{{example:chord-scoped-colours}}

## Give each fill its own meaning {#categories}

Here `scale_for()` applies a strand scale to the gene layer and a continuous identity scale to the ribbon layer. The selected annotations on these two references carry only the plus strand, so its key is the only strand entry. The numeric legend describes the HSPs. Setting a single `fill` outside the mapping gives every mark on that layer the same colour.

For a single measurement-free comparison, examine the same five pUC19 features below. The first figure shows their locations in one colour. The second maps their recorded types to three named colours. The same palette names keep colours consistent after sorting.

{{example:fixed-features}}

{{example:category-fill}}

Next, change [sequence order and display direction](multi-sequence-layout.md) while retaining these data meanings.
