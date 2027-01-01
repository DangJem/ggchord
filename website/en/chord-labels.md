Readable labels often decide whether a chord diagram communicates its biological insight in two seconds or forces reviewers to squint at a legend. Around a curved ring, three challenges appear quickly: choosing text orientations that remain upright, naming only the most informative subset of genes without deleting unlabelled gene arrows, and routing leader lines cleanly when adjacent annotations crowd together.

`ggchord` addresses all three through dedicated label layers (`geom_seq_label()` and `geom_gene_label()` / `geom_feature_label()`) paired with explicit placement policies (**`label_layout_fixed()`** and **`label_layout_repel()`**).

## Orient sequence labels around curved arcs {#seq-labels}

Every chord diagram needs clear accession or chromosome names. Inside `geom_seq_label()`, pass **`label_layout_fixed(orientation = ..., side = ..., offset = ...)`** to control both where the label sits relative to its arc and how the text rotates:

- **`orientation = "tangent"`**: aligns text smoothly along the local arc tangent—the most compact choice for long accession strings on outer perimeters.
- **`orientation = "normal"`**: radiates text straight outward from the circle center, helpful when many short sequences sit densely around a ring.
- **`orientation = "horizontal"`**: keeps text upright everywhere (often paired with `side = "negative"` inside spacious arcs).

Compare all three orientations side by side on the exact same three sequences:

{{example:chord-seq-label-orient}}

Remember that `offset` is measured in **physical millimetres (`mm`)**. Always add `coord_chord(fit = "labels")` so panel limits expand automatically to fit outward-pointing labels without clipping. If your sequence already carries an exterior tick axis or quantitative track, increase `offset` slightly (for example, `offset = 7`–`15`) so the sequence name clears the outer ticks cleanly.

## Bind labels to a curated subset of genes without hiding geometry {#subset-binding}

A crowded genome often displays forty coding arrows where only ten key genes deserve printed names. **Never filter your gene table before passing it to `geom_gene()`** just to reduce label clutter—doing so silently erases real biological annotations and breaks lane geometry.

Instead, keep all rows in `geom_gene(..., id = "genes")`, assign each row a stable **`feature_id`**, and pass only the curated subset table (`key_labels`) into **`geom_gene_label(..., layer = "genes")`**:

{{example:chord-label-subset}}

Look closely at sequence **A**: the middle minus-strand gene (`g2`, `"hypothetical"`) stays completely intact on its inner lane, while only `recA` (`g1`), `dnaN` (`g3`), and `parA` (`g4`) receive exterior callouts linked unambiguously to their exact arrows through `feature_id`. Because `geom_gene_label()` binds directly to the final solved geometry of `layer = "genes"`, moving a gene to a different lane automatically carries its label anchor along with it.

## Switch from overlapping fixed labels to `label_layout_repel()` with elbow leaders {#repel-elbow}

When five adjacent genes sit tightly together along a short arc (`12–51 bp` below), fixed offsets predictably stack their names right on top of each other. Switching from `label_layout_fixed()` to **`label_layout_repel()`** activates `ggchord`'s physical-millimetre text solver:

- **`leader = "elbow"`** draws crisp right-angle bent leader lines from each gene arrow out to its repelled text box.
- **`arrangement = "local"`** keeps each label clustered near its own anchor instead of drifting halfway around the circle.
- **`orientation = "horizontal"`** keeps multi-word gene names effortlessly readable.
- **`fit = "wrap"`** with **`wrap = 14`** and **`max_lines = 2`** wraps long protein names neatly within a predictable column width.
- **`padding = 1.6`** enforces minimum millimetre clearance between neighbouring text boxes.

Compare colliding fixed labels (**left**) against clean repelled elbow callouts (**right**):

{{example:chord-label-repel-elbow}}

Because text measurement depends on the actual output device dimensions, always inspect repelled callouts at the physical width and height you plan to export (using `view_ggchord()` or `ggsave()`), and pair with `coord_chord(fit = "labels", clip = "off")`.

## Route leader lines cleanly across backbones on real phage genomes {#auto-linetype}

When exterior annotations reach across a coloured sequence backbone or tick rail, solid leader lines can momentarily blend into the ruler stroke. Setting **`segment_linetype = "auto"`** on `geom_gene_label()` tells the renderer to switch any leader segment automatically to a dashed line whenever it crosses its own backbone, restoring solid lines in open space.

Below, we apply `label_layout_repel(leader = "elbow")`, text wrapping, and `segment_linetype = "auto"` to real coding sequences from `MT108731.1` and `MT118296.1`:

{{example:chord-label-auto-linetype}}

## Choosing between `label_layout_fixed()` and `label_layout_repel()` {#label-reference}

Both placement policies share the same physical millimetre coordinate system and work identically on `geom_seq_label()`, `geom_gene_label()`, and `geom_feature_label()`. Use the table below to match each option to the density of your figure:

| Option | `label_layout_fixed()` | `label_layout_repel()` | Practical meaning |
| --- | --- | --- | --- |
| `offset` | Physical `mm` | Starting `mm` | Distance from backbone or feature lane edge to text anchor |
| `side` | `"positive"`, `"negative"`, `"auto"` | `"positive"`, `"negative"`, `"auto"` | Places labels outside or inside the chord circle |
| `orientation` | `"tangent"`, `"normal"`, `"horizontal"` | `"tangent"`, `"normal"`, `"horizontal"` | Controls text rotation along the curved arc |
| `arrangement` | — | `"local"`, `"radial"`, `"perimeter"` | Keeps labels near anchors or organizes around outer ring |
| `leader` | `"none"` (default), `"straight"` | `"straight"`, `"elbow"`, `"none"` | Draws connecting callout line from feature to shifted text |
| `segment_linetype` | Solid or custom linetype | `"auto"`, solid, dashed | Automatically dashes leader segments crossing their own backbone |
| `fit`, `wrap`, `max_lines` | — | `"wrap"`, integer chars, line cap | Breaks long product names cleanly into compact multi-line boxes |
| `padding` | — | Physical `mm` | Enforces minimum whitespace between neighbouring label boxes |

## Five habits for clean labels on publication chord rings {#label-habits}

1. **Keep geometry complete and subset only labels:** Passing a curated subset table to `geom_gene_label(data = key_genes, layer = "genes")` hides noisy hypothetical names while leaving every real CDS arrow visible on its exact strand lane.
2. **Use unique, stable `feature_id` keys:** When joining `geom_gene_label()` back to `geom_gene()`, build `feature_id` from stable genomic coordinates (`paste(seq_id, start, end, sep = "_")` or a GFF3 locus tag) so two genes sharing the same `"hypothetical protein"` product name never swap labels or trigger an ambiguity error.
3. **Orient long multi-word names horizontally:** Curved `"tangent"` text reads effortlessly for short accession numbers (`MT108731.1`) or 4-letter gene symbols (`recA`, `dnaN`), whereas multi-word product descriptions (`"tail assembly protein"`) stay far easier to scan with `orientation = "horizontal"` and `fit = "wrap"`.
4. **Match `offset` to neighbouring ticks and tracks:** Check every layer living on the same side of the backbone. If an outer tick ruler (`~4 mm`) and a gene lane (`~3 mm`) already sit on `side = "positive"`, start repelled labels at `offset = 10–14` so leader lines clear both elements cleanly without turning into cramped zigzags.
5. **Inspect at the final journal export size:** Because `label_layout_repel()` measures text width and height in physical millimetres on the active graphics device, a label set that fits spaciously at `240 × 180 mm` can tighten noticeably when shrunk to `140 × 110 mm`. Always review repelled callouts at final dimensions with `view_ggchord(width = ..., height = ..., units = "mm")` before saving via `ggsave()`.

## Comparing `arrangement` modes and multi-sequence perimeter balance {#arrangements}

Inside `label_layout_repel()`, **`arrangement`** shapes the macro-geometry of all repelled callouts across a sequence arc:

- **`"local"`** keeps every label near its own radial anchor with short elbow bends—ideal when only `5–15` curated genes are named across a spacious ring.
- **`"radial"`** fans dense neighbouring annotations gently outward in straight spokes so adjacent short ORFs never stagger sideways across each other.
- **`"perimeter"`** aligns repelled labels onto clean shared rings around the outer circle, giving poster-sized plasmid maps and four-genome comparative chords a crisp, balanced editorial silhouette.

### Pairing `text_side` with `hjust` on crowded genome starts

When two key genes sit side by side immediately beside a genome's start (`1 bp`) or end (`L`), automatic repulsion sometimes pushes both names into the same narrow gap. Splitting those rows explicitly into two `geom_gene_label()` calls sharing `layer = "genes"`—one with `hjust = 1` extending leftward and the other with `hjust = 0` extending rightward—gives you exact editorial control while keeping every leader line strictly anchored to its solved gene geometry.

## Diagnosing label crowding and binding errors {#label-troubleshooting}

- **Unresolved `layer` reference:** `geom_gene_label(..., layer = "genes")` expects a unique layer `id = "genes"` in the same plot. Missing or duplicated `id` values stop immediately with a clear error rather than guessing which gene layer owns the callouts.
- **Duplicate or missing `feature_id`:** Every label row must resolve to exactly one feature in the referenced layer. If a single gene appears on two repeated display windows (`A_copy1` and `A_copy2`), include `instance_id` alongside `feature_id` so each copy receives its own unambiguous anchor.
- **Outer labels clipped at the canvas edge:** Always finish labelled chord figures with `coord_chord(fit = "labels", clip = "off")`. If a single extraordinarily long protein name still widens the plot unevenly, lower `wrap` (for example from `22` to `14`) or set `max_lines = 2` so the ring stays generously centred.

Notice how cleanly every gene label stays readable at full horizontal orientation, wraps gracefully onto two lines when needed, and attaches unambiguously back to its exact arrow via an elbow leader—giving you the exact labelling toolkit used in the four-genome chord flagship.
