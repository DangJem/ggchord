Colour is the fastest channel for scanning a dense alignment—allowing human eyes to spot hydrophobic cores, acidic patches, purine transitions, or base-pairing changes from across the room before reading a single letter. **`scale_fill_residue()`**, **`scale_colour_residue()`**, and **`pal_residue()`** ship tuned scientific palettes for both nucleic acids and proteins.

## Compare DNA/RNA built-in palettes {#dna-palettes}

Verified directly against `R/scale-residue.R`, nucleotide palettes include `"default"`, **`"nucleotide"`** (green `A`, blue `C`, gold `G`, red `T`), **`"base_pairing"`** (grouping `A–T` vs. `G–C` Watson–Crick pairs cleanly!), and **`"purine_pyrimidine"`** (grouping purines `A/G` vs. pyrimidines `C/T` to expose transitions versus transversions!). Compare all three directly on the same DNA block (note how ambiguous `N` falls cleanly to muted grey `#B8C1C5` and gaps remain crisp white):

{{example:grid-dna-palettes}}

Pick `"base_pairing"` whenever highlighting GC-rich promoters or thermal stability, and pick `"purine_pyrimidine"` whenever studying substitution biases (transitions keep colour; transversions flip colour!).

## Compare protein amino-acid palettes honestly {#aa-palettes}

Protein alphabets (`alphabet = "AA"`) support `"default"`, **`"chemistry"`**, **`"chemistry2"`**, **`"clustalx_static"`**, and **`"taylor"`**. Inspect all `19` standard residues shown side by side below—paying close attention to **text contrast**!

{{example:grid-aa-palettes}}

Notice a real visual insight revealed directly by rendering `grid-aa-palettes.png`: under **`"chemistry"`**, hydrophobic residues (`P, A, V, I, L, M, F, W`) use very dark charcoal (`#221E22`), which lowers readability beneath dark black letters—making `"chemistry"` shine best on **`geom_logo()`** (coloured glyphs on white!) or **`representation = "text"`**, whereas **`"clustalx_static"`** and **`"taylor"`** give far brighter, higher-contrast tile backgrounds for `"tile_text"` grids!

## Supplying custom named hex vectors via `values = ...` {#custom-palettes}

Every journal house style differs: sometimes bold saturated `"taylor"` tiles feel too neon beside muted pathway diagrams. Pass a **named hex vector** directly into `scale_fill_residue("AA", values = my_pal)` (the exact technique powering the soft pastel biochemical palette in `case-grid.R`!) so dark charcoal glyphs pop cleanly with relaxed publication restraint.

## Splitting tiles and text explicitly with `geom_residue_tile()` and `geom_residue_text()` {#split-layers}

`geom_grid()` is a convenient all-in-one wrapper combining residue tile backgrounds and centered letters. Whenever you want independent styling—for example, fading background tiles to `alpha = 0.45` while keeping bold black letters at `alpha = 1.0`, or placing a translucent highlight ribbon right *between* the coloured tile and the letter glyph—compose **`geom_residue_tile()`** and **`geom_residue_text()`** separately in the exact drawing order you need!

## Reusing exact hex palettes outside ggplot via `pal_residue()` {#pal-helper}

Need the exact same `"clustalx_static"` hex code inside a companion boxplot, legend table, or custom HTML report? Call `pal_residue(alphabet = "AA", palette = "clustalx_static")` directly to pull the authoritative named vector—ensuring colours match verbatim across every table and figure in your manuscript.

## Checking colourblind safety across nucleic-acid and protein schemes {#cb-grid}

Standard textbook `"nucleotide"` puts green `A` against red `T`, which can blur together for readers with red-green colour deficiency—yet keeping `representation = "tile_text"` prints bold unique letters inside every cell so identity never depends *solely* on hue! For wide `"tile"`-only overview plots (`> 100` columns without letters), consider a custom colourblind-safe Okabe–Ito palette via `values = ...` so every base remains unambiguous in both colour vision and grayscale print.

## Troubleshooting `scale_fill_residue()` and `scale_colour_residue()` {#pal-troubleshoot}

- **Dark letters unreadable on dark hydrophobic tiles:** Swap `palette = "chemistry"` for `"clustalx_static"` or a pastel custom `values = ...` vector when using `representation = "tile_text"`.
- **All residues render grey (`#B8C1C5`):** Check `alphabet = "DNA"` vs. `"AA"` matches your sequence type, and verify uppercase letters.
- **Redundant colour legend eats horizontal width:** Pass `guide = "none"` inside `scale_fill_residue()` when every tile prints its letter explicitly.
- **Palette ignored when using `representation = "text"`:** Pair `"text"` mode with `scale_colour_residue()` rather than `scale_fill_residue()`.

## Documenting custom palettes clearly for reproducible reprints {#doc-custom-pal}

Whenever adopting a custom pastel palette (or switching to `"purine_pyrimidine"` or `"base_pairing"` instead of standard `"nucleotide"`), briefly name the chemical grouping right inside the figure caption—for instance, *“coloured by purine (A/G) vs. pyrimidine (C/T)”*—so readers unfamiliar with the scheme grasp every colour block instantaneously.

## Pairing `na.value` thoughtfully for ambiguous symbols and stop codons {#na-value-tips}

By default, `scale_fill_residue()` sets `na.value = "#B8C1C5"`—a calm slate grey that clearly distinguishes ambiguous codes (`N`, `X`, `B`, `Z`) from both true canonical residues (vivid colours) and alignment gaps (`-`, crisp white). Avoid setting `na.value = "white"`, which would visually disguise unsequenced `N` stretches as evolutionary deletions!

## Combining `geom_residue_tile()` alpha with `geom_feature()` overlays {#alpha-tiles}

On a crowded `40`-column alignment carrying three motif boxes and a staggered cut marker, lowering tile opacity slightly via `geom_residue_tile(alpha = 0.55)` followed by `geom_residue_text()` lets foreground annotation lines pop effortlessly off the page while keeping every biochemical residue group subtly recognizable underneath.

## Matching biochemical palette choices to the biological question {#pal-question}

Resist picking a palette purely because it looks colourful! Choose **`"nucleotide"`** when teaching basic sequence reading (`A/C/G/T`); choose **`"base_pairing"`** when comparing GC-rich motifs, CpG islands, or thermal stability; choose **`"purine_pyrimidine"`** when exposing transition-vs-transversion substitution bias across closely related viruses; and choose **`"clustalx_static"`** or **`"taylor"`** when scanning conserved hydrophobic cores, acidic clefts, and positively charged pockets in protein alignments.

## Why `"chemistry"` shines in `geom_logo()` even though tiles look dark {#chem-logo-tip}

In `grid-aa-palettes.png`, notice immediately how dark charcoal hydrophobic cells (`P, A, V, I, L, M, F, W`) under `"chemistry"` reduce contrast against black tile text—yet flip the background to pure white inside `geom_logo()` or `geom_grid(representation = "text")` and those exact dark hydrophobic letters become **razor-sharp ink**! Pairing `"clustalx_static"` on tiles with `"chemistry"` on white-background text or logos plays straight to each scheme's optical strength.

## Building soft pastel protein palettes for high-impact journal figures {#pastel-pal}

When assembling a complex multi-panel figure containing pathway arrows, bar charts, and a `60`-column alignment grid, ultra-saturated primary colours make the alignment scream louder than every companion panel. Lighten each biochemical group's saturation slightly (just like the custom hex vector in `case-grid.R`) while keeping clear luminance contrast beneath dark `#1F2428` glyphs—your whole page suddenly feels calm, cohesive, and effortlessly printable.

## Keeping `scale_fill_residue()` isolated via `scale_for()` {#grid-fill-iso}

Because `geom_grid()` maps `fill` to residue identity while a top `geom_track_col()` conservation bar may also map `fill` to continuous `%` conservation (`grid-stats-bars.R`), adding a global `scale_fill_signal()` without scoping immediately overwrites the residue colours! Always wrap track fill scales inside **`scale_for(scale_fill_signal(...), tracks = "cons")`** so both discrete residue chemistry and continuous conservation ramps coexist cleanly on one plot.

## Layering `geom_residue_tile()` and `geom_residue_text()` for custom emphasis {#custom-emphasis}

Splitting `geom_grid()` into explicit `geom_residue_tile()` + `geom_residue_text()` gives you full graphic-design precision: highlight catalytic columns at full opacity (`alpha = 1`) while muting flanking non-conserved columns to `alpha = 0.28`, draw crisp border outlines *underneath* letters so strokes never clip ascenders, or swap letter colour to crisp white selectively on dark background tiles.

## Checking grayscale photocopies for residue-grid clarity {#grayscale-grid}

Even when journals publish vibrant PDFs online, readers routinely print manuscripts in black and white. For `"tile_text"` grids, bold high-contrast letters protect readability automatically; for text-free `"tile"` overviews, verify that your `purine_pyrimidine` or custom `values` scheme carries distinct luminance steps rather than relying exclusively on equal-brightness red vs. green hues.

## Previewing palettes directly with `pal_residue()` {#preview-pal}

Before rerendering a massive `80`-column alignment just to see whether `"taylor"` or `"clustalx_static"` fits your manuscript style better, pull the raw hex vector with `pal_residue(alphabet = "AA", palette = "taylor")` and inspect it cleanly in one second. Checking colour balance up front saves iteration time and lets you verify accessibility directly against surrounding pathway figures.

## Matching `guide = "legend"` selectively for `"tile"`-only overviews {#tile-legend-when}

On standard `"tile_text"` grids where bold letters appear inside every square, passing `guide = "none"` keeps the layout crisp and spacious. Switch back to **`guide = "legend"`** whenever using `representation = "tile"` (no letters printed!), because colour becomes the sole visual carrier telling readers which base or biochemical group occupies each column.

## Why dark outlines around cells should stay subtle (`grey35` or thinner) {#cell-border-ink}

Heavy solid black tile borders compete fiercely with dark letters inside small alignment squares. `ggchord`'s muted grid framing keeps individual columns clearly separated while letting amino-acid chemistry and letter silhouettes lead the viewer's eye cleanly across conserved motifs.

## Keeping legend keys clean for custom `values` vectors {#custom-key-order}

Whenever you show a legend for a custom biochemical palette (rather than hiding it via `guide = "none"`), arrange group levels logically from charged polar through neutral to hydrophobic so readers scan chemical categories without jumping back and forth.

## Checking palette exports in grayscale proofs {#pal-gray-proof}

Printing one grayscale draft reveals immediately whether two neighbouring functional classes flatten into identical grey.
