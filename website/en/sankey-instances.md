Every sequence inside a mirrored `coord_sankey()` layout occupies **two distinct display slots**—one on the query bank and one on the subject bank. Without explicit instance targeting, every gene arrow, SNP marker, or sequence label you add appears automatically on **both** columns, quickly doubling ink and crowding the inner corridor. Mapping **`instance_id`** using the canonical prefixes **`"left:<seq_id>"`** and **`"right:<seq_id>"`** unlocks surgical per-bank annotation control across both vertical (`axis = "y"`) and horizontal (`axis = "x"`) Sankey views.

## Place annotations selectively on one bank with `"left:"` and `"right:"` {#instances}

Below, stranded gene arrows sit **exclusively on the query bank** (`"left:A"`, `"left:B"`), while clean sequence names appear **exclusively on the subject bank** (`"right:A"`, `"right:B"`):

{{example:sankey-instance-filter}}

Verify three canonical rules illustrated directly by this minimal example:

1. **Always construct `"left:<seq_id>"` and `"right:<seq_id>"` explicitly:** Never rely on row index alone. Binding `instance_id` inside `aes()` directs `geom_gene()` solely to the left column and `geom_seq_label()` solely to the right column.
2. **Prefixes remain identical under `axis = "x"`:** Even when rotating a Sankey diagram horizontally into top (query) and bottom (subject) banks, `"left:"` still addresses the query bank (top) and `"right:"` still addresses the subject bank (bottom).
3. **Display copies never inflate biological counts:** Showing **A** and **B** twice visually does not duplicate source features or alignment counts—each `instance_id` simply declares *where* a source record renders.

## Push mirrored gene arrows outward onto opposite flanks {#both-banks}

Sometimes you genuinely want CDS annotations on **both** columns—for example, in the four-genome flagship figure (`case-sankey.R`) where readers inspect gene identity right beside both ribbon exit and landing edges. The secret to keeping the central corridor spotless is **mirroring the offset sign per bank**: push left-bank arrows outward left (`position_offset(-2.6)`) and push right-bank arrows outward right (`position_offset(2.6)`):

{{example:sankey-both-banks-genes}}

Notice how cleanly `scale_for(scale_fill_strand(name = "Strand"), layers = c("left_g", "right_g"))` binds **both** independent gene layers (`id = "left_g"` and `id = "right_g"`) to a single shared `Strand` legend! Instead of producing duplicate legends or colliding fill scales, passing a character vector of layer IDs to `scale_for()` unifies matching semantics cleanly while keeping unrelated layers (`hits`, tracks) untouched.

## Assign asymmetric query vs. subject annotation roles {#asymmetric}

Mirrored banks shine brightest when **query and subject play different scientific roles**—for instance, comparing newly sequenced candidate SNPs on a query isolate (`"left:A"`) directly against curated reference coding sequences on a target genome (`"right:B"`):

{{example:sankey-asymmetric-roles}}

Look how clearly every layer communicates its exact biological provenance without text clutter:

- **Query-only SNPs (`q_sites`):** Passing `instance_id = "left:A"` pins the three diamond markers strictly onto the query flank (`side = "negative"`), highlighting polymorphic sites along the outgoing interval (`A 20–52`).
- **Subject-only CDS (`s_genes`):** Passing `instance_id = "right:B"` renders the plus-strand gene arrow solely beside the target bank (`position_offset(2.8)`), revealing immediately which target coding frame absorbs the incoming alignment (`B 15–47`).
- **Clean directional flow (`tip = "to"`):** Pointed ribbon tips confirm at a glance that query polymorphisms map *onto* the subject gene rather than vice versa.

## Quick reference table for Sankey instance targeting {#instance-table}

| Scenario | Recommended `instance_id` setup | Flank placement (`axis = "y"`) |
| --- | --- | --- |
| Clean query genes, subject names only | `left:<seq_id>` for genes, `right:<seq_id>` for labels | Genes left (`offset < 0`), names right |
| Symmetric CDS on both mirrored columns | Two layers: `left_g` (`left:`) and `right_g` (`right:`) | Outward on both sides; share legend via `scale_for(..., layers = c("left_g", "right_g"))` |
| Asymmetric query-vs-subject evidence | `geom_site` on `left:`, `geom_gene` on `right:` | Keeps outer flanks uncluttered by irrelevant tracks |
| Full flagship labels on both flanks | Duplicate `genes` table with `left:`/`right:` + `geom_gene_label()` | `side = "negative", hjust = 1` on left; `side = "positive", hjust = 0` on right |

## Understanding how `instance_id` behaves with `layer_id` and `feature_id` {#three-ids}

In `ggchord`, three separate identifier layers prevent silent collisions across complex multi-bank plots:

1. **`layer_id` (`id = "left_g"`, `id = "right_g"`):** Identifies the **plot layer** so `scale_for()` and `geom_gene_label(layer = ...)` target the exact intended geom.
2. **`feature_id` (inside `aes()`):** Identifies the **biological record** (e.g., `paste(seq_id, start, end, strand, sep = "/")`) so curated labels attach to the exact arrow regardless of sorting.
3. **`instance_id` (inside `aes()`):** Identifies the **display copy** (`"left:A"` vs. `"right:A"`) so a single biological gene can carry separate label placements on the left and right outer flanks!

## Troubleshooting duplicated, missing, or mis-aligned bank annotations {#instances-troubleshoot}

- **Every annotation renders on both sides unexpectedly:** Verify `instance_id` is mapped inside `aes()` (not omitted!) and holds exact `"left:<seq_id>"` or `"right:<seq_id>"` strings.
- **No annotations appear at all after switching to `axis = "x"`:** Replace any guessed `"top:"`/`"bottom:"` prefixes with the canonical **`"left:"`** (top query bank) and **`"right:"`** (bottom subject bank).
- **Duplicate `Strand` legends appear when drawing `left_g` and `right_g`:** Combine both IDs into one `scale_for(scale_fill_strand(...), layers = c("left_g", "right_g"))` call so they share one unified legend.
- **Left and right labels collide into the central ribbon corridor:** Check offset signs on vertical `axis = "y"` plots: left-bank outward offsets use **`side = "negative"` (`hjust = 1`)**, whereas right-bank outward offsets use **`side = "positive"` (`hjust = 0`)**.

## Keeping `left:` / `right:` filters tidy in real R pipelines {#instance-pipelines}

Instead of duplicating entire annotation tables by hand inside Excel or scattering hard-coded string vectors throughout your script, derive per-bank tables cleanly with `dplyr::mutate(instance_id = paste(column, seq_id, sep = ":"))` inside a tiny `lapply(c("left", "right"), ...)` helper (exactly as demonstrated in `case-sankey.R`). That single pattern scales gracefully from `2` toy sequences up to `8` genomes, guarantees zero typos in `"left:<seq_id>"` prefixes, and lets you swap `side` and `hjust` automatically via `if (column == "left")`.

## What happens when you mix unlabelled and instance-filtered layers {#mixed-instance-layers}

One subtle rule trips up newcomers: **omitting `instance_id` on `geom_seq_arrow()` or `geom_gene()` renders that layer on *both* mirrored banks automatically**, whereas **supplying `instance_id` restricts rendering strictly to the named bank(s)**. Mixing both styles inside one plot is completely valid and actually idiomatic: draw `geom_seq_arrow()` globally so both query and subject columns show full backbones, then filter `geom_site()` to `"left:<seq_id>"` and `geom_gene_label()` to outward-aligned `"left:"` / `"right:"` layers! Remember also that if you attach a `scale_for()` fill scale to both `left_g` and `right_g`, passing `layers = c("left_g", "right_g")` keeps one unified legend without duplication.

## Auditing mirrored instance coverage before publication {#instance-audit}

Before exporting a multi-bank Sankey manuscript figure, run two quick checks: inspect `unique(df$instance_id)` for every filtered table to confirm exact `left:`/`right:` spelling matches `seqs$seq_id` (including version suffixes such as `.1`!), and call `measure_ggchord_layout()` + `map_ggchord_position()` (covered in `3.5.11`) to verify that every biological position maps onto its expected bank coordinate on the target PDF canvas.

## Real-world biological examples where asymmetric banks shine {#asymmetric-use-cases}

Think beyond simple phage-to-phage comparisons whenever choosing `coord_sankey()` with instance filtering: **mapping CRISPR spacers (`left:`) onto protospacer targets inside invading phages (`right:`)**, **connecting primer binding sites (`left:`) onto amplicon templates (`right:`)**, **showing plasmid conjugation transfer origins (`left:`) landing in recipient chromosomes (`right:`)**, or **pairing GWAS tag SNPs (`left:`) with candidate downstream genes (`right:`)**. Separating query evidence onto the left flank and subject context onto the right flank lets readers follow causal or experimental direction without reading a single redundant label!

## Avoiding common `scale_for()` mistakes when splitting `left_g` and `right_g` {#split-scale-pitfalls}

Whenever splitting coding sequences into two separate layers—`geom_gene(id = "left_g", data = left_genes)` and `geom_gene(id = "right_g", data = right_genes)`—remember two easy-to-miss rules:

1. **Both layers must use matching `fill` semantics to share one legend:** Passing `scale_for(scale_fill_strand(name = "Strand"), layers = c("left_g", "right_g"))` merges their discrete palettes into a single crisp `Strand` legend. If instead you accidentally map `strand` on the left and gene `type` on the right, isolate them into two *separate* `scale_for()` calls so legends stay scientifically accurate!
2. **Never leave an orphan `id` in `layers = ...`:** If you rename `id = "left_g"` to `"query_genes"` later, update both `scale_for()` and any `geom_gene_label(layer = ...)` reference immediately—otherwise `ggchord` stops explicitly to protect you from silent dangling bindings.

## Keeping mirrored bank roles self-evident without heavy text headers {#subtle-bank-cues}

On publication figures where space above the two columns is tight, avoid slapping giant bold `"QUERY"` and `"SUBJECT"` banners across the title area when your figure already communicates direction clearly through **pointed `tip = "to"` ribbons**, **left-bank mutation markers (`geom_site()`)**, and **right-bank reference gene arrows (`geom_gene()`)**. Clean visual hierarchy combined with one concise caption sentence (`"Left: query isolates; right: reference genomes."`) communicates mirrored roles with understated editorial polish.

When documenting a mirrored script for collaborators, include a one-line comment beside `instance_id = paste(column, seq_id, sep = ":")` clarifying that `"left:"` always maps to the query bank and `"right:"` always maps to the subject bank across both `axis = "y"` and `axis = "x"`.

This single convention keeps every Sankey script readable across projects and prevents subtle annotation reversals whenever rotating plots for publication.
