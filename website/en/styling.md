Real comparative plots routinely encode two unrelated variables with `fill` at the same time — for instance, ribbon **percent identity** (continuous or binned) and gene **biological strand** (discrete). `scale_for()` lets each named layer keep its own independent fill scale and legend.

## Decide what colour encodes {#categories}

Use fixed parameters outside `aes()` for decorative consistency, and mapped aesthetics inside `aes()` whenever colour represents data (see [Layer grammar](layer-grammar.md#scales) and [Legends and keys](legends.md#participation)).

## Give ribbons and genes separate fill scales {#styles}

Give the ribbon layer `id = "matches"` and bind `scale_fill_identity_pct()` directly to it:

{{step:chord-scoped-colours:ribbons}}

Now add a gene layer with `id = "coding"` and bind `scale_fill_strand()` to `"coding"`. Both layers use `fill`, yet the figure displays two clean, non-interfering keys — a stepped identity bar for ribbons and discrete strand keys for genes.

{{example:chord-scoped-colours}}

Next, explore multi-track and multi-panel scale scoping in [Track and visual scale scope](scale-scope.md), or browse all built-in palettes and themes in [Themes and palettes](themes-palettes.md).
