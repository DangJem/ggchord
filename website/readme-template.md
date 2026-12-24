<!-- Generated from website/readme-template.md and website/readme-text.json. -->
<p align="center">
  <img src="man/figures/logo.png" alt="ggchord" width="280">
</p>

🌐 **{{language-switch}}** · [English](README.md) · [现代汉语](README-Hans.md)

# {{title}}

{{intro}}

> [!IMPORTANT]
> {{development-status}}

[{{quick-start}}](#quick-start) · [{{manual}}]({{tutorial-path}}) · [{{website}}](https://dangjem.github.io/ggchord/)

<a id="modules"></a>
## {{modules}}

| {{module}} | {{purpose}} | {{view}} |
| --- | --- | --- |
| [{{multi}}](#multi-sequence) | {{multi-purpose}} | `coord_chord()` · `coord_collinear()` · `coord_spokes()` · `coord_sankey()` |
| [{{circular}}](#circular-maps) | {{circular-purpose}} | `coord_circular()` |
| [{{dotplot}}](#alignment) | {{dotplot-purpose}} | `coord_dotplot()` |
| [{{grid}}](#sequence-grid) | {{grid-purpose}} | `coord_grid()` |
| [{{fusion}}](#composition) | {{fusion-purpose}} | `ggchord_fusion()` |

<a id="examples"></a>
## {{examples}}

<a id="multi-sequence"></a>
### {{multi}}

<table>
  <tr>
    <td width="50%"><strong>{{chord-title}}</strong><br><a href="man/figures/readme/showcasechord.png"><img src="man/figures/readme/showcasechord.png" alt="{{chord-alt}}" width="460"></a><br>{{chord-caption}}</td>
    <td width="50%"><strong>{{linear-title}}</strong><br><a href="man/figures/readme/showcasecollinear.png"><img src="man/figures/readme/showcasecollinear.png" alt="{{linear-alt}}" width="460"></a><br>{{linear-caption}}</td>
  </tr>
</table>

<table>
  <tr>
    <td width="50%"><strong>{{radial-title}}</strong><br><a href="man/figures/readme/flagradial.png"><img src="man/figures/readme/flagradial.png" alt="{{radial-alt}}" width="460"></a><br>{{radial-caption}}</td>
    <td width="50%"><strong>{{sankey-title}}</strong><br><a href="man/figures/readme/flagsankey.png"><img src="man/figures/readme/flagsankey.png" alt="{{sankey-alt}}" width="460"></a><br>{{sankey-caption}}</td>
  </tr>
</table>

<a id="circular-maps"></a>
### {{circular}}

<table>
  <tr>
    <td width="50%"><strong>{{circular-single-title}}</strong><br><a href="man/figures/readme/completeduet.png"><img src="man/figures/readme/completeduet.png" alt="{{circular-alt}}" width="460"></a><br>{{circular-caption}}</td>
    <td width="50%"><strong>{{circular-rings-title}}</strong><br><a href="man/figures/readme/flagrings.png"><img src="man/figures/readme/flagrings.png" alt="{{circular-rings-alt}}" width="460"></a><br>{{circular-rings-caption}}</td>
  </tr>
</table>

<a id="alignment"></a>
### {{dotplot}}

<a href="man/figures/readme/flagdotplot.png"><img src="man/figures/readme/flagdotplot.png" alt="{{dotplot-alt}}" width="520"></a>

{{dotplot-caption}}

<a id="sequence-grid"></a>
### {{grid}}

<a href="man/figures/readme/flaggrid.png"><img src="man/figures/readme/flaggrid.png" alt="{{grid-alt}}" width="560"></a>

{{grid-caption}}

<a id="composition"></a>
### {{fusion}}

<a href="man/figures/readme/flagfusion.png"><img src="man/figures/readme/flagfusion.png" alt="{{fusion-alt}}" width="560"></a>

{{fusion-caption}}

[{{source-inputs}}](examples/) · [{{plot-source}}](tools/make-readme-plots.R) · [{{source-figures}}](data-raw/) · [{{source-attribution}}](website/ASSET-SOURCES.md)

<a id="get-started"></a>
## {{get-started}}

<a id="installation"></a>
### {{installation}}

{{install-development}}

```r
install.packages("remotes")
remotes::install_local(".", dependencies = NA, upgrade = "never", build = FALSE)
```

{{install-local}}

<a id="quick-start"></a>
### {{quick-start}}

{{quick-intro}}

```r
{{first-plot-code}}
```

<a href="man/figures/readme/readme-first-plot.png"><img src="man/figures/readme/readme-first-plot.png" alt="{{quick-alt}}" width="540"></a>

{{quick-note}}

<a id="output"></a>
### {{output}}

{{output-intro}}

```r
view_ggchord(comparison, width = 7, height = 5, units = "in")
library(ggplot2)
ggsave("ggchord.png", comparison, width = 7, height = 5, units = "in", dpi = 144)
```

<a id="design-inspiration"></a>
{{design-references}}

[{{issues}}](https://github.com/DangJem/ggchord/issues) · [MIT {{license}}](LICENSE.md)
