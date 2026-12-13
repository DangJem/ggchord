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
| [{{multi}}](#multi-sequence) | {{multi-purpose}} | Chord · Collinear · Spokes · Sankey |
| [{{circular}}](#single-sequence) | {{circular-purpose}} | Circular |
| [{{dotplot}}](#alignment) | {{dotplot-purpose}} | Dotplot |
| [{{fusion}}](#composition) | {{fusion-purpose}} | Fusion |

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

<a id="single-sequence"></a>
### {{circular}}

<a href="man/figures/readme/completeduet.png"><img src="man/figures/readme/completeduet.png" alt="{{circular-alt}}" width="460"></a>

{{circular-caption}}

<a id="alignment"></a>
### {{dotplot}}

<a href="man/figures/readme/flagdotplot.png"><img src="man/figures/readme/flagdotplot.png" alt="{{dotplot-alt}}" width="460"></a>

{{dotplot-caption}}

<a id="composition"></a>
### {{fusion}}

<a href="man/figures/readme/flagfusion.png"><img src="man/figures/readme/flagfusion.png" alt="{{fusion-alt}}" width="460"></a>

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

[{{issues}}](https://github.com/DangJem/ggchord/issues) · [MIT {{license}}](inst/licenses/LICENSE.md)
