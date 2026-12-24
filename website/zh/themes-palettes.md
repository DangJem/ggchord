当排版层级、画布底色与色彩语义在全图各面板间保持统一时，基因组图形的信息传达效率最高。`ggchord` 提供五套面向不同出版场景的完整 `ggplot2` 主题，以及专为序列、生物链向、特征类型、质粒元件、同源相似度百分比、定量信号与核酸/氨基酸残基设计的科学色板（`pal_*()`）及对应标度（`scale_*()`）。

## 五套内建主题横向对比 {#themes}

每一套主题都只调节画布底纸、网格线、坐标轴字号与图例间距，绝不改动任何生物学坐标：

- **`theme_ggchord()`** — 适合日常探索与分析报告的均衡默认主题。
- **`theme_ggchord_minimal()`** — 极简清爽的浅色无修饰样式。
- **`theme_ggchord_publication()`** — 面向期刊主图与多面板 Fusion 版面的清晰出版层级。
- **`theme_ggchord_plasmid()`** — 专为高密度环状质粒图调优的纯净无边框画布。
- **`theme_ggchord_dark()`** — 适合学术幻灯片与深色看板的高对比度深色背景。

{{example:themes-gallery}}

## 内建科学色板与角色标度视觉图鉴 {#palettes}

无需为每个图层手工挑选十六进制色值：直接选用与当前生物学变量匹配的色板函数（`pal_*()`）或 `ggplot2` 标度（`scale_fill_*()`、`scale_colour_*()`），亦可通过 **`scales_ggchord()`** 一次性查阅全部默认角色标度映射。

{{example:palettes-atlas}}

| 生物学变量 | 色板辅助函数 | 对应 ggplot2 标度 |
| --- | --- | --- |
| 通用离散分类 | `pal_ggchord()` | `scale_fill_ggchord()`、`scale_colour_ggchord()` |
| 参考序列 | `pal_sequence()` | `scale_fill_sequence()`、`scale_colour_sequence()` |
| 生物链向（`+`、`-`、`.`） | `pal_strand()` | `scale_fill_strand()`、`scale_colour_strand()` |
| 基因组特征类型 | `pal_feature_type()` | `scale_fill_feature_type()`、`scale_colour_feature_type()` |
| 精选质粒元件 | `pal_plasmid()` | `scale_fill_plasmid()`、`scale_colour_plasmid()` |
| 成对相似度（%） | `pal_identity_pct_continuous()`、`pal_identity_pct_binned()` | `scale_fill_identity_pct()`、`scale_colour_identity_pct()` |
| 定量信号 | `pal_signal()` | `scale_fill_signal()`、`scale_colour_signal()` |
| DNA / RNA / 氨基酸残基 | `pal_residue()` | `scale_fill_residue()`、`scale_colour_residue()` |

> **相关指南：** 在多图层与多轨带间优雅隔离多个填充/颜色标度见[轨带与视觉标度作用域](scale-scope.md)，控制图例参与与图例键形状见[图例与导览](legends.md)。
