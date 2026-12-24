统一的字体层级、克制的画布留白与符合学科直觉的配色，能让多面板论文图在缩小到期刊栏宽后依然清晰。`ggchord` 内置五套完整 `ggplot2` 主题，以及专为序列、链向、特征类型、质粒元件、相似度百分比、定量信号与核酸/氨基酸残基设计的调色板（`pal_*()`）和配套标度（`scale_*()`）。

## 对照五套内置主题 {#themes}

每套主题只调整画布底色、网格线、坐标轴字号与图例排布，绝不改动任何生物学几何：

- **`theme_ggchord()`**——适合日常探索与报告的均衡默认主题；
- **`theme_ggchord_minimal()`**——极简留白风格；
- **`theme_ggchord_publication()`**——面向论文插图与 Fusion 组合版的出版级排版；
- **`theme_ggchord_plasmid()`**——专为密集质粒圆图调校的无边框画布；
- **`theme_ggchord_dark()`**——适合演示文稿与屏幕看板的高对比暗色主题。

{{example:themes-gallery}}

## 内置科学调色板与角色标度 {#palettes}

按变量语义直接选用对应调色板（`pal_*()`）或配套 `ggplot2` 标度（`scale_fill_*()`、`scale_colour_*()`），也可用 **`scales_ggchord()`** 一次性查看所有默认角色映射。

{{example:palettes-atlas}}

| 生物学变量 | 调色板助手 | 配套 ggplot2 标度 |
| --- | --- | --- |
| 通用离散类别 | `pal_ggchord()` | `scale_fill_ggchord()`、`scale_colour_ggchord()` |
| 参考序列 | `pal_sequence()` | `scale_fill_sequence()`、`scale_colour_sequence()` |
| 生物学链向（`+`、`-`、`.`） | `pal_strand()` | `scale_fill_strand()`、`scale_colour_strand()` |
| 基因组特征类型 | `pal_feature_type()` | `scale_fill_feature_type()`、`scale_colour_feature_type()` |
| 精选质粒元件 | `pal_plasmid()` | `scale_fill_plasmid()`、`scale_colour_plasmid()` |
| 成对相似度（%） | `pal_identity_pct_continuous()`、`pal_identity_pct_binned()` | `scale_fill_identity_pct()`、`scale_colour_identity_pct()` |
| 定量信号 | `pal_signal()` | `scale_fill_signal()`、`scale_colour_signal()` |
| DNA / RNA / AA 残基 | `pal_residue()` | `scale_fill_residue()`、`scale_colour_residue()` |

> **相关章节**：单图多标度隔离见[标度作用域](scale-scope.md)，图例参与与图例键形状见[图例与图例键](legends.md)。
