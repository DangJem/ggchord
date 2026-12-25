当四条完整噬菌体基因组各自镜像出现两次——左列作为**查询端**，右列作为**目标端**——让 10 条保留比对流带清爽地自左向右流过走廊，同时把 16 条完整 CDS 功能描述妥帖安放在两翼外侧时，整张比较图会有多清晰？本旗舰案例使用 `coord_sankey()` 呈现 `flagship_comparison_example$sankey`（承接自[共线性旗舰案例](case-collinear.md)的 7 条相邻行 HSP 与 3 条跨行 HSP）。

{{figure:case-sankey}}

**快速读图路线：** 先从左侧查询列选中一条登录号（`MT108731.1`、`MT118296.1`、`OQ646790.1`、`OR222515.1`），顺着一条流带平缓穿过 `145 mm` 宽的中央走廊，在右侧目标列读取落地刻度。两侧同色骨架代表同一分子的两份镜像副本；流带填充色独立编码核苷酸一致性（`Identity (%)`）；朝外展开的基因标签让走廊始终干净留白。

## 1. 读取共享数据并区分相邻行与跨行连接 {#inputs}

脚本载入 `flagship_comparison_example$sankey`，为全部 16 条编码序列构建稳定 `feature_id` 键（`seq_id/start/end/strand`），并分别保留 `adjacent_links` 与 `cross_links` 两张子表，使它们共享同一套一致性色标的同时采用不同的透明度与边框权重。

{{snippet:case-sankey:inputs}}

查看进入两个流带图层的精确记录行数：

{{step:case-sankey:routes-count}}

## 2. 绘制双层流带、骨架与独立作用域 CDS 配色 {#drawing}

两个流带图层均严格自左向右流向目标列，并开启 `avoid = "smooth"` 在基因箭头旁雕出平滑避让领口。把 `adjacent_links`（`alpha = 0.50`）与 `cross_links`（`alpha = 0.33`、柔和 `#547568` 细边框）分层绘制，即可在不改动任何源端点的前提下清晰分辨重叠流带。`geom_gene(id = "genes")` 则借 `scale_for(..., layers = "genes")` 独占离散 `Strand` 调色板，与 `scale_fill_identity_pct()` 毫无冲突。

{{snippet:case-sankey:drawing}}

## 3. 将外翼标签精准绑定至对应镜像副本 {#layers}

由于每个 CDS 都会在镜像双列上各出现一次，标签循环会显式拼出 **`instance_id`**（`"left:<seq_id>"` 与 `"right:<seq_id>"`）。左列基因描述向左外展（`side = "negative", hjust = 1`），右列基因描述向右外展（`side = "positive", hjust = 0`），并自动折行（`fit = "wrap", wrap = 22, max_lines = 3`），把 `145 mm` 中央走廊完完整整留给流带。

{{snippet:case-sankey:labels}}

## 4. 设计取舍与按自身数据改写指南 {#adapt}

| 设计要素 | `case-sankey.R` 实现方式 | 为何有效及如何改写 |
| --- | --- | --- |
| 宽幅中央走廊 | `coord_sankey(column_gap = 145, fit = "labels", clip = "off")` | 在 `12 × 16 in` 画布上清晰舒展 10 条交叉流带；`8 in` 常规图建议减至 `45–60 mm` |
| 镜像双翼标签 | `instance_id = paste(column, seq_id, sep = ":")` | 配合 `side = "negative"` / `"positive"` 让 `left:` 与 `right:` 文本始终背离走廊 |
| 自动折行描述 | `label_repel(fit = "wrap", wrap = 22, max_lines = 3)` | 无需手工计算 XY 偏移即可在 `3.25 pt` 等效字号下排布完整酶名 |
| 底部共享色条 | `guide_coloursteps(direction = "horizontal", even.steps = FALSE)` | 在 `Strand` 与 `Sequence` 下方呈现清晰的 `50/80/90/95/100` 非均匀一致性分档 |

## 完整可运行脚本 {#map}

在干净的 R 会话中使用 `ggchord` v0.50.0-beta.2 即可复现本页顶部 `12 × 16 in`、`144 dpi` 的完整成图。

{{example:case-sankey}}
