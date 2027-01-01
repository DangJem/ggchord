四个完整的噬菌体基因组在全长尺度上如何彼此对应？高一致性同源区块旁边又分布着哪些编码基因？这幅四基因组弦图旗舰案例将本章学过的核心技法融为一体——按序列混合定制半径与带符号曲率、平滑圆内连带、正负链分道基因箭头、双套隔离填色标度，以及水平肘形引线避让标签。

{{figure:case-chord}}

快速读懂整幅成图：沿圆周认出四条不同颜色的参考骨架（**MT108731.1**、**MT118296.1**、**OQ646790.1** 与 **OR222515.1**），任选一条黄色或绿色连带追踪至另一条骨架并核对千分位刻度数字，对照左侧竖直 **Identity (%)** 阶梯色条读取比对一致性，再对照底部 **Strand** 图例读取骨架旁的红蓝 CDS 箭头方向。

## 准备参考全长、筛选比对与稳定基因键 {#inputs}

脚本读取 `flagship_comparison_example$chord`，包含四条完整参考基因组、`12` 条实测局部比对（HSP）和 `20` 条编码序列（CDS）。每条入选 HSP 长度均不低于 `900 bp` 且一致性不低于 `75%`（每对序列至多取最长的三条），所有 CDS 保留原始生物链向。

尤为关键的一步是：代码用 `seq_id`、`start`、`end` 与 `strand` 生成确定性的 **`feature_id`**，并把过长的产物名按每行 19 个字符自动折行。即使两条不同 CDS 的注释文字完全相同，这个复合键也能确保每条引线标签精确锚定到自己的基因箭头上。

{{snippet:case-chord:inputs}}

## 绘制连带、混合几何骨架与双套隔离标度 {#layers}

图层严格按从底到顶的次序叠加：先画半透明连带（`avoid = "smooth"`、`alpha = 0.46`），再画彩色方向骨架箭头（`geom_seq_arrow()`），最后叠加按链向用 `position_offset()` 分列两侧的 CDS 箭头（`id = "genes"`）。

两套 `fill` 映射在同一画布上和平共存：连带层使用全局阶梯色标 `scale_fill_identity_pct()`，而 `scale_for(..., layers = "genes")` 把离散的红蓝链向填色严格限制在基因图层内。

在极坐标造型上，`coord_chord()` 为每条基因组赋予了不同的 **`radius`** 与带符号 **`curvature`**——将 `MT108731.1` 拉直并外移（`curvature = 0, radius = 1.08`），让 `MT118296.1` 收拢入内圈（`radius = 0.82, curvature = 1`），让 `OQ646790.1` 柔和内凹（`curvature = -0.65, radius = 1.18`），让 `OR222515.1` 轻度外凸（`curvature = 0.75, radius = 1.02`）——整体旋转至 `start_angle = -40` 并在弧间留出 `gap = 21.6°` 的宽松通道。

{{snippet:case-chord:drawing}}

## 排布切线序列名与无碰撞肘形 CDS 标签 {#labels}

`MT108731.1` 与 `OQ646790.1` 开头附近各有两条锚点紧邻的 CDS。脚本将它们拆分为 `text_side = "left"`（`hjust = 1`）和 `text_side = "right"`（`hjust = 0`），让两个长名称背向舒展，彻底避免在狭窄锚点旁互相挤压。

{{snippet:case-chord:labels}}

直接从准备表核对这四个选中锚点及其分配的文字延伸方向：

{{step:case-chord:anchors}}

所有基因标签层均通过 `layer = "genes"` 绑定到基因实体，启用 `leader = "elbow"` 与 `segment_linetype = "auto"`（引线跨越自身骨架时自动转为虚线），配合 `label_layout_repel(arrangement = "local", orientation = "horizontal", offset = 18, padding = 2.5)` 实现整洁避让；序列编号则沿骨架内侧切线排布（`side = "negative", offset = 17`），将整个外围空间完整让给 CDS 注释。

## 设计拆解：每项关键参数解决了什么问题 {#design-table}

一个优秀的旗舰案例之所以看起来从容舒展，往往不是因为堆砌了装饰，而是因为每个参数都精准解决了一个具体的可读性痛点。下表提炼了本例的核心设计决策，便于你直接迁移到自己的病毒或质粒数据集中：

| 视觉决策 | 关键参数 | 解决的具体问题 |
| --- | --- | --- |
| 按序列混合半径与带符号曲率 | `coord_chord()` 中的 `radius = c(...)`、`curvature = c(...)` | 将焦点基因组（`MT108731.1`）拉直，其余伙伴灵活收放，为圆内连带腾出舒适呼吸空间 |
| 充足的弧间角距 | `start_angle = -40`、`gap = 21.6` | 避免相邻基因组接缝处的首尾端点数字（`1` 与 `L`）互相碰擦 |
| 圆内平滑连带路径 | `avoid = "smooth"`、`alpha = 0.46` | 让重叠的黄绿色同源连带在交叉处依然可追踪两端归属 |
| 隔离双套 `fill` 标度 | `scale_fill_identity_pct()` + `scale_for(..., layers = "genes")` | 在同一张画布上共存连续一致性（%）与离散基因链向（`+` / `-`），零标度冲突 |
| 左右拆分的水平肘形引线 | `text_side = "left"` / `"right"` + `leader = "elbow"` | 防止序列起始端紧邻的两条 CDS 名称在同一狭窄扇区里相互挤压 |
| 感知骨架的自动线型 | `segment_linetype = "auto"` | 引线跨越自身彩色骨架时自动切换为虚线，不吞没骨架与刻度 |
| 内侧切线序列名 | `label_layout_fixed(side = "negative", orientation = "tangent", offset = 17)` | 让四条序列编号清晰可见，同时将整个外围空间完整留给 CDS 产物注释 |

## 将本旗舰案例迁移到你的自有基因组 {#adapt}

如果想用自己的 4–6 条病毒基因组或质粒复现同款构图，建议按以下三步平滑替换：

1. **只替换上游规范数据表：** 准备完整参考长度表（`seq_id`、`length`），用 `read_blast()` 或 `read_paf()` 读入归一化比对，并用 `read_gff3(feature_types = "CDS")` 读入编码注释。
2. **先用均匀圆环排顺顺序，再微调混合造型：** 先保持 `radius = 1`、`curvature = 1`，借助 `suggest_sequence_layout()` 确定最少交叉的顺序与方向；待主干连带理顺后，再按需把焦点基因组拉平（`curvature = 0`）或微调伙伴半径。
3. **在目标尺寸（`12 × 10 in` 或期刊栏宽）下复核外围引线：** 如果某条更长的产物名靠近邻近标签，只需把 `stringr::str_wrap(..., width = 16)` 略微收窄，或像第三步那样利用 `text_side` 显式指定左右延伸方向（`hjust = 1` / `hjust = 0`）。

## 完整可运行代码与成图 {#map}

在已安装 `ggchord v0.50.0-beta.3` 的新 R 会话中运行下方完整脚本。下图按 `12 × 10 in`、`144 dpi` 渲染输出。

{{example:case-chord}}
