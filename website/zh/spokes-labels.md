一张辐条图是否真正好用，取决于读者能否在两秒钟内毫不费力地认清每条序列名和关键基因，而不必沿着错乱的引线费力追踪，更不必对着被裁掉一半的边缘猜测登录号。由于放射状辐条朝 `360°` 各个方向延伸，**序列标签锚点（`anchor = "end"`、`"center"`、`"start"`）**以及**基于子集与折线引线的基因标注（`geom_gene_label()` + `leader = "elbow"`）**在行为上与水平 `coord_collinear()` 大不相同。掌握这两层标注机制，就能把凌乱的探索性星图打磨成发表级精品。

## 对比辐条序列名的三种锚点：`"end"`、`"center"` 与 `"start"` {#anchors}

登录号该停在放射标尺的什么位置？**`geom_seq_label()`** 沿着每根展示辐条提供了三个显式锚点——**`"end"`**（`pos = L`）、**`"center"`**（`pos = L / 2`）和 **`"start"`**（`pos = 1`）。下面在同一组三辐星图上并排对照三者的落位效果：

{{example:spokes-seq-label-anchors}}

根据图面密度和方向配置选择最合适的锚点：

- **`anchor = "end"`（左图）：** 辐条图最经典的默认选择。将 **Alpha**、**Beta**、**Gamma** 推至箭头尖端之外（`offset_along = 6 mm`），可把中心轮毂与同源扇区完全让给连带和基因。使用 `anchor = "end"` 时务必搭配 `coord_spokes(fit = "labels", clip = "off")`，让外延标签自动撑开画布留白而绝不被边框切掉。
- **`anchor = "center"`（中图）：** 让每个标签停靠在辐条中段侧翼（`side = "positive", offset = 5 mm`）。当**外侧挂着定量轨带（`layout_track()`）或受限于紧凑画幅**，或者图里同时混排了正向（`1`）与反向（`-1`）辐条时，`"center"` 最为稳妥——不管箭头朝外还是朝内，所有名字都齐整地贴合在各自标尺的中段。
- **`anchor = "start"`（右图）：** 把序列名收拢在中心轮毂内侧（`offset_along = -5 mm`）。当 `inner_radius` 较宽（`>= 0.30`）且中心没有密集连带时，这种向心排版能显著缩小整图外径，非常适合挤进多面板论文大图；但如果轮毂偏小（`inner_radius <= 0.15`），`"start"` 标签很容易挤撞在一起。

这里再次呼应 `3.4.2` 强调过的锚点细节：**`anchor = "end"` 跟随的是*展示后*的 `pos = L` 末端，而非永远停在最外圈！** 当某条辐条设了 `layout_sequences(orientation = -1)` 时，它的 `pos = L` 箭头指向中心轮毂，`anchor = "end"` 也就跟着缩到了中心附近。混排方向时，只需对翻转辐条改用 `anchor = "start"`，或者整层改用 `anchor = "center"` 配侧向偏置即可保持对称。

## 用 `feature_id` 与折线引线仅标注精选关键基因 {#subset-elbow}

真实的噬菌体和质粒基因组往往带有 `20–80` 个编码序列，其中一半注释只是毫无信息量的 `"hypothetical protein"`。如果给每个箭头都强行贴上文字标签，结果必然是一团叠在一起的方框，反而淹没了读者真正关心的重组酶、复制起始蛋白或耐药基因。更专业的做法是：让 **`geom_gene(id = "genes")`** 完整画出**所有**基因以保留上下文背景，同时把标签表单独筛选为精选子集（`key_labels <- genes[genes$name != "hypothetical", ]`），再通过稳定键 **`feature_id`** 让 **`geom_gene_label(layer = "genes")`** 精确绑定到 `key_labels`：

{{example:spokes-label-subset-elbow}}

观察三个截然不同的罗盘方向（12 点、4 点与 8 点）上每个标签的落位表现：

1. **完整基因组上下文丝毫未删：** **A**、**B**、**C** 上的全部五条 CDS 箭头都如实绘制，包括两条未加文字的 `"hypothetical"` 负链基因。筛选 `key_labels` 隐藏的仅仅是冗余*文字*，绝不删改任何真实基因。
2. **折线引线把归属关系交代得一清二楚：** `leader = "elbow"` 从每个水平基因名（**`recA`**、**`dnaN`**、**`parA`**）画出利落的直角折线，精准连回对应箭头的中点，哪怕在紧凑操纵子里也不会指错对象。
3. **保持水平排字消除歪头疲劳：** 在 `label_layout_repel(arrangement = "local", orientation = "horizontal", side = "positive", offset = 8, padding = 1.8)` 中，锁定 `orientation = "horizontal"` 让读者绕着整圈 `360°` 都能自然从左向右阅读，而 `arrangement = "local"` 则约束每个名字只在自己所属辐条附近微调避让，绝不会乱飘到对面扇区去。

## 自动避让 `label_layout_repel()` 与手工精排 `label_layout_fixed()` 的取舍 {#repel-vs-fixed}

两套标签布局引擎恰好覆盖从日常探索到封面定稿的全部工作阶段：

| 布局策略 | 最适用场景 | 优势 | 取舍 |
| --- | --- | --- | --- |
| `label_layout_repel(arrangement = "local", ...)` | 日常分析与 `5–30` 个精选基因 | 无需手工算坐标，自动响应画布尺寸变化 | 约 `120°` 扇区极拥挤时重导不同尺寸可能出现微移 |
| `label_layout_fixed(orientation = ..., offset = ..., offset_along = ...)` | 正式发表旗舰图（如 `case-radial`） | 毫米级精准可复现，稳稳落入连带间空隙 | 改动 `start_angle`、`order` 或尺寸后须复核偏移 |

复制 `label_layout_fixed()` 写法时还要留意一处参数词汇差异：在 `geom_seq_label()`、`geom_gene_label()` 与 `geom_seq_group_label()` 的 `label_layout_fixed()` 中，`label_layout = label_layout_fixed(side = ...)` 期待的是 **`side = "positive"`** 或 **`"negative"`**，而外层的 `geom_seq_group_label(side = ...)` 才接受 `"outside"`、`"auto"` 等空间别名。把内部统一写为 `"positive"`/`"negative"` 能避免校验报错。

## 让外圈标签在所有导出宽高比下都稳稳留白 {#margins}

很多读者在宽大的 RStudio 预览窗里调好了一张漂亮的辐条图，等到用 `ggsave(..., width = 6, height = 6)` 保存方形 PDF 时，却发现 3 点钟位置的 `MT108731.1` 被齐刷刷切掉了一半。养成下面三个习惯，即可在 PNG、PDF 与 SVG 下通吃：

1. **始终以 `coord_spokes(fit = "labels", clip = "off")` 收尾：** `fit = "labels"` 会依据真实渲染出的文本框尺寸来预留外边距，而不仅仅是骨架端点；`clip = "off"` 则兜底确保装饰性外伸元素与宽箭头不会被面板边界生硬削平。
2. **用 `start_angle` 为长登录号借用四角对角空间：** 四辐星图在默认 `start_angle = 0` 下会把两条长序列名恰好摆到 3 点和 9 点钟位置，横向占宽达到极大值。将它旋到 `start_angle = -45`（正是 `case-radial` 旗舰案例的做法），四条辐条立刻指向四个 `45°` 对角线方向，水平长文本便能舒舒服服地收进方形画布的四个空角里！
3. **控制合理的 `offset_along` 避免把主图挤小：** 把末端标签推离箭头 `25–30 mm` 会急剧拉大整图外径，反而让中心主体星图被同比缩小。把 `offset_along` 保持在 `6–14 mm` 的克制区间，既足够避开箭头与末尾刻度（如 `64,323`），又能让辐条主体饱满醒目。

## 裁切、错位与重叠标签快速排查 {#labels-troubleshoot}

- **左右两侧长登录号被画布切掉半截：** 确认 `coord_spokes()` 中设置了 `fit = "labels", clip = "off"`，并留足 `ggsave()` 导出宽度以容纳 3 点与 9 点方向外伸的水平文本。
- **筛选标签表后基因名贴到了错误的箭头上：** 确认 `geom_gene()` 与 `geom_gene_label()` 都在 `aes()` 里映射了 **`feature_id`**，并且 `geom_gene_label()` 的 `layer = "genes"` 与 `geom_gene(id = "genes")` 严格匹配。
- **序列末端标签碰上了终点刻度值（如 `64,323`）：** 将 `offset_along` 从 `6` 适当调高至 `12–16 mm`，或把刻度移至辐条另一侧 / 改为 `"parallel"`。
- **下半圈的标签倒立或斜得难以阅读：** 将选项改为 `label_layout = label_layout_repel(orientation = "horizontal")` 或 `label_layout_fixed(orientation = "horizontal")`，保持全部文字正立易读；仅在个别垂直辐条确需紧凑省宽时再局部采用切向/法向文字（可参考 `case-radial.R`）。
- **某条辐条设了 `anchor = "end"` 却跑到中心轮毂里去了：** 检查该辐条是否带有 `orientation = -1`。为翻转辐条改用 `anchor = "start"`，或整层切回 `anchor = "center"` 并配以法向 `offset`。

## 为什么折行长基因名比缩小字号更可读 {#wrapping}

面对 `"DNA polymerase III subunit alpha"` 这样的长基因产物描述，新手常把字号猛降到 `2.0 pt` 硬塞进扇区里——结果印刷出来根本看不清。四基因组旗舰脚本 `case-radial.R` 给出了更优雅的解法：保留舒适的 `size = 3.4`，先用 `strwrap(x, width = 19)` 将长名称折成两至三行紧凑短句，再依据辐条位于圆心左侧还是右侧动态设置 `hjust = as.integer(xy[i, 1] < 0)`（左半圆右对齐向外舒展，右半圆左对齐向外舒展）。这样既让每个折行标签框像气泡一样稳稳贴近辐条外侧，又保证所有文字在打印尺寸下清晰锐利。

## 按角度换算 `(right, up)` 毫米偏移的思路 {#offset-math}

当你需要像封面图那样使用 `label_layout_fixed()` 手工精调标签位置时，直接在草稿纸上估算屏幕“向右 `dx`、向上 `dy` 毫米”比空想旋转坐标系直观得多。若某根辐条位于极角 `a`（弧度），则将其投影到辐条局部框架只需两行标准正交分解：顺轴分量 `along = dx * cos(a) + dy * sin(a)`，法向分量 `offset = -dx * sin(a) + dy * cos(a)`。这样无论辐条指向 12 点、4 点还是斜对角，你都能把任意人类直观的 `(dx, dy)` 偏移精准翻译进 `label_layout_fixed(offset_along = along, offset = abs(offset), side = ...)`，跨所有导出画布尺寸零漂移复现。

此外，当同一张图需要在屏幕 `PNG` 预览与矢量 `PDF`/`SVG` 投稿文件之间来回切换时，**把折线引线 `leader = "elbow"` 与细腻的 `segment_linewidth = 0.23` 搭配使用**，能够保证所有指引线在任意放大倍率下都与基因描边层次分明，既清晰指认目标箭头，又绝不遮挡尖头轮廓。
