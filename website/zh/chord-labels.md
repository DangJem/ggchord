标签是否清晰可读，往往直接决定读者能否在两秒内看懂一张弦图，还是不得不眯着眼睛反复对照图例。在弯曲的圆环周围，标签排版最常遇到三道难题：如何让文字沿着弧线保持易读方向、如何在不删掉任何基因箭头的前提下只标注核心子集，以及如何在密集注释区把引线梳理干净而不撞字。

`ggchord` 通过专门的标签图层（`geom_seq_label()` 与 `geom_gene_label()` / `geom_feature_label()`）配合显式排版策略（**`label_layout_fixed()`** 与 **`label_layout_repel()`**）系统性解决了这三个问题。

## 控制序列名沿圆弧的排布方向 {#seq-labels}

几乎每张弦图都需要清晰的序列编号或染色体名称。在 `geom_seq_label()` 中传入 **`label_layout_fixed(orientation = ..., side = ..., offset = ...)`**，即可同时控制文字相对弧线的内外侧位置与旋转角度：

- **`orientation = "tangent"`**：文字沿圆弧切线平滑贴合，是外围长序列编号最省空间的排法。
- **`orientation = "normal"`**：文字沿法线从圆心向外放射，适合短序列数量众多、沿圆周紧凑排列的场景。
- **`orientation = "horizontal"`**：所有文字始终保持水平直立，常搭配 `side = "negative"` 放在宽敞弧段内侧。

在完全相同的三条序列上并排对比三种方向：

{{example:chord-seq-label-orient}}

切记 `offset` 的单位是**物理毫米（`mm`）**。请始终配合 `coord_chord(fit = "labels")`，让画布边界自动外扩以容纳朝外伸展的文字。如果序列外侧已经绘制了坐标轴刻度或定量轨带，适当加大 `offset`（例如 `offset = 7`–`15`）即可让序列名干脆越过外缘刻度。

## 只标注精选基因子集而不删减基因本体 {#subset-binding}

面对密集基因组，画面可能同时展示四十支编码箭头，而读者真正需要认出名字的往往只有十个核心基因。**切勿为了减少文字拥挤就在传入 `geom_gene()` 前直接删掉未标注的基因**——那样会悄无声息地篡改真实注释分布并破坏分道几何。

正确做法是：将**全部**记录保留在 `geom_gene(..., id = "genes")` 中，给每条记录赋予唯一的 **`feature_id`**，再仅把精选子集表（`key_labels`）传给 **`geom_gene_label(..., layer = "genes")`**。

{{example:chord-label-subset}}

仔细核对序列 **A**：中间那条反链基因（`g2`，`"hypothetical"`）完好保留在内侧轨道上，而外围引线只清晰标出 `recA`（`g1`）、`dnaN`（`g3`）与 `parA`（`g4`），并通过 `feature_id` 一一对应各自的箭头。由于 `geom_gene_label()` 直接绑定到 `layer = "genes"` 的最终解算几何，即使日后调整分道策略移动了箭头位置，标签锚点也会自动跟着走。

## 用 `label_layout_repel()` 与肘形引线消除重叠撞字 {#repel-elbow}

当五个邻近基因紧挨着挤在一段短弧（`12–51 bp`）上时，固定偏移几乎必然会让文字叠作一团。将 `label_layout_fixed()` 替换为 **`label_layout_repel()`** 即可启用 `ggchord` 的物理毫米避让求解器：

- **`leader = "elbow"`**：从每个基因箭头引出利落的直角折线，连向避让后的文字框。
- **`arrangement = "local"`**：将标签限制在各自锚点附近，避免文字漂移到圆环对侧。
- **`orientation = "horizontal"`**：让较长的多词基因名始终保持水平直立、一眼可读。
- **`fit = "wrap"`** 配合 **`wrap = 14`** 与 **`max_lines = 2`**：按可控列宽自动优雅换行。
- **`padding = 1.6`**：在相邻文字框之间强制保留最小毫米净距。

并排对照固定偏移撞字（**左**）与肘形引线自动避让（**右**）：

{{example:chord-label-repel-elbow}}

由于文字框尺寸依赖实际输出设备物理大小，微调密集避让标签时务必在目标导出尺寸下检查效果（使用 `view_ggchord()` 或 `ggsave()`），并搭配 `coord_chord(fit = "labels", clip = "off")`。

## 在真实噬菌体弦图上自动切换跨骨架引线线型 {#auto-linetype}

当外围注释引线需要跨越彩色骨架或刻度轨时，实线引线有时会短暂融进骨架笔画中。在 `geom_gene_label()` 上开启 **`segment_linetype = "auto"`** 后，渲染器会在引线跨越自身骨架时自动将其切换为虚线，离开骨架后恢复实线。

下面将 `label_layout_repel(leader = "elbow")`、自动换行与 `segment_linetype = "auto"` 联合应用于 `MT108731.1` 与 `MT118296.1` 的真实编码序列：

{{example:chord-label-auto-linetype}}

## `label_layout_fixed()` 与 `label_layout_repel()` 核心参数速查 {#label-reference}

两种排版策略共享同一套物理毫米坐标体系，并可直接用于 `geom_seq_label()`、`geom_gene_label()` 与 `geom_feature_label()`。按图中标签密度对照下表选型：

| 参数 | `label_layout_fixed()` | `label_layout_repel()` | 实际作用 |
| --- | --- | --- | --- |
| `offset` | 物理 `mm` | 起始 `mm` | 骨架或特征轨道边缘到文字锚点的物理距离 |
| `side` | `"positive"`、`"negative"`、`"auto"` | `"positive"`、`"negative"`、`"auto"` | 将标签排在圆弧外侧或内侧 |
| `orientation` | `"tangent"`、`"normal"`、`"horizontal"` | `"tangent"`、`"normal"`、`"horizontal"` | 控制文字相对弯曲弧线的旋转方向 |
| `arrangement` | — | `"local"`、`"radial"`、`"perimeter"` | 控制标签贴近各自锚点或沿外周统一排列 |
| `leader` | `"none"`（默认）、`"straight"` | `"straight"`、`"elbow"`、`"none"` | 决定从特征本体到避让文字框的引线形态 |
| `segment_linetype` | 实线或自定义线型 | `"auto"`、实线、虚线 | 引线跨越自身骨架时自动切换为虚线 |
| `fit`、`wrap`、`max_lines` | — | `"wrap"`、每行字符数、最大行数 | 将冗长蛋白描述整齐折为紧凑的多行文本框 |
| `padding` | — | 物理 `mm` | 强制相邻文字框之间保持最小留白净距 |

## 出版级圆环标签排版的五个习惯 {#label-habits}

1. **保持基因几何完整，只筛选标签表：** 把精简后的精选子集表传给 `geom_gene_label(data = key_genes, layer = "genes")`，既能隐藏冗余的假想蛋白文字，又能在轨道上完整保留每一支真实编码箭头。
2. **使用唯一且稳定的 `feature_id`：** 将 `geom_gene_label()` 绑定回 `geom_gene()` 时，请用稳定坐标（如 `paste(seq_id, start, end, sep = "_")`）或 GFF3 基因座编号构造 `feature_id`，避免两个同名为 `"hypothetical protein"` 的基因互相串标或触发歧义报错。
3. **长文本优先水平排布：** 弯曲的 `"tangent"` 切线方向非常适合短序列编号（`MT108731.1`）或四字母基因符号（`recA`、`dnaN`）；而多词功能描述（如 `"tail assembly protein"`）则更适合 `orientation = "horizontal"` 搭配 `fit = "wrap"`。
4. **让 `offset` 主动避开同侧刻度与轨带：** 若骨架外侧（`side = "positive"`）同时挂着坐标刻度（`~4 mm`）与基因轨（`~3 mm`），将避让标签起始偏移设在 `offset = 10–14`，引线就能舒展跨过两者而不挤成急折线。
5. **在最终导出尺寸下目视复核：** 由于 `label_layout_repel()` 按当前图形设备的物理毫米测量文字框，在 `240 × 180 mm` 上舒展的标签缩到 `140 × 110 mm` 后必然变紧。定稿前请务必用 `view_ggchord(width = ..., height = ..., units = "mm")` 在目标尺寸下预览，再调用 `ggsave()` 导出。

## 对比 `arrangement` 模式与多序列外围均衡排布 {#arrangements}

在 `label_layout_repel()` 中，**`arrangement`** 决定了整段弧上所有避让标签的宏观阵型：

- **`"local"`** 让每个标签尽量留在各自径向锚点附近，折线短促利落——最适合在宽敞圆环上精选标注 `5–15` 个核心基因。
- **`"radial"`** 将紧挨着的密集注释沿着放射线轻轻向外扇开，避免相邻短 ORF 的文字左右错位交错。
- **`"perimeter"`** 把避让后的标签对齐到外周规整的共享环带上，为海报级质粒图谱和多基因组综合弦图带来平衡舒展的期刊版面感。

### 在基因组起止端用 `text_side` 配合 `hjust` 手动分流

当两个核心基因紧贴序列起点（`1 bp`）或终点（`L`）并排出现时，自动避让有时会把两条文字一起推向同一个窄缝。把它们拆成两条同样指向 `layer = "genes"` 的 `geom_gene_label()`——一条设 `hjust = 1` 向左舒展，另一条设 `hjust = 0` 向右舒展——既能获得精准的版面控制力，又依然保持引线牢牢绑定各自基因的真实解算位置。

## 标签拥挤与绑定报错排查 {#label-troubleshooting}

- **找不到目标图层 `layer`：** `geom_gene_label(..., layer = "genes")` 依赖同一张图中唯一声明的 `id = "genes"`。缺失或重名 `id` 会直接报错，绝不会静默猜测挂接对象。
- **重复或缺失 `feature_id`：** 每条标签记录都必须唯一对应目标图层中的一条特征。若同一参考序列被拆成多份展示窗口（如 `A_copy1` 与 `A_copy2`），请同时提供 `instance_id` 与 `feature_id`，确保每份副本的箭头各自挂接无误。
- **外圈标签被画布边缘裁切：** 所有带外圈文字的弦图都应加上 `coord_chord(fit = "labels", clip = "off")`。若个别超长蛋白名把整幅图一侧拉偏，适当减小 `wrap`（例如从 `22` 调到 `14`）并限制 `max_lines = 2`，圆环立刻就能重新居中舒展。

可以看到，每个基因名称都保持水平易读，必要时整齐折为两行，并通过直角肘形引线精准指向对应的编码箭头——这正是四基因组弦图旗舰案例所依赖的完整标签排版工具箱。
