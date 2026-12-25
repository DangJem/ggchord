水平行最适合宽幅双栏图，但遇到窄高单栏期刊排版、多操纵子标志基因对齐，以及出版级标尺定制时，就需要动用 `coord_collinear()` 的三项进阶工具：**竖直分栏（`axis = "y"`）**、**同源标志基因 `anchor` 对齐**，以及**共享坐标轴、物理比例尺与 `5'`/`3'` 末端极性标注**。

## 用 `axis = "y"` 切换为竖直分栏 {#vertical}

传入 **`coord_collinear(axis = "y", align = "center")`** 会将整张图旋转 90°，让序列并排立作竖直列，而连带、正负链轨道、刻度、标签与定量轨带的所有语法规则完全不变。给 `geom_link_ribbon()` 加上 **`curvature = 0.25`** 可让跨列连带优雅弧过中间列，配合 `annotation_seq_end_line()` 与 `annotation_seq_end_label()` 即可在 `start` 与 `end` 两端标出 `5'` 与 `3'` 极性：

{{example:collinear-vertical-anchor}}

当你有 `2–4` 条基因密度极高的序列、又想在窄高版面的左右两侧为蛋白功能名、GC 曲线或辅助统计留出充裕横向宽度时，竖直分栏尤为好用。

## 用 `anchor` 将不等长位点对齐到同源标志基因 {#anchor-alignment}

常规的 `align = "start"`、`"center"` 与 `"end"` 只能对齐外缘或中点。但在比较不同菌株的操纵子或基因簇时，两侧长度往往参差不齐，你真正希望的是让某个保守标志基因（如 `recA`）在所有行上排成**一条笔直清晰的竖直基准线**。

向 **`coord_collinear(anchor = ...)`** 传入包含 `seq_id` 与 `pos` 两列的数据框：每一行都会水平平移，使其锚点碱基严丝合缝落在同一竖线上，同时各自保留真实的 `1..L` 刻度数字：

{{example:collinear-anchor-demo}}

沿画面中央垂直追踪赤陶色的 `Anchor (recA)` 箭头：尽管三条位点全长不同（`1000`、`850`、`1200 bp`）、上游侧翼长短各异，`Locus_A`（`pos = 280`）、`Locus_B`（`pos = 520`）与 `Locus_C`（`pos = 780`）依然精准对齐在同一条竖线上。除了数据框，也可以直接传入命名数值向量（如 `anchor = c(Locus_A = 280, Locus_B = 520, Locus_C = 780)`）。

## 用单一共享标尺与物理比例尺减少视觉噪音 {#shared-ruler}

当所有行共享完全相同的起点（`align = "start"`）、正向方向与真实比例缩放——且**没有**逐行 `anchor` 平移——在每一行上方重复画出几乎一样的 `1..1000` 刻度往往徒增杂乱。改用 **`guide_seq_axis(placement = "shared")`** 即可只保留一根干净的全局标尺，再配上 **`annotation_seq_scalebar()`** 方便读者在画面任何角落对照物理跨度：

{{example:collinear-shared-ruler}}

`ggchord` 在此处严格守护科学诚实性：如果你试图把 `placement = "shared"` 与逐行 `anchor` 平移、翻转行（`orientation = -1`）或等宽模式（`length_mode = "equal"`）混用，`ggchord` 会直接拒绝绘制误导性的共享标尺，提示你保留逐行局部坐标轴。

同时再次强调一条底线：**绝不要为了装饰而在未截断的完整 `1..1000` 序列上硬画 `geom_seq_break()`**。真实的断口标记仅属于由 `layout_sequences(windows = ...)` 产生的显示窗口（将在下一节详述）。

## 清晰标注 `5'`/`3'` 极性与末端封口线 {#end-annotations}

当线性序列代表酶切片段、寡核苷酸、PCR 扩增子或有向组装重叠群时，显式的末端封口线与极性标签能让人一眼读出链方向——尤其当其中某一行被翻设为 `orientation = -1` 时：

{{example:collinear-end-annotations}}

- **`annotation_seq_end_line(ends = "both", length = 4.5)`** 在每条分子的 `start` 与 `end` 两端画出垂直封口短线（也可用 `ends = "start"` 或 `"end"` 仅标一端）。
- **`annotation_seq_end_label(ends = "both", labels = c(start = "5'", end = "3'"))`** 会自动跟随每行的展示方向——核对图中 `Fragment_B`（`orientation = -1`）：它的 `5'` 标签自动移到了**右端**，而 `3'` 标签移到了**左端**！
- **`annotation_seq_ends()`** 则把垂直封口线与极性标签合并为一次便捷调用（下一章 `3.3.5` 双链配对视图会频繁用到它）。

## `align`、`anchor`、共享轴与比例尺选型表 {#alignment-table}

| 绘图目标 | 推荐配置 | 是否允许共享坐标轴 |
| --- | --- | :---: |
| 比较同向、均从 `1 bp` 起的完整基因组 | `align = "start"`，`length_mode = "proportional"` | 允许（`placement = "shared"`） |
| 居中对比不等长的对称基因盒 | `align = "center"` | 否（保留逐行局部刻度） |
| 对齐保守 3′ 末端 | `align = "end"` | 否（保留逐行局部刻度） |
| 对齐内部保守标志基因（`recA`、`oriC`） | `anchor = data.frame(seq_id = ..., pos = ...)` | 否（`ggchord` 阻止误导性共享轴） |
| 包含任意反向翻转行（`orientation = -1`） | 保留逐行局部刻度 + `annotation_seq_end_label()` | 否（各行方向不一致） |
| 提供直观物理长度参照（`200 bp`、`10 kb`） | `annotation_seq_scalebar(length = ..., location = ...)` | 凡比例缩放一致时均适用 |

## 将 `anchor`、反向翻转与同源连带协同组合 {#anchor-with-flip}

在真实的基因簇比较中，保守标志基因（如 `recA` 或整合酶）常常在两条菌株中位于**正链**、在第三条菌株中位于**反链**。当你同时使用 **`layout_sequences(orientation = c(Locus_C = -1))`** 与 **`coord_collinear(anchor = ...)`** 时，`ggchord` 会直接在**原始源坐标**（`1..L`）下解析锚点：翻转 `Locus_C` 后，它的两侧翼基因会与 `Locus_A`、`Locus_B` 保持统一转录走向，而 `recA` 中心碱基依然严丝合缝锁在同一条竖直基准线上！

按以下四步整理围绕保守锚点的操纵子图谱最不容易出错：

1. **始终按未翻转的真实源坐标记录锚点**（例如直接取 `read_gff3()` 中该基因的中点 `(start + end) / 2`）。
2. **用命名的 `orientation = -1` 翻转反链基因簇。**
3. **保留逐行局部坐标轴**（默认的 `placement = "local"`），让读者核查每条菌株真实的 `1..L` 编号，绝不用会误导人的共享标尺。
4. **在留白角落补上 `annotation_seq_scalebar()`**（如 `"bottomright"`），方便读者跨所有对齐行瞬间估算侧翼基因间距。

## 竖直分栏（`axis = "y"`）的标签、刻度与图例精修 {#vertical-polish}

切换为 `coord_collinear(axis = "y")` 后，横向宽度（含并排标签与 `geom_seq_label()`）成为最紧俏的资源。以下三项调整能让竖版单栏图显得舒展大气：

- **使用 `legend.position = "bottom"`**：将横向 **Identity (%)** 色条与 **Strand** 图例放到竖直列下方，避免挤压各列之间的连带通道。
- **为跨列连带配 `curvature = 0.25`–`0.35` 与虚线轮廓**：让跨越中间列的连接优雅向外拱起，不遮盖中间列的编码箭头。
- **让 `anchor = "start"` 序列名成为清晰的列标题**：开启 `fit = "labels"` 后，各条序列编号稳稳落在每列顶部，读者一眼就像阅读对照表格一样定位每条基因组。

## 排查对齐、共享标尺与比例尺的常见冲突 {#alignment-errors}

在定稿包含 `anchor`、`axis = "y"` 或 `placement = "shared"` 的共线性图之前，先检查以下四类极易诱发报错或误读的边界情况：

- **共享标尺被系统拦截：** 只要各行存在起点平移（`anchor`）、反向翻转（`orientation = -1`）、非左端对齐（`"center"` / `"end"`）或等宽缩放（`length_mode = "equal"`），`guide_seq_axis(placement = "shared")` 都会主动拒绝绘制。遇到这些情况请坦然保留逐行局部刻度（`placement = "local"`）——这道拦截正是为了防止读者把错位的坐标读成同一绝对基准。
- **锚点坐标超出分子全长 `1..L`：** 务必核查 `anchor` 表中每条记录的 `pos` 都严格落在对应序列的真实全长之内。更换新版组装后如果沿用了旧基因坐标，系统会第一时间报错拦截。
- **比例尺过长或被刻度挤占：** 在 `1,000 bp` 窗口上请选用简洁的整数 `annotation_seq_scalebar(length = 200)` 而不要设成 `length = 800`，并将 `location` 移至留白最充裕的角落（`"bottomright"` 或 `"bottomleft"`）。
- **`5'`/`3'` 极性标签与 `geom_seq_label()` 碰擦：** 当同一行同时挂有 `annotation_seq_ends()` 末端端标与左侧行名时，可将左侧 `geom_seq_label(anchor = "start")` 再往外推（如 `offset_along = -7`），或干脆把行名居中置于骨架正上方（`anchor = "center", side = "positive"`）。

## `annotation_seq_scalebar()` 摆位实用技巧 {#scalebar-tips}

`annotation_seq_scalebar()` 支持标准四角位置（`"bottomleft"`、`"bottomright"`、`"topleft"`、`"topright"`），直接接收真实序列单位数值（如 `length = 200` 表示 `200 bp`，`length = 10000` 表示 `10,000 bp`），并可通过 `label = "200 bp"` 或 `label = "10 kb"` 自定义文字。建议选用最长行宽度的 **15%–25%** 左右的整洁整数长度，并在导出目标尺寸下确认比例尺不会压到图例下方。在跨越 kb 或 Mb 尺度的比较图中，务必在 `label` 内明确写出单位（如 `"10 kb"`、`"1 Mb"`），防止读者在对照补充图时混淆尺度量级；若需要把两幅不同缩放比例的图并排摆放，建议各自挂上独立比例尺并在图注注明物理缩放比不同。

## 辨析 `anchor` 锚点对齐与显示窗口的适用边界 {#anchor-vs-windows}

`anchor` 对齐与显示窗口都能大幅提升操纵子比较的可读性，但它们各自适合解决的问题并不相同：

- **需要完整展示侧翼差异时选 `coord_collinear(anchor = ...)`：** 例如你想直观呈现某菌株在 `recA` 上游插入了一整段移动元件，而其他菌株侧翼依然短小紧凑。该方法会完整保留所有侧翼碱基，只把同源核心基因钉死在同一竖直参考线上。
- **侧翼过长会压扁核心基因盒时选 `layout_sequences(windows = ...)`：** 当两侧无关染色体长达数十 kb、全长绘出后核心基因簇只剩几毫米宽时，先通过窗口裁剪掉远端侧翼才能让注释清晰舒展。

二者也能强强联手：先用 `windows` 为每条基因组截取 `±15 kb` 的宽松焦点窗，再用 `anchor` 把中央标志基因锁在同一条竖线上。这样既最大化了操纵子细节的排版分辨率，又让每行刻度依然忠实保留原始 `1..L` 全基因组编号。
