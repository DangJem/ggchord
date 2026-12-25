真实基因组中，开放阅读框重叠、反义转录本以及密集标记在同一坐标段内比比皆是。`ggchord` 不会为了防重叠去挪动碱基坐标（那样会扭曲基因组位置），而是在**垂直于骨架的毫米方向**上错开图形本体，并将标签显式绑定到父特征图层。

## 用 `position_*()` 分离重叠特征 {#lanes}

所有特征图层（`geom_gene()`、`geom_feature()`、`geom_primer()`、`geom_site()`）均支持 `position` 策略，在保持 `start..end` 坐标丝毫不差的前提下以毫米为单位排布图形：

| 位置策略函数 | 适用场景 | 关键控制参数 / 美学 |
| --- | --- | --- |
| `position_lanes()` | 在骨架一侧自动将重叠区间排入互不碰撞的轨道 | 可选 `lane` 或 `priority` 参数 |
| `position_lanes_strand()` | 将 `+` 链特征置于正侧、`-` 链特征置于负侧 | `strand` 美学 |
| `position_lanes_group(by = ..., levels = ...)` | 按类别分层堆叠（如 CDS 与 tRNA 分开） | `by` 列或公式 |
| `position_lanes_manual(lane = ...)` | 按一基道号手动指定轨道（允许保留空道） | `lane` 列或公式 |
| `position_offset(offset = ...)` | 将整个图层、指定序列或逐单元行按带符号毫米值偏移 | 标量、命名向量或 `offset` 列/公式 |
| `position_follow(layer = "...")` | 跟随某个已排布具名图层的最终道位 | 匹配的 `feature_id` |

## 用 `id`、`layer` 与 `feature_id` 精确绑定标签 {#label-binding}

标签图层（`geom_gene_label()`、`geom_feature_label()`、`geom_primer_label()`、`geom_cuts_label()`）会锚定到父图形的**最终落位**——自动跟随分道偏移与环形弯曲。为了确保绑定清晰无歧义：

1. 给父几何图层起一个简短的显式标识，例如 **`id = "genes"`**（全图仅有一个兼容图层时 `layer = auto_layer()` 会自动找到它；一旦叠加多层特征，显式配对 `id` 与 `layer` 可杜绝歧义）。
2. 只标注部分特征或跨层匹配时，提供唯一的 **`feature_id`** 列，确保每个标签精准绑定到对应箭头。
3. 按需选用 **`label_repel()`**（自动避让并带引线）或 **`label_fixed()`**（固定偏移与朝向，适合稀疏图或精细手工排版）。

{{example:fundamentals-lanes-labels}}

可以看到，`dnaA` 与 `dnaN`（均为 `+` 链并在 `210–290` 重叠）在骨架上方自动分占两道，`recF` 与 `gyrA`（`-` 链）自动移至骨架下方，而 `geom_gene_label()` 通过 `layer = "genes"` 自动跟随了每一支箭头的最终位置。

## 统一的侧向词汇与灵活参数语法 {#sides-and-flex}

跨所有坐标系，`side` 都遵循同一套规范方向（`"positive"` / `"negative"`），并提供直观的几何别名：

| 规范侧向 | 水平 `coord_collinear()` | 环形 `coord_chord()` / `coord_circular()` | 竖直 `coord_collinear(axis = "y")` |
| --- | --- | --- | --- |
| `"positive"` | `"above"` / `"top"` | `"outside"` | `"right"` |
| `"negative"` | `"below"` / `"bottom"` | `"inside"` | `"left"` |

许多物理尺寸参数（如 `offset`、`thickness`、`width`、`radius`、`gap`）都属于**灵活参数**：你可以传入单个标量（`offset = 4`）、按 `seq_id` 命名的向量（`offset = c(A = 4, B = -2)`），或在分链特征层中按生物链命名（`offset = c("+" = 3, "-" = -3)`）。

> **数据与操作延伸阅读：** 参见[特征排布与标签绑定](annotations.md)、[用 `shape_spec()` 定制特征形状](feature-shapes.md)以及[灵活参数规则](parameters.md)。

下一节：在[定量轨带、局部标度作用域与物理尺寸导出](fundamentals-tracks-scales.md)中学习如何叠加定量轨带、用 `scale_for()` 隔离多图层标度，并按真实物理尺寸预览与保存图形。
