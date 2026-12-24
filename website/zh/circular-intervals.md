在闭合的质粒圆环上，有两种结构情况需要格外留心：一是跨越坐标原点（`L -> 1`）的特征，二是启动子、终止子、复制起点与编码区等多样注释共享有限的环内空间。

## 追踪跨越碱基 1 的分段注释 {#origin}

[pETDuet-1 图谱](plasmid-duet.md)中有一段 T7 启动子位于 `5,404–5,420 bp` 与 `1–2 bp`。不要人为改写坐标，而是将两段写入同一特征行的 **`segments`** 列表列，明确告知 `ggchord` 这两段在碱基 1 处相连。如果草率取最小和最大坐标（`1..5420`）绘成单一区间，就会把 19 bp 的启动子错画成绕满整条质粒。

先检查这条启动子记录的两段坐标——第一段止于 `5,420`，第二段紧接着从 `1` 开始：

{{step:circular-split-origin:pieces}}

运行完整绘图，观察这一单个特征如何平滑跨越 12 点钟原点：

{{example:circular-split-origin}}

## 圆图上的特征形状与优先级分道 {#directions}

环形质粒图常同时借助形状与颜色区分不同功能元件：

- **有向区间**（CDS、启动子、复制起点）常用 `shape = "arrow_block"` 或 `shape = shape_spec("arrow_flush", head_length = 1.6)`，箭头会沿圆弧自然贴合弯曲。
- **短调控标记**（RBS、操纵基因、起始密码子）可用 `shape = "block"` 或中点符号（`shape = "diamond"`、`"circle"`）保持辨识度。
- **优先级分道**：使用 `position = position_lanes(side = "inside", order = "priority")` 并映射 `aes(position_priority = end - start + 1)`，即可让长基因稳居贴近骨架的外侧轨道、短重叠元件整齐向内排布——这正是[pUC19 质粒图谱](case-circular.md)采用的做法。

> **数据与操作延伸阅读：** 参见[用 `shape_spec()` 定制特征形状](feature-shapes.md)与[特征排布与标签绑定](annotations.md)。

下一节：在[引物位点与酶切边界](circular-cuts.md)中直接检索限制性酶切位点并在圆环上绘制引物与切口。
