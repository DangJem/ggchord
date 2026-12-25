序列之间的成对关系分为两种截然不同的形式：**区间连接**记录两端各自的起止位置（绘成宽度严格对应真实 bp/aa 跨度的连带），**点连接**则在每侧只记录单个位置（绘成曲线或连线）。请严格依据实际观测证据选择对应的几何层。

## 用连带保留两端真实跨度 {#intervals}

每条区间连接记录第一端的 `seq_id`、`start`、`end` 与第二端的 `seq_id2`、`start2`、`end2`。坐标采用一基闭区间（`20..40` 跨 21 个碱基，`70..75` 跨 6 个碱基）。

下面 `geom_link_ribbon()` 在 A（`100 bp`）与 B（`80 bp`）之间绘制两条匹配：一条 21 bp（`A 20–40` ↔ `B 30–50`）与一条 6 bp（`A 70–75` ↔ `B 10–15`）。可以看到，连带两端的宽度严格由各自区间决定，两条连带的交叉直接揭示了这两个位点在 A 和 B 上的排列顺序相反。

{{example:paired-ribbons}}

## 用点连接关联单个位置 {#points}

当数据只记录单个坐标（`pos` 与 `pos2`）——例如成对突变、互作触点或标记配对——请使用 **`geom_link_line()`**。下面将上述两段区间的中点（`30 ↔ 40` 与 `72 ↔ 12`）连成简洁曲线。

{{example:link-midpoints}}

点连接不会表达区间宽度；只要观测结果具备明确起止边界，就应使用 `geom_link_ribbon()` 保持宽窄差异可见。

## 链向、倒位、筛选与显示实例 {#evidence}

整理或解读连接表时，请牢记三条科学原则：

- **视觉交叉不等于生物倒位：** 两条连带相交反映的是当前展示轴上的*相对顺序变化*；单条匹配本身的倒位由 **`strand` 与 `strand2`**（`"+"` 与 `"-"`）记录——将其映射到 `geom_link_ribbon()` 后，倒位连带会自然呈现扭转。
- **密集比对先筛选或聚合：** 用 `filter_ggchord_links()` 按 `min_identity_pct` 或 `min_length` 筛选，用 `deduplicate_ggchord_links()` 去除冗余记录，用 `bundle_ggchord_links()` 或 `stat_link_bundle()` 汇总密集共线匹配且保留溯源。
- **多副本用 `instance_id` 精确定位：** 当同一条序列在图中出现多次（例如 `coord_sankey()` 的左右双列或拆分窗口），通过 `instance_id` / `instance_id2` 明确指定连接挂载到哪一个显示实例。

> **相关主题：** 参见[读取比对与关系](import-relations.md)、[验证、筛选与汇总](evidence-operations.md#validate)、[标度作用域](scale-scope.md)，并在[弦图](chord.md)、[共线性图](collinear.md)、[辐条图](radial-synteny.md)或[桑基双列图](sankey.md)中实战应用。
