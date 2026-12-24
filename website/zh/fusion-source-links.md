前两节我们用区间连带（`geom_link_ribbon()`）桥接了两个面板。跨面板连接同样适用于**单点位置配对**（`geom_link_line()`），可将总览面板中的酶切位点、SNP 或催化地标精准连向详图面板中的对应位点。

## 跨面板连接单点位标 {#endpoints}

下例中，左侧面板（`ring`）在 `coord_circular()` 中绘制 `Plasmid`（100 bp），右侧面板（`row`）在竖直 `coord_collinear(axis = "y")` 中绘制 `Locus`（80 bp）。在 `ggchord_fusion()` 顶层向 `geom_link_line()` 提供 `pos`、`pos2`、`panel_path` 与 `panel_path2`，每条连线便会按各自面板的坐标系精确锚定到真实位置。

{{example:fusion-point-links}}

从 `row` 逆向追回 `ring` 时，表中依然完整保留原本的查询字段（`seq_id`、`pos`、`panel_path`）与目标字段（`seq_id2`、`pos2`、`panel_path2`）。写错面板名会把查找发往不含该参考的视图并立即明确报错。

## 按观测类型选择点连接或区间连带 {#point}

当原始观测是单碱基或单残基坐标（`pos`、`pos2`）时使用 `geom_link_line()`；只要具备明确区间边界（`start..end`、`start2..end2`），就保留 `geom_link_ribbon()` 以呈现真实跨度。若从区间取中点作点连接，请明确记录这一派生处理。

## 解析重复实例或嵌套面板端点 {#selection}

序列在面板内重复出现时，请与 `seq_id` 一并映射 `instance_id` / `instance_id2`；对于嵌套的 `ggchord_fusion()` 面板，用 `/` 拼接完整路径（例如 `"top/overview"`）。跨面板连接可锚定到任意单轴骨架或已登记的 `coord_grid()` 面板；双轴 `coord_dotplot()` 面板则通过 `map_ggchord_position()` 查询坐标，暂不直接充当跨面板连接端点。遇到缺失端点时可随时借助[诊断与性能](diagnostics.md)核查。

下一节：在[自动放大与手工对应](fusion-magnification.md)中将同一条序列的局部区域放大到独立面板。
