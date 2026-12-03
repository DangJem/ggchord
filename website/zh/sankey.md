双列区间图的左侧表示查询参考，右侧表示目标参考。每条连带在两端各占据一个区间。

## 追踪一条有方向的比较 {#draw}

每一列都有两条参考。这行示意数据将左侧 A 连到右侧 B。其余副本标出其他端点可以落在哪里。

{{example:views-sankey}}

## 比较两种区间宽度 {#adapt}

第二对区间位于 A 的 70–75 bp 和 B 的 10–15 bp。比较它的 6 bp 宽度和第一对的 21 bp 宽度。带的每一端都从所在区间读取宽度。

{{example:first-sankey}}

## 拉开双列间距 {#copies}

在 `layout_sequences()` 中用 `column_gap` 调整以毫米计的列间距。边缘的箭头和标签较拥挤时，按最终尺寸检查成图。[四参考案例](case-sankey.md)展示了重复副本上的注释。最后可[并排比较四种坐标](multi-sequence-views.md)。
