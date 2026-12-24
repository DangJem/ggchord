高密度质粒图往往容得下所有特征箭头，却放不下全部文字名称。在盲目拉大画布之前，先明确读者必须认出哪些注释，保留全部特征本体不删减，再善用 `ggchord` 的圆图标签控制项系统性消除碰撞。

## 保留全部特征几何，只标注精选子集 {#geometry}

下例中，三个重叠区间集中在 24–32 bp 附近。我们先用 `geom_feature(id = "features")` 绘制**全部三条**特征以保持完整的分道几何，再仅将第一条和第三条记录（通过 `feature_id` 对应）传入 `geom_feature_label(layer = "features")`：

{{step:feature-subset-labels:names}}

绘制全部三个特征本体并只附加这两处名称，沿每条引线核对各自归属的特征轨道：

{{example:feature-subset-labels}}

## 驾驭高密度质粒图的三个关键控制项 {#full}

扩展到 [pUC19](case-circular.md) 或 [pETDuet-1](plasmid-duet.md) 等真实载体时，以下三个参数最能解决问题：

1. **`layout_annotations(preset = "circular_inside")`**：启用专为质粒图调优的环内+环外联合标签预设。
2. **`geom_feature_label(..., repeats = "collect")`**：将标签相同的邻近重复特征合并为同一括线与计数标注，避免重复文字堆叠。
3. **`label_repel(region = "on_feature", fallback = c("inside", "outside"))`**：优先把名称直接放在箭头本体上，仅在空间不足时依次优雅回退到环内或环外引线标注。

## 在目标物理尺寸下审计拥挤区域 {#size}

务必在目标导出尺寸下运行 **`diagnose_ggchord(p, width = 10, height = 8, units = "in")`** 检查排布：它会明确列出任何未能落位或越界的注释，便于有针对性地调整 `offset`、`fallback`、`fit` 或画布大小。拉大 RStudio 预览窗口截图只会复用旧布局——只要设备、字体或尺寸有变，就应重新测算。

下一节：在[多环环形比较](circular-rings.md)中同时将多条质粒或细胞器基因组排布在同心圆环上，或查阅[十三质粒图集目录](plasmid-catalog.md)。
