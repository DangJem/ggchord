这份环形旗舰案例将 `genome_comparison_example` 中的四条真实噬菌体基因组排布为两个同心圆环，在各环叠加全部 266 个已记录的 CDS 箭头与按窗口计算的 GC% 轨带，并在环间走廊中连接跨环 BLASTN 同源比对。

## 分配基因组到双环并计算 GC% 轨带 {#inputs}

`MT108731.1` 与 `MT118296.1` 组成外环，`OQ646790.1` 与 `OR222515.1` 组成内环。跨环 BLASTN 比对保留原始升序区间、链向证据和序列一致性百分比；窗口 GC% 则直接从各基因组记录的核苷酸序列按 1,200 bp 窗口计算。

{{step:case-circular-rings:source}}

## 完整代码与成图 {#complete}

外环标签位于外环 GC% 轨带外侧，内环标签则收拢于内环内侧（`label_fixed(side = "negative", ...)`），把环间走廊完整留给八条跨环同源连接带。

{{example:case-circular-rings}}

> **延伸阅读：** 在[多环环形比较](circular-rings.md)中回顾环分配与穿越检测规则，在[标度作用域](scale-scope.md)中了解局部标度绑定。
