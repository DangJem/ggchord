本旗舰多环圆图案例以 `flagship_circular_example` 中**六条真实实验室环状质粒**为对象，按三层同心工程谱系展开比较——从紧凑的奠基克隆载体 `pUC19`（内环），经经典大肠杆菌克隆骨架 `pBR322` 与 `pBluescript II SK(+)`（中环），延展至现代原核与哺乳动物表达载体 `pET-28a(+)`、`pETDuet-1` 与 `pcDNA3.1(+)`（外环）。

## 跨相邻圆环识别共享功能模块 {#inputs}

与将全部序列平铺在单一圆环不同，`layout_sequences(group_by = seq_groups(...))` 将每条质粒划归其所属同心环层，再由 `layout_ring()` 精确控制各环半径、起始角与环内间隙。利用 `find_kmer_matches()` 检出的精确 19-mer 连续匹配与精选质粒功能元件（`AmpR`、`ori`、`f1 ori` 与 `rop`）求交，可清晰区分**正向同源共线性**（暖琥珀金）与**反向倒位模块重排**（深青靛蓝）。仅在显示层翻转 `pBluescript II SK(+)` 与 `pET-28a(+)` 的朝向，即可令同源模块跨环径向对齐，而原始生物学坐标丝毫不改。

{{step:case-circular-rings:source}}

## 完整代码与成图 {#complete}

外环叠加 180 bp 滑窗 GC% 面积轨带（`layout_track(..., rings = "Expression")`）、精选宝石色调元件箭头（`position_lanes()`）及避让式肘形地标引线；`geom_seq_label_circle_center()` 则将三环谱系总题优雅安放于内环 `pUC19` 圆心。

{{example:case-circular-rings}}

> **延伸阅读：** 环层分配与跨环校验见[多环环形比较](circular-rings.md)，显示方向规则见[序列布局、窗口与分组](multi-sequence-layout.md)，独立标度作用域见[轨带与视觉标度作用域](scale-scope.md)。
