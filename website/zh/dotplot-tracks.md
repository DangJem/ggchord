点阵图回答的是“两段序列在*哪里*相似”，而边际定量轨带解释的是“*为什么*”——把富 GC 岛、复制起点、重复热点或测序深度直接对齐到矩阵坐标旁。由于 **`coord_dotplot()`** 专注维护纯净的二维比对平面，最优雅的写法是在 `coord_dotplot()` 内叠加 k-mer 与 HSP，再用 **`ggchord_fusion()`** 在上方或右侧干净挂载边际轨带。

## 在分组矩阵上叠加 17-mer 散点与 BLASTN HSP {#grouped-matrix}

在添加外部边际轨带之前，先看单个 `coord_dotplot()` 面板叠加三层信息后的表现力：按进化支设好 `layout_dotplot()`（`x_group_gap = 18000, y_group_gap = 18000`）、铺在底层的低透明度 `17`-mer 精确词点（`geom_dotplot_point(alpha = 0.3, size = 0.35)`）、压在表层的彩色 BLASTN HSP 线段（`geom_dotplot_segment(linewidth = 0.9)`），再配外侧 `geom_seq_group_label(bracket = TRUE)`：

{{example:dotplot-marginal-tracks}}

特别纠正一条旧文档中的错误表述（已核对 `R/geom-link-line.R` 与 `R/geom-ribbon.R`）：**`coord_dotplot()` 仅面向 `geom_dotplot_point()` 与 `geom_dotplot_segment()`（以及 `geom_point()`/`geom_tile()` 等通用叠加层），不接收 `geom_link_line()` 或 `geom_link_ribbon()`！** 保持连带图层与点阵图层职责清晰，能彻底避免混淆。

## 用 `ggchord_fusion()` 在点阵图上方挂载 GC% 边际轨带 {#marginal-tracks}

想在 `pUC19` 自点阵图正上方对齐一条清爽的 `GC%` 曲线，只需把上方条带建成纤细的 `coord_collinear()` 图（`layout_track("gc", side = "positive", thickness = 16, gap = 2.5)` + `geom_track_area()`），下方保持 `coord_dotplot(ratio = 1)` 自点阵图，再用 **`ggchord_fusion()`** 与 **`layout_fusion_grid(ncol = 1, heights = c(1, 3.2))`** 垂直拼合：

{{example:dotplot-fusion-marginal}}

因为上下两幅面板读取完全同一份 `pUC19.fna` 序列表，上方每一个 GC 波峰或低谷都精准对应下方 `11`-mer 自点阵图的同一坐标——一眼就能看出重复热点究竟聚集在富 GC 克隆区还是富 AT 复制起点。

## 用 `layout_fusion_grid()` 矩阵同时挂上顶部与右侧双边际轨带 {#dual-margin}

想给自点阵图或双基因组矩阵做出教科书级双边际布局，只需向 `layout_fusion_grid()` 传入 **2×2 字符矩阵 `design`**（经核对 `R/fusion.R`：`design` 必须是字符矩阵，右上角留空填 `NA_character_`！）：顶部放横排 `coord_collinear()`（`"top"`），右侧放竖排 **`coord_collinear(axis = "y")`**（`"right"`），左下放正方 `coord_dotplot()`（`"dot"`）：

{{example:dotplot-fusion-dual-margin}}

记牢从 `coord_collinear()` 核实的精确参数名：竖排共线性轨带请传 **`axis = "y"`**（而不是 `orientation = "vertical"`）。同时给两条边际轨带统一设置 `scale_seq_continuous()` 刻度（`1, 1000, 2000, 2686`），三幅面板立刻严丝合缝。

## 调整 `layout_fusion_grid()` 的宽高比与 `gap` {#fusion-tuning}

建议给主点阵图分配每条边际轨带约 **`3×` 到 `4×` 的尺寸**（如 `heights = c(1, 3.2)` 或 `widths = c(3.2, 1.1)`）。`gap` 保持紧凑的 `2–4 mm`，让边际曲线像紧贴点阵轴的标尺；底部若挂横向图例，请同步微增 `ggsave()` 高度。

## 双边际 Fusion 布局常见报错排查 {#tracks-troubleshoot}

- **报错 `layout_fusion_grid(): design must be a nonempty character matrix`：** 传入 `matrix(c("top", NA_character_, "dot", "right"), nrow = 2, byrow = TRUE)`，切勿使用字符串拼版写法 `"A#\nBC"`。
- **右侧轨带报错 `Unexpected coordinate argument`：** 使用 `coord_collinear(axis = "y")`，而非 `orientation = "vertical"`。
- **边际刻度文字擦碰轨带面积：** 上条轨带用 `guide_seq_axis(side = "negative")`，右条轨带用 `side = "positive"`，让数字自然朝外展开。
- **轨带波峰与点阵热点轻微错位：** 核对 `p_top` 与 `p_dot` 是否使用完全相同的 `seq_id` 顺序与总长度。

## 为什么边际定量轨带能直接解释矩阵中的重排现象 {#why-marginal}

单看点阵图，你只能知道 `1,400–1,600 bp` 处有一处断裂或重复热点，却难以判断*背后是什么序列特征*在驱动变化。一旦在矩阵上方（以及右侧）挂上坐标严丝合缝的 `GC%` 面积轨带，往往会立刻看到一段骤然升高或骤降的 GC 阶跃——直接指向水平转移的致病岛、人工插入的克隆功能盒，或是富 AT 的复制起点！把比对结构与序列组成钉在同一个坐标框架上，图面立刻从“现象记录”升级为“生物学解释”。

## 为 `coord_collinear()` 边际条带挑选最贴切的轨带图层 {#marginal-geoms}

由于 `ggchord_fusion()` 里的每条边际条带本身就是完整的 `coord_collinear()` 图，你可以自由调用整套 `ggchord` 轨带语法：平滑连续指标（如滑窗 `GC%` 或测序深度）选 **`geom_track_area()`**；离散分箱统计（如重复次数或变异密度）选 **`geom_track_bar(stat = "identity")`**；分类区段状态（如核心区与基因岛）选 **`geom_track_tile()`**；甚至还可以直接挂上一排紧凑的 **`geom_feature()`** 基因箭头，精确指出点阵图断点两侧究竟站着哪两个操纵子。

## `layout_fusion_grid()` 字符矩阵 `design` 的精确规范 {#design-matrix-rules}

经直接核对 `R/fusion.R` 源码，`layout_fusion_grid()` 要求 `design` 必须是**非空字符矩阵**，其中的每个字符串都要与传给 `ggchord_fusion(list(top = p_top, dot = p_dot, right = p_right))` 的列表键名逐字对应；需要留空的角落请填入 `NA_character_`。例如“顶部轨带 + 左下点阵 + 右侧轨带”的经典布局写成 `matrix(c("top", NA_character_, "dot", "right"), nrow = 2, byrow = TRUE)`，配 `widths = c(3.2, 1.1)` 与 `heights = c(1.0, 3.2)`，右上角便会干净留白。

## 用一致的 `scale_seq_continuous()` 刻度锁齐主图与边际条带 {#marginal-axis-sync}

最容易破坏边际轨带美感的失误，就是主图与边际条带刻度步长打架——例如上方 GC 条带标着 `0, 500, 1000, 1500, 2000, 2500`而下方点阵图却标着 `1, 1000, 2000, 2686`。给两条边际轨带统一传入完全相同的 `breaks = c(1, 1000, 2000, seq_df$length[1])` 并设 `name = NULL` 省去重复标题，读者不用费力对表就能瞬间验证上下与左右的严格对齐。

## 将真实 `read_bedgraph()` 信号无缝接入边际轨带 {#bedgraph-marginal}

在 `dotplot-fusion-marginal.R` 与 `dotplot-fusion-dual-margin.R` 中，`GC%` 边际轨带通过 **`read_bedgraph()`** 直接读取随包真实文件 `extdata/pUC19-gc-100.bedGraph`。只需补算一列区间中点 `pos = (start + end) / 2`，即可无缝接入 `geom_track_area()`——完全相同的流程也能直接套用到 ChIP-seq 峰信号、ATAC-seq 染色质开放度、甲基化水平或 RNA-seq 覆盖度等标准生信结果上。

## 何时保持纯净 `coord_dotplot()`、何时加上边际轨带 {#keep-simple-vs-margin}

当点阵图已经在对比 `4 × 4` 或 `6 × 6` 多序列矩阵时，通常不必强行再挂边际条带——把多条 GC 曲线硬挤在窄列上方只会缩成难以辨认的细丝。把 **`ggchord_fusion()`** 边际轨带专留给**单序列自点阵图**或**聚焦双序列比较**（`1 × 1` 或 `1 × 2`），每一处 GC 波动与基因注释都能获得充裕舒展的展示空间。

## 独立设定顶部与右侧边际轨带的数值轴单位与刻度 {#dual-margin-y}

在 `Query vs. Subject` 双边际布局中，顶部条带刻画**查询序列**属性（例如 `GC%`），右侧条带完全可以刻画**目标序列**的另一类信号（例如 `Read depth`）。因为 `p_top` 与 `p_right` 在 `ggchord_fusion()` 里是彼此独立的 ggplot 对象，各自通过 `scale_for(scale_y_continuous(...))` 掌管自己的单位与刻度，绝不会发生标度串扰。

## 避免混淆 `coord_dotplot()` 与 `coord_collinear()` 专属图层 {#mixup-guard}

在同一个 R 脚本里同时构建多幅 `ggchord_fusion()` 子图时，偶尔容易把 `geom_track_area()` 误加到点阵面板 `p_dot` 上，或把 `geom_dotplot_point()` 误塞进条带面板 `p_gc` 里。保持一条清晰边界：**`p_dot`**（`coord_dotplot()`）专装*双轴*比对图层（`geom_dotplot_point()`、`geom_dotplot_segment()` 及通用 `geom_point()`/`geom_tile()`），而 **`p_top` 与 `p_right`**（`coord_collinear()`）专装*单轴*轨带图层（`geom_seq()`、`geom_feature()`、`geom_track_area()`、`geom_track_bar()`、`geom_track_tile()`）。

## 精准调节边际共线性轨带的 `thickness` 与 `gap` {#marginal-mm}

在类似 `dotplot-fusion-dual-margin` 的 `7.6 × 7.4 in` 双边际图上，把 `thickness = 12`、`gap = 2`（物理毫米）设得纤细克制，就能让 GC% 曲线优雅呼应主矩阵而不喧宾夺主。若把 `thickness` 拉到 `25 mm` 以上，边际条带会反客为主压扁主点阵图；保持条带修长，读者才会先看主对角线、再顺势查验序列组成波动。

## 梳理右侧竖排轨带 `coord_collinear(axis = "y")` 的刻度朝向 {#right-axis-ticks}

留意 `dotplot-fusion-dual-margin.png` 右侧赤陶橙竖排条带的清爽布局：`layout_track("gc_y", side = "negative", ...)` 让面积曲线朝向点阵图一侧生长，而 `guide_seq_axis(side = "positive")` 则把序列刻度（`1`、`2000`、`2686`）稳妥推向最右侧外沿！如果把这两个方向弄反，数字就会直接压进填充曲线里——记住让刻度永远朝远离轨带的一侧展开。

## 在双序列点阵图上方直接挂载基因注释条带 {#gene-marginal}

能对齐在点阵图旁的远不止 GC%！只需把 `p_top` 里的 `geom_track_area()` 换成干净的 `geom_feature()` 基因箭头条带（配合 `position_lanes()`），就能把关键操纵子、耐药基因或可移动元件直接标在重排断点正上方。读者瞬间就能把点阵图里的倒位或重复，与具体基因名称严丝合缝地联系起来。

## 保持主点阵图与边际轨带的视觉配色克制和谐 {#margin-palette-sync}

用克制的双色系把主图与边际条带优雅串联：灰蓝（`#2B5C7A`）贯通查询散点与顶部 GC 条带，赤陶橙（`#B54F39`）呼应右侧 GC 条带（或反向链特征）。确保全部子面板共用同一背景底色（纯白 `#FFFFFF` 或暖米白 `#FFFCF5`），拼出来的 `ggchord_fusion()` 就会浑然一体，绝不会像硬拼在一起的三张截图。

## 为 Fusion 双边际点阵图选择合适的导出画布比例 {#fusion-export-size}

在 `widths = c(3.2, 1.1)` 与 `heights = c(1.0, 3.2)` 下，整个 `2 × 2` 拼版比例接近正方形（`4.3 : 4.2`）。选用与之呼应的近似正方画布（`width = 7.6, height = 7.4 in`），既能让 `coord_dotplot(ratio = 1)` 保持舒展大方，又让两条 GC% 曲线拥有清晰起伏。定稿前用 `device = "pdf"` 导出一次，核对细线条与微小 `GC%` 刻度在放大后依然锐利。
