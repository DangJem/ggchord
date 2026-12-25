因为 `coord_grid()` 的每个单元格同时保存了共享比对列号 **`column`** 与不含空位的真实源坐标 **`pos`**，你可以直接在碱基或氨基酸网格上叠加定量列轨带、跨空位基序高亮框、错位酶切口、分子内配对弧线以及跨行比对连带。

## 在同一张 DNA 网格上组合高亮框、错位酶切与配对弧线 {#overlays}

先把 `aln` 直接传给 `ggchord(aln)`。矩阵上方由 `alignment_statistics()` 计算每列非空位占用率并送入 `geom_track_col()`；矩阵内部三个叠加层分别展示两套坐标空间：**`geom_feature(coord_space = "source")`** 精确框出 `Mut2` 的第 `3..6` 位（`AA-TC`）并自动跨过第 `5` 列空位；**`geom_cuts(coord_space = "column")`** 在 `Ref` 的第 `2` 与第 `6` 列之间画出交错酶切口；**`geom_link_line(route = "arc")`** 则在 `Ref` 的第 `2` 与第 `7` 列之间架起紫色配对弧：

{{example:grid-cuts-arcs}}

各叠加层各司其职、互不打架：青绿空心框标识跨空位基序，赤陶橙折线标记交错酶切口，梅紫弧线描绘分子内配对——底层的每个碱基字母依然清晰可辨。

## 跨行连带（`geom_link_ribbon()`）与跨行点连线（`geom_link_line()`） {#cross-row}

除了分子内弧线（`seq_id == seq_id2`），**`coord_grid()` 还原生支持在同一换行块内连接不同序列行！** 下图中，半透明灰蓝 **`geom_link_ribbon()`** 把 `Ref` 的第 `3..6` 列与含空位的 `Mut2` 第 `3..8` 列温柔串联，利落的赤陶橙 **`geom_link_line()`** 则垂直锁定了 `Ref` 与 `Mut1` 之间的第 `12` 列：

{{example:grid-cross-row-links}}

当跨行连带横跨中间序列行（如上图穿过 `Mut1`）时，请务必将透明度压低至 `alpha = 0.22–0.32`，保证底下每个残基依然清晰可读！同时牢记一条护栏：跨*不同换行块*的连线会明确报错中止，绝不会在块断口处硬画误导性的断裂线条。

## 在网格叠加图层中准确传入 `row_id` {#row-id}

在 `coord_grid()` 中，`geom_feature()`、`geom_cuts()`、`geom_link_line()` 与 `geom_link_ribbon()` 通常同时接收 `seq_id` 与 **`row_id`**（匹配显示行，对无重复的 `seq_id` 二者取值相同），并在叠加层显式写明 `inherit.aes = FALSE`，避免与底层残基网格的全局映射发生冲突。

## 叠加层选用 `coord_space = "column"` 与 `"source"` 的准则 {#spaces}

配合 `3.8.3` 的坐标反查工作流：画共有保守结构、全局二级结构括号或跨行酶切列时选 **`"column"`**；画某条序列自身的 UniProt 活性基序、GFF3 注释或 PCR 引物时选 **`"source"`**，确保内部空位不会把高亮框拽偏。

## 网格叠加图层的常见报错排查 {#overlays-troubleshoot}

- **跨行连带盖住了中间行文字：** 将 `alpha` 降至 `0.25` 并将 `fill` 设为柔和色调。
- **换行比对上叠加连线报错：** 确认每条 `geom_link_line()` 或 `geom_link_ribbon()` 的两端均落在*同一个* `columns_per_line` 折行块内。
- **酶切阶梯线偏离预期位置：** 核对 `boundary` / `boundary2` 整数边界（`0..C` 列间边界）及 `coord_space = "column"`。
- **高亮框被深色底格吞没：** 保持 `fill = NA` 并选用高对比描边与 `linewidth = 0.9–1.2`。

## 读懂 RNA 与 DNA 基序上的 `route = "arc"` 配对弧线 {#arc-reading}

在展示发夹启动子、CRISPR 重复茎环或 tRNA 反密码子臂时，**`geom_link_line(route = "arc")`** 会在*同一条*序列行（`seq_id == seq_id2`）上于 `pos` 与 `pos2` 之间架起优雅圆弧。嵌套的同心弧线一眼揭示标准碱基配对茎部，交叉弧线则直接暴露罕见的假结拓扑，而且绝不会遮挡下方碱基。

## 理解网格图上的错位酶切口边界 `boundary` 与 `boundary2` {#grid-cuts-detail}

不同于从 `1..C` 编号的碱基单元格，列与列之间的酶切键严格按 **`0..C`** 编号。向 **`geom_cuts(coord_space = "column")`** 传入 `boundary = 2` 与 `boundary2 = 6` 后，工具会精准画出正链切口（第 `2` 列之后）与负链切口（第 `6` 列之后）之间的折线连接，让 `5'` 与 `3'` 粘性末端直接在比对网格里清晰显形！

## 用空心 `geom_feature()` 框标注基序而不遮蔽字母 {#box-styling}

切勿把不透明的实心 `geom_feature()` 矩形直接盖在比对字母上方！始终保持 **`fill = NA`**，选用沉稳高对比的描边色（如青绿 `#187B77` 或赤陶橙 `#B54F39`），并调整 `linewidth = 0.9–1.2`。这样即便是在多图层叠合图（`grid-cuts-arcs`）里，细锐线框也能精准指引视线而不挡住任何字母。

## 用 `geom_link_ribbon()` 串联跨越插入缺失的同源区块 {#ribbon-indels}

当某条序列因 `2` 碱基插入导致 `4` 碱基保守基序相对另一行向右平移了两列时，单纯的竖直方框会显得错位；而柔和半透明的 **`geom_link_ribbon(fill = "#2B5C7A", alpha = 0.28)`** 能把真实同源区间斜向串联起来（见 `grid-cross-row-links.png`），半秒内即可直观证明两者对应关系。

## 为什么跨 `columns_per_line` 块的连线会被拦截 {#no-cross-block}

如果某条分子内配对弧试图连接第 `4` 列（第 `1` 折行块）与第 `35` 列（第 `2` 折行块），`ggchord` 会明确报错拦截，绝不会在块间白沟里胡乱拉出一根令人误解的断线！遇到远距离配对时，只需适当加宽 `columns_per_line` 把两端收进同一块，或改用 `coord_collinear()` / `coord_circular()`（`3.3` / `3.6`）宏观视图完整呈现。

## 多重叠加网格图的标准图层书写顺序 {#overlay-order}

按“由底至表”的固定顺序叠加图层，能一次性避开绝大部分遮挡问题：① `geom_grid()`（或 `geom_residue_tile()`） → ② 半透明 `geom_link_ribbon()` 跨行连带 → ③ 空心 `geom_feature(fill = NA)` 基序框 → ④ `geom_cuts()` 错位酶切口 → ⑤ `geom_link_line(route = "arc")` 配对弧线 → ⑥ `geom_consensus()`、`layout_track()` 与 `geom_logo()`。

## 用独立小表管理高亮框、切口与弧线保证脚本整洁 {#overlay-repro}

不要把零散的数字硬编码塞进每个图层调用里。在脚本上方分别定义 `motif_src`、`cut_ev` 与 `pairs_arc` 三张简洁小表，下方 `ggchord(aln) + ...` 绘图表述就能像散文一样清爽易读；日后修改基序边界或更换测试内切酶只需改一行数据即可。

## 用 `geom_site()` 在网格上精准标记单个突变或活性位点 {#grid-site}

并非所有注释都需要拉出一个大框！想在紧凑比对中精准点亮单个磷酸化丝氨酸（`Ser142`）或单碱基 SNP 热点时，**`geom_site()`** 能直接把精致符号钉在目标残基列上（支持 `coord_space = "column"` 或 `coord_space = "source"`），既不框住相邻字母，也不增加版面杂乱感。

## 在核酸编辑图中协同使用 `geom_feature()` 与 `geom_cuts()` {#crispr-cuts}

基因组编辑插图（如 CRISPR-Cas9、Cas12a 或先导编辑）在 `coord_grid()` 上表现极为出众：用两种描边色的空心 `geom_feature(fill = NA)` 分别框出 `20 nt` 间隔区与 `PAM` 位点，再用 **`geom_cuts()`** 在精确的碱基间 `boundary` 整数处标出平末端或错位切口——靶向范围、突出末端极性与修复缺失一目了然！

## 给 `geom_link_line(route = "arc")` 留出顶部高度 {#arc-clearance}

留意 `geom_link_line(route = "arc")` 会按 `pos` 与 `pos2` 之间的列距等比例向上拱起：连接第 `2` 与第 `14` 列的长弧明显高于连接第 `2` 与第 `5` 列的短弧。因此只要比对上方还挂着 `layout_track()` 柱轨，就应提前留出舒适的 `gap`，并目测确认最高的弧顶不会擦撞柱条底沿。

## 用 `geom_feature()` 与 `aes(colour = ...)` 生成图例 {#multi-feature-cls}

在同一张网格里需要区分两类功能框（例如结合基序与活性中心）时，在注释表里加一列 `type` 并在 `geom_feature(fill = NA)` 上映射 `aes(colour = type)`，再配合 `scale_colour_manual()` 统一配色——不仅代码更短，还能自动生成清爽直观的图例，免得读者猜颜色含义。

## 核验跨行连带端点在含空位序列上的真实对齐 {#ribbon-gap-check}

细看 `grid-cross-row-links.png`：在 `coord_space = "column"` 下，`Ref` 的 `start = 3, end = 6` 顺滑展开对应到 `Mut2` 含 `2` 格空位的 `start2 = 3, end2 = 8`。定稿前把每条 `geom_link_ribbon()` 左右两边缘对照上下残基核对一遍——在单字符分辨率下，任何差一错误都无处遁形！

## 在多行大型比对上保持克制、绝不堆砌冗余连线 {#overlay-restraint}

单幅 `grid` 紧凑比对（`15–25` 列）可以优雅容纳 `2–3` 个基序框、`1–2` 处酶切口与 `3–5` 条配对弧。一旦在 `15` 行里暴增到 `20+` 条重叠注释，果断借助 `ggchord_fusion()` 拆成上下两幅清爽面板（上幅专讲基序与酶切，下幅专讲配对拓扑），阅读体验立刻起死回生。

## 在单碱基分辨率上核验 `geom_cuts()` 粘性末端极性 {#verify-cut-polarity}

在放大后的 DNA 网格上，把 `boundary` 与 `boundary2` 竖直切线直接对照左右紧邻的碱基字母——在单字符尺度下，花两秒就能核实 `5'` 与 `3'` 突出末端是否准确无误。

## 在图注中清楚交代每类配对弧线的颜色语义 {#doc-arc-colours}

在同一 `geom_link_line(route = "arc")` 图层里同时展示经典茎部配对与罕见假结时，把 `colour` 映射到清晰的 `pairing_type` 列并配上精简图例，避免让读者猜想各条弧线的含义。

## 保持叠加注释图例标题简短清晰 {#overlay-legend-short}

把叠加注释的图例标题写得简短干练（例如 `Feature` 或 `Pairing`），防止过宽的图例栏把中央比对矩阵挤窄。
