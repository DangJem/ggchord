一旦点阵图矩阵需要比较横跨多个进化支或物种的四条、六条乃至十二条基因组，等距网格就会沦为一眼望不到头的棋盘格。把 **`x_group_by` / `y_group_by = seq_groups(...)`**、源单位的 **`x_group_gap` / `y_group_gap`** 以及外侧 **`geom_seq_group_label(bracket = TRUE)`** 组合起来，就能把矩阵干净利落地切分成适合发表的进化支模块。

## 用 `seq_groups()` 为双轴分组并挂上外侧括弧标签 {#grouped}

下图中四条噬菌体通过 `clade` 元数据列分成 **`Clade A`**（`MT108731.1`、`MT118296.1`）与 **`Clade B`**（`OQ646790.1`、`OR222515.1`）。请特别留意：**所有间隙参数均使用源碱基单位**（支内 `x_gap = 5000, y_gap = 5000`，支间加宽至 **`x_group_gap = 22000, y_group_gap = 22000`**！），并配合 `coord_dotplot(clip = "off")` 让外侧括号完整呼吸：

{{example:dotplot-grouped-axes}}

视觉收益立竿见影：左下方的 `Clade A` 与右上方的 `Clade B` 各自聚合成紧密的亮黄高一致性方阵，一条宽阔清爽的 `22 kb` 十字白沟把支内保守与支间分化彻底分隔开来。

## 点阵图中 `geom_seq_group_label()` 关键参数 {#group-label-api}

经直接核对 `man/geom_seq_group_label.Rd`，横轴（`axis = "x"`）与纵轴（`axis = "y"`）外侧需分别添加一次：

| 参数名 | 推荐取值 | 作用说明 |
| --- | --- | --- |
| `axis` | `"x"` 或 `"y"` | 指定标注挂在横轴（查询）还是纵轴（目标） |
| `side` | X 轴用 `"top"` / Y 轴用 `"right"` | 避开左下主数值刻度轴，版面最干净 |
| `bracket` | `TRUE` | 绘出跨越整组成员的分组括号 |
| `anchor` | `"center"`（默认） | 将组名居中对齐在括号正上方或正右侧 |
| `repeat_labels` | `NULL`（默认） | 控制跨面板时的重复标签策略 |

## 再次强调 `x_group_gap` 单位：源坐标而非比例 {#gap-units-check}

因为 `x_group_gap` 与 `y_group_gap` 专用于在**分组边界**替换普通序列间隙，建议把支间槽宽设为 `x_gap` 的 **`3×` 到 `5×`**：在 `50–80 kb` 噬菌体上，支内取 `x_gap = 5000`、支间取 `x_group_gap = 18000–25000` 最显层次，又不会过度压小单元格本身。如果误从旧文档照搬 `0.08` 之类的比例小数，组间白沟会立刻塌缩到肉眼不可见。

## 非对称分组：只分一轴或双轴采用不同分类 {#asymmetric-groups}

双轴完全不必共享同一套分组！当横轴按*参考物种*（`x_group_by`）整理成品染色体、纵轴按*采样年份*或*暴发地点*（`y_group_by`）排列新测分离株时，两轴可各自传入独立的 `seq_groups()` 与 `geom_seq_group_label(axis = ...)`。这样一张矩阵一眼就能回答“同一年份或同一地点的分离株是否集中贴合某个特定参考物种”。

## 用 `seq_groups(order = ...)` 赋予进化支逻辑顺序 {#group-order}

如果不显式传入 `order = c("Clade A", "Clade B")`，分组往往按字母序排列——很容易把外群 `Outgroup` 尴尬地插在两个姐妹支中间！最好显式传入与系统发育树或实验时间线一致的 `order` 向量，让各进化支对角方阵顺畅呼应论文图 1。

## 为顶部与右侧括弧预留干净导出边距 {#bracket-margin}

挂载 `geom_seq_group_label(bracket = TRUE)` 时，请务必搭配 **`coord_dotplot(clip = "off")`**。因为 `side = "top"` 悬停在序列登录号上方、`side = "right"` 落在右侧刻度之外，若仍保持 `clip = "on"`，括号和组名会被图框一刀切掉。建议采用宽松均衡的导出尺寸（如 `4 × 4` 噬菌体矩阵用 `7.8 × 7.2 in`），并检查右侧 `Clade B` 标签与 `Identity (%)` 图例之间是否保留清爽间距。

## 在分组矩阵上叠加底层 k-mer 与上层 HSP {#groups-plus-kmer}

同一套 `layout_dotplot(x_group_by = ..., y_group_by = ...)` 骨架同样能无缝承载多层证据：先在底层铺设低透明度的精确 `k`-mer 散点（`geom_dotplot_point(alpha = 0.3, size = 0.35)`）呈现细腻重复纹理，再在表层叠加彩色 `geom_dotplot_segment()` HSP 凸显主干共线性。下一节 `3.7.9` 的 `dotplot-marginal-tracks` 正展示了这套组合在四条真实噬菌体上的完整成图。

## 过滤序列后同步核验分组括号成员 {#dropped-seqs}

如果为了聚焦某几个样本而删减了序列表，请顺手复查一眼分组括号：`seq_groups()` 会严格按当前实际绘制在轴上的成员重新计算括号跨度。保持 `clade` 分类标签明确，并核对单序列独立分组在单独一列上方仍能居中对齐、排版舒展。

## 分组点阵图常见报错排查 {#groups-troubleshoot}

- **括号或进化支组名完全看不见：** 在 `coord_dotplot()` 中加上 `clip = "off"`。
- **组间缝隙和组内 `x_gap` 几乎一样宽：** 检查 `x_group_gap` 与 `y_group_gap` 是否填了**源坐标单位（`bp` / `aa`）**且为 `x_gap` 的 `3–5×` 倍，切勿填入 `0.08` 等比例小数。
- **右侧组名贴撞 `Identity (%)` 图例：** 改用 `theme_ggchord_publication()` 把图例横置到底部，或将 `ggsave()` 宽度增加约 `0.8 in`。
- **`seq_groups(by = ...)` 报错找不到分组列：** 在添加 `layout_dotplot()` 之前，确认主表 `ggchord()` 已包含 `"clade"` 列。

## 打造三级视觉层次：边框、组内 `x_gap` 与组间 `x_group_gap` {#group-hierarchy}

一张优秀的分组点阵图，会同时用三层清晰节奏传达隶属关系：细灰底框在支内区分每一格独立比对；适中的 **`x_gap` / `y_gap`**（约序列长度的 `5–10%`）为每条基因组的登录号留出呼吸间距；宽阔的 **`x_group_gap` / `y_group_gap`**（约为 `x_gap` 的 `3–5×`，且严格使用**源坐标单位**）则在进化支、物种或队列之间劈出醒目的十字白沟。

## 妥善处理单成员外群与大小悬殊的进化支 {#uneven-clades}

真实的系统发育树很少恰好均分成 `2 + 2` 对称组——你更常遇到五条近缘暴发株（`Clade A`）配一条远缘外群（`Outgroup`）。由于 `geom_seq_group_label(bracket = TRUE)` 会严格按组内成员真实总长绘制括号跨度，`Clade A` 自然跨满五列、`Outgroup` 则紧贴单列居中——只需留意较长的组名（如 `Environmental outgroup`）不要横向压到相邻 `Clade A` 组名上，必要时缩写或换行即可。

## 为什么推荐 X 轴用 `side = "top"`、Y 轴用 `side = "right"` {#bracket-sides}

点阵图默认把主数值刻度（`1`、`50,000`、`83,080`）与轴标题（`Query position (bp)`、`Subject sequence`）放在底边与左边。将分组括号通过 `geom_seq_group_label()` 安放到 `side = "top"`（对应 `axis = "x"`）与 `side = "right"`（对应 `axis = "y"`），正好让四条边各司其职、互不打架，整幅矩阵的四周边距立刻均衡大气。

## 分面展示分组点阵图时合理控制 `repeat_labels` {#group-facets}

把 `seq_groups()` 与 `facet_wrap()` 结合使用时，每个分面子图都会共享同一套分组坐标轴。按需调节 `geom_seq_group_label()` 的 `repeat_labels` 参数，既能确保各面板成员归属一目了然，又不会把相邻子图之间的缝隙挤满文字。导出后务必在最终版面尺寸下核查一眼四边余量。

## 确保 `clade` 元数据表与正文分类完全一致 {#group-metadata-audit}

尽量避免在项目里的五个绘图脚本里各自分别手写 `ifelse(seq_id %in% c(...))` 分组逻辑。把序列与进化支的对应关系集中维护在一份纳入版本控制的元数据 TSV 表中，绘图时用 `dplyr::left_join()` 关联并传入 `seq_groups(by = "clade")`——日后只要分类修订，所有点阵图、共线性图与环形图都会同步更新。

## 保持 `seq_groups()` 在 `x_group_by` 与 `y_group_by` 上严格同步 {#sync-groups}

在双轴同源的对称进化支矩阵中，最好先把分组定义针对 `Clade A` 与 `Clade B` 定义好 `seq_groups(by = "clade", order = c("Clade A", "Clade B"))` 并存入 `grp <- seq_groups(...)`，再同时传给 `x_group_by` 与 `y_group_by`。这样能杜绝横纵两轴手误拼出不同顺序或不同大小写组名，保证主对角进化支方阵严丝合缝。

## 优雅处理窄括弧上方的长进化支名称 {#long-clade-names}

当某个进化支只包含一两条较短的噬菌体时，冗长的分类名（如 `Gammaproteobacteria_Cluster_I`）会明显溢出括号两侧并与邻组相撞。绘图前在元数据列里将其精简为清爽短名（如 `Cluster I` 或手动插入换行符 `\n`），再把完整分类学名称放进图注说明，图面立刻整齐舒展。

## 灵活运用自定义分组顺序突出焦点进化支 {#custom-clade-order}

假设本研究报道了一条全新噬菌体谱系（`Novel clade`），并与两条已知参考谱系（`Ref A`、`Ref B`）比较。把 `Novel clade` 放进 `order = c("Novel clade", "Ref A", "Ref B")` 的首位，就能把核心新发现稳稳锚定在读者视线最先落脚的左下角，让它与两大参考支的相似度一目了然。

## 定稿导出前检查 `geom_seq_group_label(bracket = TRUE)` 四周留白 {#group-whitespace}

提交分组点阵图前，按期刊实际栏宽打开导出 PDF 并以 `100%` 比例检查四边：确认顶部组名没有擦碰上页边、右侧竖向组名没有挤撞右侧色标条，且每条括号两端都精准对齐该组最外侧成员序列单元格的外沿。

## 在不同物理导出尺寸下核验组间白沟的清晰度 {#group-gap-export}

尽管 `x_group_gap` 以固定源坐标单位（`bp`/`aa`）计量，但从 `12 in` 海报草图缩到 `3.5 in` 单栏图时毫米宽度会等比例变窄。如果在 `7.8 in` 大图里清晰的 `22 kb` 白沟在 `3.5 in` 里偏细，就把 `x_group_gap` 略微再放宽，确保进化支边界始终醒目。
