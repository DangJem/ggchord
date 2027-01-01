质粒、细菌染色体、线粒体基因组以及众多环状噬菌体都**没有物理端点**：第 `L` 个碱基会以共价键直接连回第 `1` 个碱基。直线横排或放射辐条会人为把闭环剪开，迫使读者在脑中把右端重新拼回左端。**`coord_circular()`** 将单条分子无缝闭合为连续的 `360°` 圆环——也可把多条相关环状分子叠成同心多环（`rings = "groups"` 或 `"sequences"`，详见 `3.6.9`）——同时完整保留真实的 `1..L` 坐标，并让跨越 12 点钟原点的特征平滑环绕闭合。

## 绘制并闭合一条环形骨架 {#draw}

每一幅环图都从 `ggchord` 通用的两列核心信息起步：`seq_id` 与 `length`。通过 `as_ggchord_seq(..., topology = "circular")` 显式标注环状拓扑后，下游序列校验器、酶切扫描器（`find_restriction_sites()`）与引物匹配器（`find_primer_bindings()`）就会自动识别跨原点连接——当然，`coord_circular()` 也能直接闭合一张普通的双列 `data.frame`。默认情况下，第 **`1`** 个碱基位于 **12 点钟方向**（`start_angle = 0`），刻度沿 **`direction = "clockwise"`** 顺时针递增。

{{example:puc-backbone}}

一眼就能看出原点闭合有多干脆：第 `L` 与第 `1` 个碱基之间没有任何生硬缺口，无论保存为方形 PNG 还是宽幅 PDF，`coord_circular()` 都始终保持严格正圆比例。

## 不改动坐标的前提下堆叠重叠特征 {#adapt}

真实质粒常常把启动子、操纵序列、抗性基因与编码框紧紧排在相互重叠的区段上。在环 `R` 上添加两条重叠基因：一条 `12–40 bp` 的正链箭头与一条 `32–55 bp` 的负链箭头。调用 **`position_lanes()`** 会把两者自动排入环内不同同心车道，同时保证重叠的 `32–40 bp` 区间沿完全相同的径向角度对齐：

{{example:first-circular}}

直接从这张极简质粒图读出三条基本几何不变量：

1. **车道排布仅微调物理毫米半径：** 两个箭头的真实起止坐标丝毫未动——`32..40 bp` 沿同一条半径直穿两道同心弧带，让转录重叠关系一眼可辨。
2. **链极性顺着圆环自然弯曲：** 正链（`+`）箭头顺时针指向坐标递增方向（`1 → L`），负链（`-`）箭头则逆时针指向相反方向（`end → start`）。
3. **等半径圆环保持均匀角度刻度：** 在半径恒定的圆周上，相同的碱基长度永远对应相同的圆心角，读者凭肉眼即可公平比较不同基因的相对跨度。

## 升级为精致的发表级质粒图谱 {#styled}

只需叠加四层克制的构件，极简圆环立刻焕发印刷级质感：**`geom_seq(shape = "double", thickness = 1.6)`** 绘制经典双链质粒轨道；**`geom_seq_label_circle_center()`** 把分子名称与总长度端庄居中在环内；**`geom_feature_label(layer = "feats", label_layout = label_layout_repel(region = "outside", offset = 5))`** 向环外拉出水平虚线折线标注；**`theme_ggchord_plasmid()`** 则提供专为质粒图调校的清爽白底主题：

{{example:circular-intro-styled}}

欣赏 `pMini`（`2,400 bp`）呈现出的克制精致细节：

- **环外标注在左右半圆均衡舒展：** `ori` 停靠右上，`ampR` 停靠右下，`prom` 停靠左下，`lacZ` 正对左侧——四根细腻的水平虚线折线跨过双链轨道，精准连回环内各自的彩色特征弧条！
- **特征类型图例低调横排在底边：** `Marker`、`Origin`、`Promoter` 与 `Resistance` 齐整收拢在底部单行图例里，把最大面积留给圆环主体。
- **略收 `radius = 0.86` 为外侧标注留足呼吸空间：** 在 `coord_circular(radius = 0.86, fit = "labels", clip = "off")` 中轻微收缩 `radius`，即可让四个外圈名称在方形画布内从容落位而不被裁断。

## 单环核心控制参数速查表 {#single-ring-controls}

| 控制参数 | 所属函数 | 默认值 / 可选值 | 在质粒环图上的作用 |
| --- | --- | --- | --- |
| `start_angle` | `coord_circular()` | 自 12 点逆时针度数（`0`） | 围绕圆环旋转第 `1` 个碱基位置 |
| `direction` | `coord_circular()` | `"clockwise"` / `"counterclockwise"` | 设定刻度递增方向 |
| `radius` | `coord_circular()` | `(0, 1]` 内标量（如 `0.86`） | 为外圈标注预留页边空白 |
| `rings` | `coord_circular()` | `"single"`、`"groups"`、`"sequences"` | 单环质粒 vs. 同心多环序列比较 |
| `fit`, `clip` | `coord_circular()` | `"geometry"` / `"labels"`、`"on"` / `"off"` | 为外圈文本自动撑开画布边距 |
| `shape`, `thickness` | `geom_seq()` | `"line"`、`"band"`、`"double"` / `mm` | 双链质粒轨道 vs. 简洁单线环 |
| `region`, `offset` | `label_layout_repel()` | `"outside"`、`"inside"`、`"on_feature"` / `mm` | 在密集质粒上灵活安放文字标注 |
| `theme_ggchord_plasmid()` | 主题预设 | 预设 | 专为环状质粒图打磨的干净外观 |

## 何时选用单环 `coord_circular()` 而非其他 `ggchord` 视图 {#view-choice}

| 科研目标 | 最佳坐标系 | 核心优势 |
| --- | --- | --- |
| 单条闭合质粒、染色体或细胞器（`L → 1`） | `coord_circular(rings = "single")` | 真实保留物理闭环并平滑包裹跨原点特征 |
| `2–4` 条共享功能模块的同源质粒比较 | `coord_circular(rings = "groups")` | 同心圆环让保守模块沿径向清晰对齐 |
| 线性操纵子排列或外显子-内含子基因结构 | `coord_collinear()` | 堆叠横行最便于严格自左向右逐基因对照 |
| `4–12` 条基因组的高密度全对全同源网络 | `coord_chord()` | 共享圆内空间避免多层同心环间距紧张 |

## 告别第一张质粒图前的四项检查 {#first-checks}

1. **做 DNA 搜索时显式标注 `topology = "circular"`：** `find_restriction_sites()` 与 `find_primer_bindings()` 需要环状拓扑（或 `circular = TRUE`），才不会漏掉跨越 `L → 1` 的 EcoRI 位点或引物！
2. **配合 `geom_feature_label()` 时务必携带 `feature_id` 键：** 稳定键能让每个标注牢牢跟随自身色条，即使日后筛选掉次要注释也绝不错位。
3. **切忌用 `start = 1, end = L` 糊弄跨 `L → 1` 原点特征：** 请使用 `3.6.4` 介绍的 **`segments`** 列表列，否则 `19 bp` 的跨原点启动子会错误裹满整个质粒！
4. **始终以 `fit = "labels", clip = "off"` 收尾：** 向 3 点与 9 点钟方向伸出的水平折线标签会自动扩展导出边距，绝不会在 PDF 边缘被削平。

## 配合 `plasmid-catalog` 查阅 13 个真实载体案例 {#catalog-note}

`3.6.1` 至 `3.6.11` 的全部教学节都会由极简小例循序渐进至同心多环演化比较。无论何时想参考真实实验室载体的完整发表级脚本——从 **`pUC19`**、**`pBR322`** 到 **`pETDuet-1`**、**`pcDNA3.1(+)`** 与 **`Cas9`** 编辑载体——都可随时在左侧 `3.6` 导航栏展开折叠的质粒目录（`plasmid-catalog`）查阅。

## 初绘环图常见问题排查 {#first-troubleshoot}

- **3 点或 9 点钟方向的环外标签被截断：** 在 `coord_circular()` 中设为 `radius = 0.80–0.86` 并加上 `fit = "labels", clip = "off"`。
- **两个重叠特征互相遮盖不见了：** 给 `geom_feature()` 或 `geom_gene()` 传入 `position = position_lanes(side = "inside")`，重叠元件即会自动退让至同心车道。
- **刻度方向与常用质粒图谱软件相反：** 若参考图谱从 12 点逆时针走数，只需在 `coord_circular()` 中传入 `direction = "counterclockwise"`。
- **跨越第 `1` 位碱基的酶切位点漏检：** 调用 `find_restriction_sites()` 时传入 `circular = TRUE`（并在 `as_ggchord_seq()` 中标注 `topology = "circular"`）。

## 理解闭环接缝坐标与线性文本坐标的本质区别 {#seam-semantics}

在普通文本编辑器查看线性序列时，第 `1` 位碱基被任意切在最左侧，第 `L` 位落在最右侧——导致一段真实连续的 `5,404..5,420 → 1..2` 启动子在文件里看起来像被劈成两半、遥遥相隔。而在 `coord_circular()` 中，`ggchord` 底层严格维护**一基闭区间升序整数（`1..L`）**，同时在渲染投影时让第 `L` 位紧挨第 `1` 位闭合在 12 点钟接缝处！这种分离同时守住了**几何真实性与数据可移植性**：导回 GFF3 或 GenBank 时所有 `1..L` 坐标依旧合法规范，而画布上的每一道弧线都顺畅绕过物理闭环、毫无人工缺口。

## 像分子生物学家一样系统阅读质粒图谱的五步顺序 {#read-plasmid}

打开一张用 `coord_circular()` 绘制的陌生实验室载体图谱时，按下面五个地标依次扫读最为高效：

1. **载体名称与精确总长（`geom_seq_label_circle_center()`）：** 先确认总长度（如 `pUC19` 为 `2,686 bp`、`pETDuet-1` 为 `5,420 bp`），再心算插入片段占比。
2. **原点接缝（`1 / L`）与旋转方向：** 确认刻度沿顺时针（`ggchord` 默认）还是逆时针递增，确保启动子上下游方向读数无误。
3. **复制起点与抗性筛选标记：** 先定位 `ori` 与 `AmpR`/`KanR` 箭头建立全局参照系，再细看克隆插入区。
4. **编码框与调控元件的链极性：** 同时结合箭尖指向（顺时针 `+` / 逆时针 `-`）与颜色辨认转录方向，而非只靠色块猜测。
5. **酶切位点与测序引物（详见 `3.6.5`）：** 检查单酶切位点（`EcoRI`、`BamHI`、`HindIII`）与测序引物（`M13 fwd` / `M13 rev`）是否准确夹住多克隆位点！

## 为实验室沉淀一份可复用的标准质粒模板 {#lab-template}

如果课题组需要为同一克隆系列的数十种构建质粒出图，请把**原始序列数据**（由 `read_fasta_lengths(..., keep_sequence = TRUE)` 或 `read_genbank()` 读入）与**统一视觉模板**彻底分开：在轻量辅助函数里固化 `Origin`/`Resistance`/`Marker`/`Promoter` 标准配色、双链轨道厚度（`1.4–1.6 mm`）以及 `theme_ggchord_plasmid()`。每当拿到新构建载体，几秒钟就能输出风格高度一致的发表级质粒图！
