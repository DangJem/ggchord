在真实科研项目中，我们往往从磁盘上的 GFF3 与 BLAST/PAF 文件起步，有时需要比较以氨基酸（`aa`）为单位的蛋白结构域，借助分面横向对比不同一致性层级，并在投稿前于精确的期刊印刷尺寸下完成碰撞诊断与坐标核验。

作为本章收尾实战，这一节把 `coord_collinear()` 的四条完整工程工作流串联在一起。

## 直接从 GFF3 与 BLAST 文件构建线性共线性图 {#from-files}

`ggchord` 在 `inst/extdata/tutorial/` 内置了真实的噬菌体注释与比对文件。**`read_gff3(path, feature_types = "CDS")`** 返回规范的 `ggchord_feature_df`，**`read_blast(path)`** 返回规范的 `ggchord_link_df`，自动把反向命中归一化为升序并保留 `strand` 与 `strand2`。正因结构契约完整，`geom_link_ribbon()` 与 `geom_gene()` 只需书写视觉映射：

{{example:collinear-from-files}}

## 以原生氨基酸单位（`aa`）比较蛋白结构域 {#protein}

线性共线性图同样适合展示蛋白结构域与同源多肽。提供氨基酸（`aa`）单位的全长和区间，在 `geom_seq_arrow()` 上显式设置 **`domain_type = "cell"`**，并用 `scale_seq_continuous("Position (aa)")` 标明单位：

{{example:collinear-protein-aa}}

切勿在未做显式坐标投影（如 `project_ggchord_features()` / `project_ggchord_links()`）的前提下，把 `bp` 与 `aa` 混画在同一面板里。

## 用 `facet_wrap()` 按相似度层级分面比较 {#facets}

得益于 `ggchord` 对标准 `ggplot2` 语法的原生继承，**`facet_wrap(~tier)`** 可以轻松将高一致性核心同源（`>= 90%`）与较弱匹配（`< 90%`）拆分到左右面板，同时锁定每条基因组行的相对位置：

{{example:collinear-facets}}

若分面图中同时挂载了定量轨带，跨分面直接比较峰高时用 `scale_for(..., by = "shared")`，各分面量级悬殊时则用 `by = "panel"`。

## 导出前执行布局测量、诊断与坐标反查 {#diagnose}

投稿前请在目标印刷尺寸（如 `160 × 100 mm`，PDF 设备）下调用 **`measure_ggchord_layout()`** 执行一次实测求解。随后将同一份快照复用于 **`diagnose_ggchord()`**（碰撞与溢出审计）和 **`map_ggchord_position()`**（使用 **`source_seq_id`** 与 **`source_position`** 正反查坐标）：

{{example:collinear-diagnose-query}}

直接读取核验输出：

- **`issues = 0`**：在 `160 × 100 mm` 下没有任何文字重叠、丢弃或越界。
- **`mapped`**：准确返回 `A` 的 `30 bp` 与 `B` 的 `40 bp` 对应的归一化画布坐标（`x`、`y`）及状态 `status = "available"`。

## 可复现线性共线性脚本的四段式模板 {#template}

将每份生产级共线性脚本整理为以下四个清晰区块，哪怕半年后审稿人要求调整色标或调换菌株行序，也能在数秒内精准修改：

1. **载入包与规范读取器：** 显式加载 `ggchord` 与 `dplyr`，指向受版本管理的原始 GFF3/BLAST/PAF 文件路径，统一经由 `read_gff3()`、`read_blast()` 或 `read_paf()` 读入，不在绘图层内部手工重命名外部表头。
2. **显式筛选与稳定主键：** 并行保留 `raw_hits` 与 `clean_hits`，用 `paste(seq_id, start, end, strand, sep = "_")` 或 GFF3 基因座编号构造确定性 `feature_id`，并在筛选前后打印行数，确保图注统计真实可追溯。
3. **模块化图对象（`p`）：** 将 `layout_sequences()`、几何层（`geom_link_ribbon()`、`geom_seq_arrow()`、`geom_gene()`）、标签层、`scale_for()` 局部标度、`annotation_seq_scalebar()`、`coord_collinear(fit = "labels", clip = "off")` 与 `theme_ggchord_publication()` 逐行清晰叠加。
4. **单次实测质检快照与定稿导出：** 在脚本顶部将 `WIDTH`、`HEIGHT`、`UNITS = "mm"` 与 `DPI` 定义为命名常量，统一传给 `measure_ggchord_layout()`（复用同一快照运行 `diagnose_ggchord()` 与 `map_ggchord_position()`）、`view_ggchord()` 和 `ggsave()`，确保质检报告与最终导出 PDF 描述完全同一张物理图。

### 跨平台字体与单位一致性

若团队在 macOS、Linux 与 Windows 之间协作复现，建议导出时统一使用 `grDevices::cairo_pdf` 或 `ragg::agg_png` 并指定通用无衬线字体族，保证不同操作系统上的刻度宽度、换行长度与肘形引线几何高度一致。在补充材料仓库中同步记录当时的 `ggchord` 版本号（`sessionInfo()`），便于长期复核。

### 将共线性图无缝嵌入多视图综合排版

每个 `coord_collinear()` 图对象都可以直接与环形图、弦图、序列点阵图或局部碱基网格一同并入 **`ggchord_fusion()`** 组建多面板出版图（详见后续 Fusion 多视图组合章节）。只要提前为关键图层配好唯一 `id` 与显式 `scale_for()`，单图脚本无需重构即可直接升级为跨视图综合图。

## 规范读取器速查与投稿导出四步清单 {#export-checklist}

| 原始格式 | 读取器函数 | 返回规范类 | 关键说明 |
| --- | --- | --- | --- |
| GFF3 注释 | `read_gff3(path, feature_types = "CDS")` | `ggchord_feature_df` | 在入口精确筛出所需特征类型 |
| BLAST 制表符 | `read_blast(path)` | `ggchord_link_df` | 自动归一化反向命中为升序区间 |
| PAF（`minimap2`） | `read_paf(path)` | `ggchord_link_df` | 保留查询与目标链向元数据 |
| GenBank（`.gb`/`.gbk`） | `read_genbank(path)` | 序列与特征组合 | 可选 `GGCHORD_PYTHON`（Biopython）解析 |

1. **锁定预览与导出尺寸：** 先用 `view_ggchord(width = 180, height = 110, units = "mm")` 预览，再用完全相同的宽高与单位调用 `ggsave()`。
2. **出版图优先矢量格式：** 使用 `grDevices::cairo_pdf` 或 SVG 确保刻度、箭头与文字锐利清晰；幻灯片与网页预览使用 `300–600 dpi` 白底 PNG（`ragg::agg_png`）。
3. **随脚本归档筛选口径：** 将 `raw_hits`、`clean_hits` 与精确阈值一并纳入版本管理，方便审稿复核时一键重现。
4. **无缝接入多视图组合：** 任何完成的 `coord_collinear()` 图对象都能直接与弦图、点阵图或局部放大视图并入 `ggchord_fusion()`。

## 真实文件、分面与质检工作流的五个高频排错点 {#workflow-troubleshoot}

从简洁教学表切换到真实磁盘文件时，以下五个细节最容易在多人协作或投稿返修中引发意外：

- **表格软件擅自剥离版本号或改写基因名：** 绝不要用 Excel 打开再另存带 `.1` / `.2` 后缀的 BLAST 或序列长度表——始终直接通过 `read_blast()` 与 `read_gff3()` 从纯文本 TSV/GFF3 读取原始记录。
- **GFF3 注释与参考全长版本不匹配：** 若 `read_gff3()` 读出的某条特征 `end` 略微超过 `length`，请立刻核查注释文件与 FASTA 全长表是否来自同一版基因组组装，切勿盲目截断坐标。
- **在 `map_ggchord_position()` 中写错列名：** 针对实测布局快照（`measure_ggchord_layout()`）做正反坐标查询时，务必使用精确的规范列名 `source_seq_id` 与 `source_position`，并检查返回的 `status` 列是否为 `"available"`，确认每个目标位点都解析成功。
- **分面图未显式声明轨带纵轴共享方式：** 在 `facet_wrap()` 分面图中叠加定量轨带时，提前想清读者是要跨面板直接对比绝对高度（`by = "shared"`）还是各面板独立放大（`by = "panel"`），并在图注里简短说明，避免误导跨分面比较。
- **用低分辨率截图替代矢量 PDF 投稿：** 截图在期刊清样缩放时会立刻导致刻度数字与肘形引线发虚。始终把矢量 PDF（`cairo_pdf`）或 SVG 作为权威投稿产物，并用同一份脚本与同一组尺寸常量同步生成 `300–600 dpi` 白底 PNG 预览。当你养成把读取器、筛选统计、模块化绘图、单次实测质检与矢量导出串进同一份干净脚本的习惯后，不仅能稳定产出发表级共线性图谱，还能在任何审稿复核与跨平台复现中做到有据可查、一步到位。

## 蛋白质结构域与多源证据协同实战要点 {#workflow-protein-tips}

当使用 `coord_collinear()` 比较蛋白结构域（`domain_type = "cell"`）时，BLASTP 或 HMMER 输出的坐标天然以氨基酸残基计数。请在序列登记表与 `geom_seq_arrow()` 上同时显式声明 `domain_type = "cell"`，在标尺标题中写明 `"Position (aa)"`，并用 `geom_feature()` 配合 `position_lanes()`（或用 `position_follow()` 嵌套催化基序）整齐呈现 Pfam / InterPro 结构域块。

若审稿人希望同时对照上游核酸操纵子与下游蛋白结构域，最严谨优雅的做法是在同一份脚本里分别构建一张 `bp` 单位图和一张 `aa` 单位图（各自使用 `coord_collinear()`），再通过 `ggchord_fusion()` 并排组合展示——绝不把两种互不兼容的分子单位混塞进同一条标尺上。

### 留存轻量质检摘要便于数月后无痛返修

导出最终 PDF 时，顺手把 `diag$issues` 的碰撞计数与 `map_ggchord_position()` 的坐标核验输出一并打印到运行日志中。数月后返修论文只需微调图例文字或换用期刊推荐色板时，重跑一次脚本即可立刻确认在 `160 × 100 mm` 印刷尺寸下所有标签与引线依然零重叠、零越界，真正把“可复现出版绘图”落到实处。记住核心工程信条：原始文件只读入不篡改，筛选条件显式写进脚本，布局测量与正式导出共用同一套物理尺寸常量——这正是高水准生物信息学可视化区别于一次性手工拼图的根本所在，也能让你在多年后的复核与协作中随时精准重现每一幅成图。
