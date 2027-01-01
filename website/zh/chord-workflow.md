前面的小节多采用随包示例表或简短教学表来聚焦单一概念。但在真实科研工作中，我们通常从磁盘上的生物信息学文件（如 GFF3 注释、BLAST 制表符结果）起步，有时还需要绘制以氨基酸（`aa`）为单位的蛋白弦图、借助分面横向比较不同相似度层级，并在投稿前对物理排版与坐标进行定量质检。

作为本章的收尾实战，这一节用 `ggchord` 随包附带的真实文件把这四条工程工作流完整串联起来。

## 直接从 GFF3 与 BLAST 文件绘制弦图 {#from-files}

`ggchord` 的 `inst/extdata/tutorial/` 目录内置了真实的噬菌体注释与比对文件。**`read_gff3()`** 读入编码区注释（`feature_types = "CDS"`），**`read_blast()`** 读入标准 12 列 BLAST 输出——两者均返回规范 S3 表（`ggchord_feature_df` 与 `ggchord_link_df`），自动把反向比对端点整理为升序并完好保留真实链向 `strand` 与 `strand2`。

正因表格已携带完整结构契约，`geom_link_ribbon()` 与 `geom_gene()` 只需书写视觉美学映射（`fill = identity_pct` 与 `fill = strand`）：

{{example:chord-from-files}}

可以看到整条流水线极其干净紧凑：零手工列名重命名、零繁琐的链向翻转处理，直接从磁盘读出文件即可完成 `MT108731.1` 与 `MT118296.1` 的高质量比较图。

## 绘制原生氨基酸单位（`aa`）的蛋白质弦图 {#protein}

弦图绝不仅限于核酸序列。比较蛋白结构域或同源多肽区段时，只需提供以氨基酸（`aa`）计量的全长和区间表，并在 `geom_seq_arrow()` 上显式声明 **`domain_type = "cell"`**，声明一基闭区间残基坐标：

{{example:chord-protein-aa}}

切勿在未做显式坐标投影（如 `project_ggchord_features()` / `project_ggchord_links()`）的情况下，把 `bp` 与 `aa` 混画到同一张弦图面板里。同时通过 `scale_seq_continuous("Position (aa)")` 明确标出轴单位，能让读者一目了然。

## 用 `facet_wrap()` 按相似度层级分面比较 {#facets}

得益于 `ggchord` 对标准 `ggplot2` 语法的原生继承，你可以直接用 **`facet_wrap()`** 把连带拆分成多个子面板——例如将高一致性核心同源（`>= 90%`）与较远缘匹配（`< 90%`）分开展示，同时在两个面板中保持四条骨架位置完全一致：

{{example:chord-facets}}

分面有效消除了浅色弱同源连带与醒目核心区块之间的视觉干扰。若分面图中同时挂载了定量轨带，记住 `scale_for(..., by = "shared")` 会锁定跨分面 Y 轴范围以便直接对比峰高，而 `by = "panel"` 则允许各分面独立训练自身纵轴。

## 常用生物信息学格式规范读取器速查 {#readers}

`ggchord` 刻意将文件解析与绘图严格分离：`geom_*()` 图层绝不隐式读取磁盘文件、运行比对程序或猜测外部表头。每份可复现脚本都应从对应的规范读取器起步，一次性确立升序闭区间、真实链向 `strand` / `strand2` 与 S3 来源类别：

| 原始文件格式 | 推荐读取器 | 返回规范类别 | 核心说明 |
| --- | --- | --- | --- |
| GFF3 注释 | `read_gff3(path, feature_types = "CDS")` | `ggchord_feature_df` | 在入口精确筛出所需类型（如 `"CDS"`、`"gene"`、`"tRNA"`） |
| BLAST 制表符（`outfmt 6`） | `read_blast(path)` | `ggchord_link_df` | 自动把反向命中归一化为升序 `start <= end` 并保留 `strand2 = "-"` |
| PAF（`minimap2`） | `read_paf(path)` | `ggchord_link_df` | 保留查询与目标比对区间及真实链向 |
| GenBank（`.gb`/`.gbk`） | `read_genbank(path)` | 序列与特征组合对象 | 通过可选 `GGCHORD_PYTHON`（Biopython）解析完整注释 |

### 守住分子单位（`bp` 与 `aa`）与分面标度一致性

- **绝不静默混用坐标单位：** 核酸碱基（`bp`）与蛋白残基（`aa`）处于完全不同的物理尺度。绘制蛋白弦图时请在骨架层显式声明 `domain_type = "cell"`（`geom_seq_arrow(domain_type = "cell")`），并用 `scale_seq_continuous("Position (aa)")` 标明单位，防止读者误把残基编号读成碱基位置。
- **分面轨带有意识选择 `by = "shared"` 或 `by = "panel"`：** 在 `facet_wrap()` 下，跨分面比较相同信号的绝对高低时使用 `scale_for(..., by = "shared")` 锁定统一纵轴；若各分面信号跨越多个数量级，则显式使用 `by = "panel"` 允许各面板独立训练范围。

## 投稿导出前的四步自检清单 {#export-checklist}

将弦图定稿上传期刊系统前，请在同一份绘图脚本中完成以下四项核验：

1. **预览尺寸与导出尺寸严格一致：** 先用 `view_ggchord(width = 180, height = 140, units = "mm")` 检查排版，再以*完全相同的* `width`、`height`、`units` 调用 `ggsave()`，确保所有以毫米计量的标签、引线、箭头头部与骨架粗细毫厘不差。
2. **线条类出版图优先导出矢量格式：** 期刊投稿首选 **PDF**（`ggsave("chord.pdf", ..., device = grDevices::cairo_pdf)`）或 **SVG**，确保刻度、箭头与文字在任意放大倍数下依然锐利；幻灯片、网页与补充预览则选用 **300–600 dpi 白底 PNG**（`bg = "white"`）。
3. **在目标尺寸下跑一次 `diagnose_ggchord()`：** 直接核对 `issues == 0`（或逐项检查被标记的碰撞/裁切条目），不要只凭 IDE 小预览窗的目视印象判断拥挤程度。
4. **把原始读取与筛选阈值一并纳入版本管理：** 在脚本中清晰保留 `raw_links`、`clean_links` 与 `read_*()` 调用，日后审稿人追问为何省略某条短比对或裁剪了某段窗口时，数秒即可精准回溯。

## 真实科研弦图脚本的四段式可复现模板 {#template}

一份经得起返修检验的绘图脚本，哪怕半年后审稿人要求微调色条或调换样本顺序，也应该能在十秒内定位改动点。建议将每份生产级弦图脚本组织为清晰的四段结构：

1. **载入包与原始文件路径：** 显式加载 `ggchord` 与 `dplyr`，指向真实的 GFF3/BLAST/PAF 路径（避免依赖临时散落文件），统一使用 `read_gff3()`、`read_blast()` 或 `read_paf()` 规范读入。
2. **显式筛选与稳定键构建：** 生成确定性 `feature_id`，写明长度与一致性筛选阈值，同时保留 `raw_links` 与 `clean_links` 两个对象以便随时核对样本量与过滤比例。
3. **模块化构建图对象（`p`）：** 将 `layout_sequences()`、各几何层（`geom_link_ribbon()`、`geom_seq_arrow()`、`geom_gene()`）、标签层、`scale_for()` 局部标度、`coord_chord(fit = "labels")` 与 `theme_ggchord_publication()` 逐行清晰叠加。
4. **实测质检与定稿导出：** 先调用 `measure_ggchord_layout()` 采集一次目标印刷尺寸快照，确认 `diagnose_ggchord()` 无碰撞越界，再以完全相同的 `width`、`height`、`units` 调用 `ggsave()` 输出矢量 PDF/SVG。

### 将弦图无缝并入多视图组合图

由于每个 `ggchord` 图对象都遵循标准的图层独立性契约，绘制完成的弦图无需重写代码，就能直接与共线性条带图、序列点阵图或局部比对放大视图一同传入 **`ggchord_fusion()`** 组建多面板出版图（详见后续 Fusion 多视图组合章节）。只要提前为关键图层配齐唯一 `id` 与显式 `scale_for()`，单图脚本就能零痛感升级为跨视图综合图。

## 导出前执行布局测量、诊断与坐标反查 {#diagnose}

在把最终 PDF 插入论文稿件前，请务必在目标印刷尺寸下核验是否存在碰撞或裁切，并确认任意生物坐标在最终画布上的精确位置。

调用 **`measure_ggchord_layout()`** 会在 `160 × 110 mm`（PDF 设备）下执行一次物理求解。随后可将这份实测快照直接复用于 **`diagnose_ggchord()`**（碰撞与溢出审计）和 **`map_ggchord_position()`**（在 `"source"`、`"local"` 与 `"display"` 空间之间精确正反查坐标）：

{{example:chord-diagnose-query}}

直接对照控制台输出：

- **`issues = 0`**：在 `160 × 110 mm` 目标尺寸下没有任何文字重叠、丢弃或越界。
- **`mapped`**：准确返回 **A** 上 `30 bp` 与 **B** 上 `40 bp` 对应的归一化面板坐标（`x`、`y`）及状态 `status = "available"`。

由于测量、诊断、反查共享完全同一份物理布局快照，只要随后使用 `ggsave(..., width = 160, height = 110, units = "mm")` 导出，就能严格保证质检报告与最终 PDF 描述的是同一张图。更实用的是，每当你调整 `start_angle`、标签折行宽度 `wrap` 或期刊导出尺寸时，重新执行这两行检查只需不到一秒，就能在稿件 PDF 发出前自动拦住隐蔽的撞字与边缘裁切问题，把返工成本降到最低。若要将整套代码附在论文补充仓库中供他人复现，建议把导出图尺寸（`width`、`height`、`units`）与 `dpi` 统一设为脚本顶部的命名常量，让 `measure_ggchord_layout()` 与 `ggsave()` 永远锁定同一物理画布，同时记录 `sessionInfo()`（或 `ggchord` 版本号）与关键筛选阈值，便于日后长期复核。若跨 macOS、Linux 或 Windows 团队协作，优先指定 `ragg::agg_png` 或 `grDevices::cairo_pdf` 并统一常见无衬线字体族，确保不同系统与图形后端上的刻度宽度、换行长度、图例间距与肘形引线几何高度一致，彻底消除跨平台导出排版漂移。
