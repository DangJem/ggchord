**绘图实战**汇集使用 ggchord 绘制的完整、可复现科研图形案例，数据来自公开序列记录、开源软件包示例数据集以及已发表研究工作。每个案例都明确记录原始出处、坐标单位与区间约定、数据整理步骤、可独立运行的 R 脚本以及复现等级（`R1` 原始可重跑输入、`R2` 同一研究对象采用重算或更新后的公开记录，或 `R3` 参考设计或明确标注的模拟数据）。

## 科研实战案例 {#scientific-cases}

以下可复现工作流将开源基因组学公开数据集与经典科研图形范式转换为分层 ggchord 语法：

- **宏共线性、遗传图谱、PAF 比对与群体遗传**：[三物种被子植物宏共线性](practice-ternary-synteny.md)（*Amborella*–葡萄–*Liriodendron*，`RIdeogram` / *Nature Plants* 2019）、[向日葵遗传连锁图谱比较](practice-genetic-linkage-map.md)（连续 `cM`，`syntR` / *Mol Ecol Resour* 2020）、[鹅掌楸 Fst 与 Pi 多轨群体遗传景观](practice-liriodendron-popgen.md)、[三性状环形 GWAS 曼哈顿图](practice-gwas-manhattan.md)（Pig 60K，`rMVP`）与 [双基因组 PAF 点阵、共线性与覆盖度多视图](practice-paf-multiview.md)（`pafr` / `D-GENIES` 风格）。
- **微共线性、基因簇、泛基因组 PAV、细胞器与转录本/蛋白架构**：[六个内源病毒基因组微共线性与多轨比较](practice-virophage-microsynteny.md)（`gggenomes` / *eLife* 2021）、[真菌 burnettramic acid 生物合成基因簇比较](practice-bgc-clusters.md)（`clinker` / *Bioinformatics* 2021）、[泛基因组三态基因存在/缺失（PAV）矩阵](practice-pangenome-pav.md)（`Present` / `Absent` / `NA`）、[人类线粒体基因组（rCRS）](practice-human-mtdna.md)（`NC_012920.1`）、[人类 SOD1 多转录本结构与剪接连接](practice-transcript-isoforms.md)（`ggtranscript` / *Bioinformatics* 2022）、[人类 PKNOX1 分段内含子压缩](practice-intron-compression.md)（`interval_scale`）、[人类 CTCF 结合位点与反向互补序列 Logo](practice-ctcf-motif.md)（`JASPAR MA0139.1`）、[大肠杆菌 CRP 有符号结合能序列 Logo](practice-signed-logo.md)（`Logomaker` / *PNAS* 2010）与 [人类 BRCA2 与 PKA 的 Pfam 结构域架构](practice-protein-domains.md)（`InterPro` / `Pfam`）。
- **拷贝数、重复矩阵与剪接弧**：[拷贝数分段与 BAF 多轨图](practice-cnv-segments.md)（`CNVkit` / `CNVpytor` 风格，`R3`）、[串联与倒位重复窗口相似度矩阵](practice-repeat-dotmatrix.md)（`ModDotPlot` / `StainedGlass` 风格，`R2`），以及[可变剪接外显子跳跃与双向剪接弧](practice-splice-sashimi.md)（`ggsashimi` 风格，`R3`）。

## 旗舰图 {#flagships}

以下十幅原样迁入的旗舰图完整展示了 ggchord 的七套坐标系（`coord_chord()`、`coord_collinear()`、`coord_spokes()`、`coord_sankey()`、`coord_circular()`、`coord_dotplot()`、`coord_grid()`）及多面板 `ggchord_fusion()` 组合。每页均包含完整数据集说明、分步图层构建过程与可独立运行的完整代码。

{{case-gallery}}

## 质粒图案例 {#plasmid-maps}

环形质粒图谱涵盖十三张常用细菌、哺乳动物、植物与 CRISPR 载体——既包括 `pSB1C3`、`pUC19`、`pBR322` 等紧凑克隆骨架，也包括 `pETDuet-1`、`pTRIPZ`、`pSpCas9(BB)-2A-GFP (PX458)` 等密集多表达盒载体。前往[质粒图案例目录](plasmid-catalog.md)可横向浏览全部十三条参考载体。

## 科研工作流规范 {#workflow-standards}

所有纳入**绘图实战**的新案例均遵循四项准则：

- **公开可追溯输入**：明确标注公开登录号、软件包数据集或论文表格来源，以及对应的坐标体系（`bp`、`aa`、比对列或窗口坐标）与许可条款。
- **分析与绘图分离**：ggchord 消费预先计算好的比对、区间、信号与注释表，不在绘图图层内隐式运行序列比对或统计推断。
- **明确复现等级**：清晰标明案例属于原始输入重绘（`R1`）、同一真实对象采用更新或重算公开记录（`R2`），还是基于模拟教学数据的版式示例（`R3`）。
- **独立可执行**：每幅图形均可由对应独立 R 脚本直接重建，无需手工后期修图。
