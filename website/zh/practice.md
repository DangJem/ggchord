**绘图实战**汇集使用 ggchord 基于公开序列记录、开源包示例数据与已发表科研论文绘制的完整可复现图形。每个案例均清晰记录数据出处、坐标单位与区间规范、数据整理步骤、可独立运行的 R 代码以及复现等级（`R1` 原始可运行输入、`R2` 同一生物对象但使用更新或重算公开记录、`R3` 设计示范或显式标注的模拟教学数据）。

## 真实科研实战案例 {#scientific-cases}

以下二十三个可复现工作流横跨五大科研主题，将真实开放数据与经典基因组图形设计转化为分层的 ggchord 语法：

- **共线性、结构重排与遗传图谱**：[三物种被子植物宏共线性](practice-ternary-synteny.md)（无油樟–葡萄–鹅掌楸，`RIdeogram` / *Nature Plants* 2019）、[多尺度结构变异与断点放大融合图](practice-sv-rearrangement.md)（全基因组结构变异总览与 `fusion_magnify_manual()` 断点放大）、[向日葵遗传连锁图谱比较](practice-genetic-linkage-map.md)（连续 `cM` 坐标，`syntR` / *Mol Ecol Resour* 2020）以及[成对 PAF 点阵、共线性与覆盖度多视图](practice-paf-multiview.md)（`pafr` / `D-GENIES` 风格）。
- **基因簇、泛基因组与细胞器环图**：[六个内源病毒基因组微共线性](practice-virophage-microsynteny.md)（`gggenomes` / *eLife* 2021）、[真菌 burnettramic acid 生物合成基因簇比较](practice-bgc-clusters.md)（`clinker` / *Bioinformatics* 2021）、[泛基因组三态基因存在-缺失矩阵](practice-pangenome-pav.md)（`Present` / `Absent` / `NA`）、[拟南芥叶绿体四分体环形基因组](practice-arabidopsis-chloroplast.md)（四分体 `NC_000932.1`、GC% 与 GC 偏斜率及 `IRb`-`IRa` 连接带）以及[人类线粒体基因组（rCRS）](practice-human-mtdna.md)（`NC_012920.1`）。
- **染色体模式图、GWAS 与定量轨带**：[人类 GRCh38 染色体条带模式图](practice-human-ideogram.md)（UCSC `cytoBandIdeo` Giemsa 条带、对顶三角形着丝粒与地标棒棒糖位点）、[鹅掌楸 Fst 与 Pi 群体遗传多轨图](practice-liriodendron-popgen.md)、[三性状环形 GWAS 曼哈顿图](practice-gwas-manhattan.md)（Pig 60K，`rMVP`）以及[拷贝数分段与 BAF 多轨图](practice-cnv-segments.md)（`CNVkit` / `CNVpytor` 风格，`R3`）。
- **转录本、表观调控与多面板融合**：[人类 SOD1 转录本异构体与剪接连接](practice-transcript-isoforms.md)（`ggtranscript` / *Bioinformatics* 2022）、[人类 PKNOX1 分段内含子压缩](practice-intron-compression.md)（`interval_scale`）、[可变外显子跳跃与双向剪接弧线](practice-splice-sashimi.md)（`ggsashimi` 风格，`R3`）、[增强子峰至靶基因的图层要素几何锚定](practice-peak-to-gene.md)（GRCh38 `HBB` LCR ENCODE cCRE 与 DNase 簇 + `geom_link_line(layer, layer2)`）以及[系统发育树、基因簇共线性与热图三联拼接](practice-phylo-cluster-fusion.md)（`layout_fusion_grid(align_rows = ...)`）。
- **重复矩阵、多序列比对、蛋白结构域与 Logo**：[串联与倒位重复相似度矩阵](practice-repeat-dotmatrix.md)（`ModDotPlot` / `StainedGlass` 风格，`geom_dotplot_rect()`，`R2`）、[RNA 多序列比对与二级结构配对弧](practice-rna-msa-arcs.md)（Rfam `RF00005` tRNA 种子比对与 `21` 对嵌套 `SS_cons` 三叶草配对弧）、[人类 BRCA2 与 PKA 的 Pfam 结构域架构](practice-protein-domains.md)（原生 `aa` 坐标）、[人类 CTCF 结合基序与反向互补 Logo](practice-ctcf-motif.md)（`JASPAR MA0139.1`）以及[大肠杆菌 CRP 有符号结合能 Logo](practice-signed-logo.md)（`Logomaker` / *PNAS* 2010，`geom_logo(method = "weight")`）。

## 旗舰图 {#flagships}

以下十幅原样迁入的旗舰案例全面覆盖 ggchord 的全部七大坐标系（`coord_chord()`、`coord_collinear()`、`coord_spokes()`、`coord_sankey()`、`coord_circular()`、`coord_dotplot()` 与 `coord_grid()`）及 `ggchord_fusion()` 多面板组合。每页均包含完整数据概览、分步图层构建说明与可独立运行的完整代码。

{{case-gallery}}

## 质粒图案例 {#plasmid-maps}

环形质粒图谱涵盖十三种常用细菌、哺乳动物、植物与 CRISPR 载体——从紧凑的克隆骨架（如 `pSB1C3`、`pUC19`、`pBR322`）到密集的多表达盒载体（如 `pETDuet-1`、`pTRIPZ`、`pSpCas9(BB)-2A-GFP (PX458)`）。点击[质粒图谱目录](plasmid-catalog.md)可并排浏览全部十三种质粒。

## 科研实战规范 {#workflow-standards}

每一篇纳入**绘图实战**的新案例均遵循四项统一约束：

- **开放输入可追溯**：显式标注原始公开登录号、开源包数据集或发表论文数据表，并写明坐标域（`bp`、`aa`、`cM`、比对列或窗口坐标）与授权协议。
- **分析与绘图解耦**：ggchord 消费预先完成的比对、区间、定量信号与注释表，不在绘图图层内隐式运行序列比对或统计推断。
- **明确标注复现等级**：清晰区分原始可重跑输入（`R1`）、同一生物对象但采用更新或重算公开记录（`R2`）以及基于合成教学数据的视觉设计示范（`R3`）。
- **独立可复现执行**：每幅图形均可由对应独立 R 脚本直接重新生成，无需手工后期修图。
