从十三条完整环形参考中任选一条。表中依次列出全长、区间特征数、独立参考引物数和所选限制性位点记录数。末列按切口边界去重计数。

<a id="inputs"></a>

## 选择参考序列 {#inputs}

| 参考序列 | 全长（bp） | 特征 | 参考引物 | 位点记录 | 不同位置 |
| --- | ---: | ---: | ---: | ---: | ---: |
| [pSB1C3](#catalogpsb) | 2070 | 7 | 2 | 38 | 33 |
| [pUC19](#catalogpuc) | 2686 | 9 | 0 | 39 | 33 |
| [pBR322](#catalogpbr) | 4361 | 6 | 0 | 47 | 42 |
| [pBluescript II SK(+)](#catalogblue) | 2961 | 14 | 0 | 48 | 42 |
| [pET-28a(+)](#catalogpet) | 5369 | 16 | 0 | 51 | 45 |
| [pETDuet-1](#catalogduet) | 5420 | 20 | 5 | 58 | 54 |
| [pDONR221](#catalogdonr) | 4761 | 11 | 0 | 47 | 42 |
| [pcDNA3.1(+)](#catalogpcdna) | 5428 | 13 | 0 | 51 | 47 |
| [pTRE-Tight-BI](#catalogtre) | 2856 | 15 | 0 | 47 | 44 |
| [pTRIPZ](#catalogtripz) | 13320 | 33 | 0 | 38 | 35 |
| [pCAMBIA1300](#catalogcambia) | 8959 | 17 | 0 | 42 | 37 |
| [pEarleyGate 201](#catalogearley) | 11779 | 21 | 0 | 39 | 37 |
| [pSpCas9(BB)-2A-GFP (PX458)](#catalogcas) | 9288 | 19 | 0 | 4 | 4 |

每张完整图都有独立的 R 下载脚本。脚本从 `flagship_circular_example$references` 选取参考，使用同一份[绘图配方](../../inst/examples/plasmid-map.R)。普通图按 10 × 8 英寸、110 dpi 绘制，pETDuet-1 按 11 × 9 英寸、110 dpi 绘制。[输入校验和](../../data-raw/flagship-data-sources.tsv)与[选取规则](../../data-raw/generate_flagship_data.R)可用于核对图集的来源。

读圈外酶名时，沿引线找到上链切口边界；上链未知时使用下链切口边界。绘图配方合并同一边界的酶名，并保留各条来源记录的位点 ID。各参考所保存的筛选方案决定位点的选取，pETDuet-1 使用记录中识别长度至少六个碱基的单切酶筛选方案。

<a id="catalogpsb"></a>

## pSB1C3 {#catalogpsb}

分别追踪两条独立参考引物的注释。它们的方向与 bp 跨度可同 33 个切口边界标签分开读取。

{{example:map-psb}}

<a id="catalogpuc"></a>

## pUC19 {#catalogpuc}

对照 lacZα 箭头与圆形坐标轴。[pUC19 完整案例](case-circular.md)逐步解读同一幅图中的九条特征及 33 个切口边界标签。

{{example:case-circular}}

<a id="catalogpbr"></a>

## pBR322 {#catalogpbr}

六条区间之间留出的位置便于将骨架刻度与圈外文字对照。47 条所选位点记录对应 42 个不同的边界位置。

{{example:map-pbr}}

<a id="catalogblue"></a>

## pBluescript II SK(+) {#catalogblue}

先在圆心读取参考全长，再从外侧文字沿引线回到环上。文字为便于阅读而留出的距离可以与来源切口之间的距离不同。

{{example:map-blue}}

<a id="catalogpet"></a>

## pET-28a(+) {#catalogpet}

读取短区间时沿文字引线回到相应轨道，来源表分别保留十六个特征各自的起点与终点。

{{example:map-pet}}

<a id="catalogduet"></a>

## pETDuet-1 {#catalogduet}

较宽的 11 × 9 英寸画布容纳二十条特征、五条参考引物和 54 个带标签的切口边界。本图集使用 58 条所选位点记录，README 的密集型 pETDuet-1 示例单独选用了 139 条。

{{example:map-duet}}

<a id="catalogdonr"></a>

## pDONR221 {#catalogdonr}

先读内侧轨道上的区间，再看圈外的 42 个切口位置。切口边界重合的酶名会共用一条标注。

{{example:map-donr}}

<a id="catalogpcdna"></a>

## pcDNA3.1(+) {#catalogpcdna}

十三条区间特征与 51 条限制性位点记录采用不同的位置类型。即使多个位点共用圈外文字，上表仍逐条统计来源记录。

{{example:map-pcdna}}

<a id="catalogtre"></a>

## pTRE-Tight-BI {#catalogtre}

找到标有双向 TRE 启动子的区间，将记录中的链向与显示形状对照，并在参考刻度上分别定位区间两端。

{{example:map-tre}}

<a id="catalogtripz"></a>

## pTRIPZ {#catalogtripz}

33 条区间中有多个名称要共同排布。脚本按特征 ID 为 tet operator 选用圈外标签，沿引线可以回到原轨道上对应的区间。

{{example:map-tripz}}

<a id="catalogcambia"></a>

## pCAMBIA1300 {#catalogcambia}

用 8,959 bp 骨架刻度定位一个特征标签，再从邻近的圈外酶名沿引线回到切口。两类注释即使在页面上接近，也可能对应不同类型的来源位置。

{{example:map-cambia}}

<a id="catalogearley"></a>

## pEarleyGate 201 {#catalogearley}

在名称密集的扇区中，逐条追踪短引线以识别本体。即使极短区间在当前尺寸上仅占很小的标记，来源分段的端点与链向仍可查阅。

{{example:map-earley}}

<a id="catalogcas"></a>

## pSpCas9(BB)-2A-GFP (PX458) {#catalogcas}

此图选中的四条限制性位点记录占据四个边界，可见注释名主要来自十九条区间特征。可与 pETDuet-1 更密集的圈外文字分布对照。

{{example:map-cas}}

[绘制单序列骨架](circular.md) · [解读 pUC19 图层](case-circular.md)
