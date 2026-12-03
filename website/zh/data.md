选表时先问一行代表什么。参考表的一行是一条完整序列。特征、信号与字符各占据参考上的位置；连接要在两端分别定位。以下记录来自随包噬菌体比较、注释和 pUC19 信号。

## 声明完整参考 {#fields}

<div class="field-definitions">

| 字段 | 需求 | 含义 |
| --- | --- | --- |
| `accver` | 必需 | 序列的完整标识；来源给出登录号版本时一并保留。 |
| `length` | 必需 | 参考序列全长，采用声明的单位。 |
| `sequence_unit` | 原生蛋白坐标需要 | `"aa"` 按氨基酸计数；核酸默认单位为 `"bp"`。 |

</div>

| accver | 全长（bp） |
| --- | ---: |
| MT108731.1 | 64,323 |
| MT118296.1 | 32,090 |

把完整参考表交给 `ggchord()`。即使一条序列没有匹配区间，也可以显示；此时全长仍能确定坐标轴的终点。

## 定位一个特征 {#features}

<div class="field-definitions">

| 字段 | 位置类型 | 含义 |
| --- | --- | --- |
| `accver`、`start`、`end` | 区间 | 同一参考上的一基闭区间；多段特征按同一实体保留各段。 |
| `pos` | 位点 | 已知碱基或残基的位置，锚定其中心。 |
| `cut_top`、`cut_bottom` | 切口 | 两条链各自的碱基间边界，从零开始计数；未知边界保留为 `NA`。 |
| `feature_id`、`strand`、`type` | 注释 | 来源记录的特征身份、生物学链向及类别。 |

</div>

| accver | start (bp) | end (bp) | strand | feature_id | type |
| --- | ---: | ---: | --- | --- | --- |
| MT108731.1 | 13,064 | 14,554 | + | cds-QIQ63803.1 | CDS |

这条 CDS 来自随包 GFF3，含两端共 1,491 bp。即使标签只选一个子集，也可以沿用特征层中的 `feature_id`。

## 建立两个区间的对应 {#alignments}

<div class="field-definitions">

| 字段 | 角色 | 含义 |
| --- | --- | --- |
| `qaccver`、`saccver` | 必需 | 查询端和目标端的参考标识。 |
| `qstart`、`qend`、`sstart`、`send` | 表示区间时必需 | 规范化比对两端的下界和上界，两端均计入。 |
| `qstrand`、`sstrand`、`pident` | 据来源提供 | 两端各自的生物学链向及实测一致性百分比。 |

</div>

| qaccver | qstart | qend | saccver | sstart | send | pident (%) |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| MT108731.1 | 26,298 | 51,139 | MT118296.1 | 7,121 | 31,959 | 98.612 |

这些数值来自随包 BLAST 表的第一条 HSP。读取后可从链列取得方向，来源列保留原始端点。[检查一个反向记录](import-relations.md#reverse)。

## 连接两个独立位置 {#points}

<div class="field-definitions">

| 字段 | 角色 | 含义 |
| --- | --- | --- |
| `qaccver`、`qpos` | 第一端 | 参考标识和单个位置。 |
| `saccver`、`spos` | 第二端 | 采用相同单位的参考标识及单个位置。 |

</div>

| qaccver | qpos (bp) | saccver | spos (bp) |
| --- | ---: | --- | ---: |
| MT108731.1 | 38,718 | MT118296.1 | 19,540 |

这两个位置均由上一条 HSP 的区间**取中点再向下取整**得到。将区间转成连线时，应记下这一推导。线显示两个代表位置，连带还可显示两端完整的区间跨度。

## 保存实测值或比对字符 {#measurements}

<div class="field-definitions">

| 字段 | 数据角色 | 含义 |
| --- | --- | --- |
| `accver`、`start`、`end`、`value` | 区间测量 | 实测值、来源窗口以及相应测量单位。 |
| `accver`、`alignment_column`、`symbol` | 字符比对 | 比对行标识、列号以及实际字符（包括缺口）。 |

</div>

| accver | start (bp) | end (bp) | GC (%) |
| --- | ---: | ---: | ---: |
| pUC19 | 1 | 100 | 60 |

窗口值可以像这条 bedGraph 记录一样来自已有测量。选择统计分母前可阅读[信号和计数](import-signals.md)；要查看真实字符和缺口，参见[已对齐 FASTA 示例](residue-positions.md)。

## 把观测交给相应图层 {#prepared}

数据集合可保存参考及具名的观测表。示例选取两条参考上的编码记录，把它们登记在 `features$cds`，再打印这个分量的前四行。绘图时可将该表作为相应图层的数据。

{{example:prepared-tables}}

[画第一张图](installation.md#layers) · [读取序列与注释](import-sequences.md) · [追踪筛选后的证据](evidence-operations.md)
