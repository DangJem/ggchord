以下教学表使用两条参考序列，A 长 100 bp，B 长 80 bp。特征表每行属于一条参考序列，连接表每行指明两端的位置。最后一个示例把这两条参考、两个基因和一对区间放入同一数据集合。

## 声明完整参考 {#fields}

<div class="field-definitions">

| 字段 | 需求 | 含义 |
| --- | --- | --- |
| `accver` | 必需 | 序列的完整标识；来源给出登录号版本时一并保留。 |
| `length` | 必需 | 参考序列全长，采用声明的单位。 |
| `sequence_unit` | 原生蛋白坐标需要 | `"aa"` 按氨基酸计数；核酸默认单位为 `"bp"`。 |

</div>

| accver | length（bp） |
| --- | ---: |
| A | 100 |
| B | 80 |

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

| accver | start（bp） | end（bp） | strand | feature_id |
| --- | ---: | ---: | --- | --- |
| A | 60 | 75 | + | g1 |
| B | 12 | 20 | - | g2 |

两端均计入时，g1 长 16 bp，g2 长 9 bp。链方向区分两个基因的生物学方向。标签层可沿用同一个 `feature_id` 标识相应基因。

## 建立两个区间的对应 {#alignments}

<div class="field-definitions">

| 字段 | 角色 | 含义 |
| --- | --- | --- |
| `qaccver`、`saccver` | 必需 | 查询端和目标端的参考标识。 |
| `qstart`、`qend`、`sstart`、`send` | 表示区间时必需 | 规范化比对两端的下界和上界，两端均计入。 |
| `qstrand`、`sstrand`、`pident` | 据来源提供 | 两端各自的生物学链向及实测一致性百分比。 |

</div>

| qaccver | qstart | qend | saccver | sstart | send |
| --- | ---: | ---: | --- | ---: | ---: |
| A | 20 | 40 | B | 30 | 50 |

一条带状连接在 A 上覆盖 20–40 bp，在 B 上覆盖 30–50 bp，两端区间均长 21 bp。有些文件将方向单独记录，可[对照一条反链记录](import-relations.md#reverse)。

## 连接两个独立位置 {#points}

<div class="field-definitions">

| 字段 | 角色 | 含义 |
| --- | --- | --- |
| `qaccver`、`qpos` | 第一端 | 参考标识和单个位置。 |
| `saccver`、`spos` | 第二端 | 采用相同单位的参考标识及单个位置。 |

</div>

| qaccver | qpos（bp） | saccver | spos（bp） |
| --- | ---: | --- | ---: |
| A | 30 | B | 40 |

20–40 的中点是 30，30–50 的中点是 40。连接两个位点即可显示它们的位置。如果图中还需要两端的跨度，可使用上面的一对区间。

## 保存实测值或比对字符 {#measurements}

<div class="field-definitions">

| 字段 | 数据角色 | 含义 |
| --- | --- | --- |
| `accver`、`start`、`end`、`value` | 区间测量 | 实测值、来源窗口以及相应测量单位。 |
| `accver`、`alignment_column`、`symbol` | 字符比对 | 比对行标识、列号以及实际字符（包括缺口）。 |

</div>

| accver | start（bp） | end（bp） | value（任意单位） |
| --- | ---: | ---: | ---: |
| A | 1 | 10 | 3 |

这里用 3 表示 1–10 bp 区间内的示意信号。[实测 GC 窗口](import-signals.md)展示了文件中带单位的数值。字符记录保存单个比对列及该列的符号，例如[第 343 列的缺口](residue-positions.md)。

## 把观测交给相应图层 {#prepared}

集合将两个特征行保存在 `features$genes`，将区间对保存在 `links$matches`。取出相应的命名表即可检查其中的行，或把它用作图层数据。

{{example:prepared-tables}}

[画第一张图](installation.md#layers) · [读取序列与注释](import-sequences.md) · [追踪筛选后的证据](evidence-operations.md)
