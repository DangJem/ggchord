图上的一条宽带可能来自一段连续的局部比对，也可能是把几个相邻匹配合到一起后画出的外边界。想区分它们，就要知道每条带子由哪些原始记录构成。下面从五行输入开始，依次筛选、去重、合并，再拿输出里的标识反向找回每条带子的来源。

## 核验一对参考并选择记录 {#validate}

五行都连接 A（100 bp）和 B（80 bp），两端均在正链。前两行相同，第三行紧随其后，第四行距离较远，第五行一致性仅为 75%。合并前先检查标识符和坐标边界。文件中的原始字段可对照[一条 BLAST 记录](import-relations.md#alignments)。

先看筛选前的五条记录。对比头两行，再判断按 90% 筛选会舍去哪一行。

{{step:evidence-members:observations}}

## 查回汇总记录中的成员 {#members}

先保留一致性至少为 90% 的行，再删除完全相同的重复行，最后合并两端间距都不超过 2 bp 的共线区间。在结果中查看 `n_members`、`is_summary` 和 `source_members`。

核对两次操作分别留下多少行。四行达到阈值，其中一行与另一行完全重复，因此最后只有三条记录能提供合并区间。

{{step:evidence-members:kept}}

合并这三条留下的观测。沿结果最后一列的成员标识回查，就能知道哪些记录共用了一条带。

{{example:evidence-members}}

还可以反过来找消失的两行。第 5 行未达到一致性阈值，第 2 行与第 1 行完全重复，它们都没有给汇总增加新区间。保留下来的相邻匹配即使中间留有空隙，合并后的外边界也会跨过空隙。给成图写图注时，这项区别就很重要。

合并后的一行覆盖 A 的 10–20 和 B 的 20–30。较远的一行覆盖 A 的 60–65 和 B 的 50–55，保留其观测记录身份。来源成员编号显示，汇总行来自原表第 1、3 行，单独观测来自第 4 行。

## 按图选择输出表 {#draw}

将逐条观测的记录交给[比对点图](dotplot.md)。汇总区间可以画成连带，应在图注中说明它怎样形成。[对连接分箱](../../man/bundle_ggchord_links.Rd)按参考区间分组，应记录箱数和最低成员数。用颜色表示一致性时，先明确哪一个实测值或汇总量对应图例。

## 连接直系同源聚类、裁剪数据集并聚焦轨带 {#clusters-and-focus}

四类高阶数据操作将证据整理延伸至多基因组比较工作流：

- **`filter_ggchord_links()`**、**`deduplicate_ggchord_links()`** 与 **`merge_ggchord_links()`** 清洗并合并原始 BLAST/PAF 表，同时保留 `n_members` 与 `source_members` 溯源信息。
- **`link_ggchord_clusters()`** 按显式指定的序列对 `pairs`，连接隶属同一同源聚类的特征区间。
- **`segment_ggchord_data()`** 与 **`focus_ggchord_track()`** 将完整的 `ggchord_data()` 数据集或定量信号表裁剪至命名生物学位点 `loci`（每行具备 `locus_id`），绝不伪造新序列长度。

{{example:evidence-clusters-segment}}

[查验原始端点](import-relations.md) · [追踪具名图层的输出](diagnostics.md)
