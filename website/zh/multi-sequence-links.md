连接表的每一行标出两条参考及其各自的区间。用下面两组示意区间可以比较连带与中点连线。[检查真实比对证据](evidence-operations.md#validate)。

## 保留两端的区间跨度 {#intervals}

从 A 的 20–40 bp 沿连带找到 B 的 30–50 bp。阅读四个边界时同时核对两端的参考名。

{{example:first-chord}}

再加一行，从 A 的 70–75 bp 连到 B 的 10–15 bp。第二条带在两端各跨 6 个碱基，比第一条两端各跨 21 个碱基的带更窄。

{{example:paired-ribbons}}

## 连接同一组观测的中点 {#points}

对每段区间的起止位置取平均并向下取整。`geom_link_line()` 连接 `qpos` 和 `spos`；第一行为 30 → 40，第二行为 72 → 12。原表保有各区间的宽度。

{{example:link-midpoints}}

下一页介绍[标签、填色和图例](styling.md)。对于重复显示的参考，可分别[选定连接两端的显示实例](multi-sequence-layout.md#instances)。
